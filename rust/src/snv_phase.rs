//! Diploid single-sample SNV calls and fragment-level phase assignments.
use anyhow::{bail, ensure, Context, Result};
use rust_htslib::{
    bam,
    bcf::{
        self,
        record::{GenotypeAllele, Numeric},
        Read,
    },
};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

use crate::bam_remapper::find_read_position;

#[derive(Copy, Clone, PartialEq, Eq, Hash, Debug)]
pub enum PhaseGroup {
    Block(Option<u32>),
    Site(u32),
}

#[derive(Copy, Clone)]
pub struct Call<'a> {
    pub pos: u32,
    pub group: PhaseGroup,
    pub first: &'a str,
    pub second: &'a str,
}

impl<'a> Call<'a> {
    pub fn parse(pos: u32, gt: &'a str, reference: &'a str, alt: &'a str) -> Result<Self> {
        let (genotype, ps) = match gt.split_once('@') {
            Some((g, ps)) => (g, Some(ps.parse::<u32>().context("Invalid FORMAT/PS")?)),
            None => (gt, None),
        };
        let (a, b, group) = if let Some((a, b)) = genotype.split_once('|') {
            (a, b, PhaseGroup::Block(ps))
        } else {
            let (a, b) = genotype.split_once('/').context("Expected a diploid GT")?;
            ensure!(
                ps.is_none(),
                "An unphased genotype cannot carry a phase set"
            );
            (a, b, PhaseGroup::Site(pos))
        };
        let resolve = |a: &'a str| -> Result<&'a str> {
            if let Ok(i) = a.parse::<usize>() {
                if i == 0 {
                    return Ok(reference);
                }
                return alt
                    .split(',')
                    .nth(i - 1)
                    .context("GT allele index exceeds ALT list");
            }
            ensure!(
                !a.is_empty() && a.bytes().all(|b| b"ACGTNacgtn".contains(&b)),
                "Unsupported genotype allele {a}"
            );
            Ok(a)
        };
        Ok(Self {
            pos,
            group,
            first: resolve(a)?,
            second: resolve(b)?,
        })
    }
}

pub type Sequences = Vec<(Vec<u8>, Vec<u8>)>;

pub enum Enumeration<const N: usize> {
    Copies([Sequences; N]),
    Unmappable,
    ExceededLimit,
}

/// Assign a shared bit to each phase block or unphased site on the physical
/// fragment, then project each assignment through both mates' CIGARs.
pub fn enumerate<const N: usize>(
    reads: &[(&bam::Record, &[Call<'_>]); N],
    limit: usize,
) -> Result<Enumeration<N>> {
    let mut groups = Vec::new();
    let mut edits = Vec::new();
    for (read, calls) in reads {
        let mut mate_edits = Vec::with_capacity(calls.len());
        for call in *calls {
            ensure!(
                call.first.len() == 1 && call.second.len() == 1,
                "Phase enumeration requires SNVs"
            );
            let Some(offset) = find_read_position(read, call.pos) else {
                return Ok(Enumeration::Unmappable);
            };
            let axis = match groups.iter().position(|g| g == &call.group) {
                Some(i) => i,
                None => {
                    groups.push(call.group);
                    groups.len() - 1
                }
            };
            mate_edits.push((
                offset,
                axis,
                [call.first.as_bytes()[0], call.second.as_bytes()[0]],
            ));
        }
        edits.push(mate_edits);
    }
    // At most one assignment can match the original fragment.
    let Some(n) = 1usize.checked_shl(groups.len() as u32) else {
        return Ok(Enumeration::ExceededLimit);
    };
    if n.saturating_sub(1) > limit {
        return Ok(Enumeration::ExceededLimit);
    }
    let originals: Vec<_> = reads
        .iter()
        .map(|(read, _)| read.seq().as_bytes())
        .collect();
    let mut mates = std::array::from_fn(|_| Vec::new());
    for mask in 0..n {
        let mut seqs = originals.clone();
        for (seq, mate_edits) in seqs.iter_mut().zip(&edits) {
            for &(offset, axis, bases) in mate_edits {
                seq[offset] = bases[(mask >> axis) & 1];
            }
        }
        if seqs == originals {
            continue;
        }
        if mates[0].len() == limit {
            return Ok(Enumeration::ExceededLimit);
        }
        for (i, seq) in seqs.into_iter().enumerate() {
            mates[i].push((seq, reads[i].0.qual().to_vec()));
        }
    }
    Ok(Enumeration::Copies(mates))
}

/// Mapping-only BED. Numeric GT and optional PS are preserved without
/// changing the genotype format consumed by allele counting.
pub fn export(
    vcf: &str,
    bed: &str,
    sample: &str,
    phased: Option<bool>,
    biallelic: bool,
) -> Result<(usize, usize)> {
    let mut reader = bcf::Reader::from_path(vcf)?;
    let header = reader.header().clone();
    let i = header
        .sample_id(sample.as_bytes())
        .with_context(|| format!("Unknown sample {sample}"))?;
    let has_ps = header.format_type(b"PS").is_ok();
    let mut out = BufWriter::new(File::create(bed)?);
    let mut counts = [0, 0];
    let mut rec = reader.empty_record();
    while let Some(row) = reader.read(&mut rec) {
        row?;
        let bases = rec.alleles();
        if bases.len() < 2
            || (biallelic && bases.len() != 2)
            || !bases
                .iter()
                .all(|a| a.len() == 1 && b"ACGTacgt".contains(&a[0]))
        {
            continue;
        }
        let rid = rec.rid().context("Missing chromosome")?;
        let chrom = std::str::from_utf8(header.rid2name(rid)?)?;
        let pos = rec.pos();
        let gt = match rec.genotypes() {
            Ok(g) => g.get(i),
            Err(
                rust_htslib::errors::Error::BcfMissingTag { .. }
                | rust_htslib::errors::Error::BcfUndefinedTag { .. },
            ) => continue,
            Err(e) => return Err(e.into()),
        };
        if gt.iter().any(|a| a.index().is_none()) || gt.iter().all(|a| a.index() == gt[0].index()) {
            continue;
        }
        ensure!(
            gt.len() == 2,
            "Non-diploid heterozygote at {chrom}:{}",
            pos + 1
        );
        let is_phased = matches!(gt[1], GenotypeAllele::Phased(_));
        if phased == Some(true) && !is_phased {
            bail!(
                "Unphased heterozygote at {chrom}:{} for sample {sample}",
                pos + 1
            );
        }
        counts[is_phased as usize] += 1;
        let left = gt[0].index().unwrap() as usize;
        let right = gt[1].index().unwrap() as usize;
        ensure!(
            left < bases.len() && right < bases.len(),
            "Invalid GT at {chrom}:{}",
            pos + 1
        );
        let sep = if is_phased && phased != Some(false) {
            '|'
        } else {
            '/'
        };
        write!(
            out,
            "{chrom}\t{pos}\t{}\t{}\t",
            pos + 1,
            bases[0][0] as char
        )?;
        for (j, alt) in bases[1..].iter().enumerate() {
            if j > 0 {
                write!(out, ",")?;
            }
            write!(out, "{}", alt[0] as char)?;
        }
        write!(out, "\t{left}{sep}{right}")?;
        if has_ps && sep == '|' {
            match rec.format(b"PS").integer() {
                Ok(values) => {
                    if let Some(&ps) = values[i].first() {
                        if !ps.is_missing() {
                            ensure!(ps >= 0, "Invalid PS at {chrom}:{}", pos + 1);
                            write!(out, "@{ps}")?;
                        }
                    }
                }
                Err(rust_htslib::errors::Error::BcfMissingTag { .. }) => (),
                Err(err) => return Err(err.into()),
            }
        }
        writeln!(out)?;
    }
    out.flush()?;
    Ok((counts[1], counts[0]))
}
