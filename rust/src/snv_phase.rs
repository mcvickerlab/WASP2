//! Diploid SNV calls and fragment-level phase assignments.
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
    export_selected(vcf, bed, &[sample], phased, biallelic)
}

/// Preserve the selected donors' numeric genotypes and PS values in sample order.
/// Single-donor mapping needs a heterozygote. A panel can also contain opposing
/// homozygotes and requires phased heterozygotes throughout.
pub fn export_selected(
    vcf: &str,
    bed: &str,
    samples: &[&str],
    phased: Option<bool>,
    biallelic: bool,
) -> Result<(usize, usize)> {
    ensure!(!samples.is_empty(), "No samples selected");
    let panel = samples.len() > 1;
    let mut reader = bcf::Reader::from_path(vcf)?;
    let header = reader.header();
    let indices = samples
        .iter()
        .map(|sample| {
            header
                .sample_id(sample.as_bytes())
                .with_context(|| format!("Unknown sample {sample}"))
        })
        .collect::<Result<Vec<_>>>()?;
    let has_ps = header.format_type(b"PS").is_ok();
    let mut out = BufWriter::new(File::create(bed)?);
    let mut counts = [0, 0];
    let mut rec = reader.empty_record();
    while let Some(row) = reader.read(&mut rec) {
        row?;
        let bases = rec.alleles();
        let canonical = |a: &[u8]| a.len() == 1 && b"ACGTacgt".contains(&a[0]);
        if bases.len() < 2 || (biallelic && bases.len() != 2) || !canonical(bases[0]) {
            continue;
        }
        // Keep the original numeric indices until all selected calls have
        // been checked. An unused non-SNV ALT must not hide a usable SNV.
        let mut alleles = Vec::with_capacity(bases.len().min(4));
        for (index, base) in bases.iter().enumerate() {
            if canonical(base) {
                let nucleotide = base[0].to_ascii_uppercase();
                if alleles.iter().any(|&(_, b)| b == nucleotide) {
                    alleles.clear();
                    break;
                }
                alleles.push((index, nucleotide));
            }
        }
        if alleles.len() < 2 {
            continue;
        }
        // HTSlib may discover contigs while reading plain VCF records.
        let rid = rec.rid().context("Missing chromosome")?;
        ensure!(rid < rec.header().contig_count(), "Unknown contig ID {rid}");
        let chrom = std::str::from_utf8(rec.header().rid2name(rid)?)?;
        let pos = rec.pos();
        let genotypes = match rec.genotypes() {
            Ok(g) => g,
            Err(
                rust_htslib::errors::Error::BcfMissingTag { .. }
                | rust_htslib::errors::Error::BcfUndefinedTag { .. },
            ) => continue,
            Err(e) => return Err(e.into()),
        };
        let mut calls = Vec::with_capacity(samples.len());
        let mut first = None;
        let mut variable = false;
        for (&i, sample) in indices.iter().zip(samples) {
            let gt = genotypes.get(i);
            if gt.is_empty() || gt.iter().any(|a| a.index().is_none()) {
                calls.push(None);
                continue;
            }
            let homozygous = gt.iter().all(|a| a.index() == gt[0].index());
            if !panel && homozygous {
                break;
            }
            ensure!(
                gt.len() == 2,
                "Non-diploid GT at {chrom}:{} for sample {sample}",
                pos + 1
            );
            let left = gt[0].index().unwrap() as usize;
            let right = gt[1].index().unwrap() as usize;
            ensure!(
                left < bases.len() && right < bases.len(),
                "Invalid GT at {chrom}:{} for sample {sample}",
                pos + 1
            );
            let is_phased = matches!(gt[1], GenotypeAllele::Phased(_));
            if !homozygous {
                if (panel || phased == Some(true)) && !is_phased {
                    bail!("Unphased heterozygote at {chrom}:{} for sample {sample}. Phased mapping requires phased heterozygotes.", pos + 1);
                }
                counts[is_phased as usize] += 1;
            }
            let baseline = *first.get_or_insert(left);
            variable |= left != right || left != baseline;
            calls.push(Some((
                left,
                right,
                homozygous || (is_phased && phased != Some(false)),
            )));
        }
        if !variable {
            continue;
        }
        // Only variable sites contribute swaps. Remap their original GT
        // indices after excluding non-SNV alleles unused by the selected panel.
        if alleles.len() != bases.len() {
            for (call, sample) in calls.iter_mut().zip(samples) {
                let Some((left, right, _)) = call else {
                    continue;
                };
                for index in [left, right] {
                    *index = alleles.iter().position(|&(original, _)| original == *index)
                        .with_context(|| format!(
                            "Expected an SNV allele at {chrom}:{} for sample {sample}, found GT index {index}",
                            pos + 1
                        ))?;
                }
            }
        }
        write!(
            out,
            "{chrom}\t{pos}\t{}\t{}\t",
            pos + 1,
            alleles[0].1 as char
        )?;
        for (j, &(_, alt)) in alleles[1..].iter().enumerate() {
            if j > 0 {
                write!(out, ",")?;
            }
            write!(out, "{}", alt as char)?;
        }
        let ps_field = rec.format(b"PS");
        let sets = if has_ps && phased != Some(false) {
            match ps_field.integer() {
                Ok(values) => Some(values),
                Err(rust_htslib::errors::Error::BcfMissingTag { .. }) => None,
                Err(err) => return Err(err.into()),
            }
        } else {
            None
        };
        for (call, &i) in calls.into_iter().zip(&indices) {
            let Some((left, right, linked)) = call else {
                write!(out, "\t.|.")?;
                continue;
            };
            let sep = if linked { '|' } else { '/' };
            write!(out, "\t{left}{sep}{right}")?;
            if linked && left != right {
                if let Some(&ps) = sets.as_ref().and_then(|values| values[i].first()) {
                    if !ps.is_missing() {
                        ensure!(ps >= 0, "Invalid PS at {chrom}:{}", pos + 1);
                        write!(out, "@{ps}")?;
                    }
                }
            }
        }
        writeln!(out)?;
    }
    out.flush()?;
    Ok((counts[1], counts[0]))
}
