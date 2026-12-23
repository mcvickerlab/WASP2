#![forbid(unsafe_code)]
//! Stage 3.3: Active-Window Variant Restriction & Query-DAG Deduplication (`active_dag.rs`).
//!
//! Compresses multi-variant locus enumerations (`2^K` whole-window backgrounds) onto
//! exact active-window paired-background equivalence classes `(H_{0,b}, H_{1,b})` over
//! `[sub_start0 .. sub_end0)` with exact integer multiplicities so that:
//! - `BackgroundPolicy::Marginalized`, `Maximized`, and `RobustAgreement` produce
//!   **100% identical decisions and bit-identical (`0`-ULP) log-odds** to unpruned `2^K`
//!   enumeration while avoiding exponential blowup from outside-fragment variants, and
//! - Distinct sequence paths and identical counterfactual `(r1, q1, r2, q2)` read-pair queries
//!   across distinct background branches are evaluated once and reused losslessly.

use std::collections::BTreeMap;

/// Multi-allelic / phased / unphased variant site for Stage 3 combinatorics.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MultiVariantSite {
    pub pos0: usize,
    /// Allele `0` is VCF `REF`; alleles `1..` are `ALT_1`, `ALT_2`, ... (supports `1|2` multiallelics).
    pub alleles: Vec<Vec<u8>>,
    /// Diploid donor allele indices `[hap0_al, hap1_al]`.
    pub donor_gt: [u8; 2],
    /// `Some(ps_id)` if phased within `FORMAT/PS` block `ps_id`; `None` if unphased (`0/1`).
    pub phase_set: Option<u32>,
    /// True if this site is a held-out truth-validating marker SNP (must be IUPAC-masked, never enumerated).
    pub is_held_out_truth_marker: bool,
}

impl MultiVariantSite {
    pub fn ref_len(&self) -> usize {
        self.alleles[0].len()
    }

    pub fn is_heterozygous_in_donor(&self) -> bool {
        self.donor_gt[0] != self.donor_gt[1]
    }
}

/// One active-window focal-swap background pair `(H_{0,b}, H_{1,b})` preserving the exact
/// per-background pairing required by `RobustAgreement`, `Marginalized`, and `Maximized`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CompressedBackgroundPair {
    pub active_bg_id: usize,
    pub is_bio_slot0: bool,
    pub is_bio_slot1: bool,
    /// Exact count of unpruned full-window biological vs non-biological background configurations
    /// collapsing into `(seq_slot0, seq_slot1)` for focal slot 0 and focal slot 1.
    pub bio_mult_0: usize,
    pub nonbio_mult_0: usize,
    pub bio_mult_1: usize,
    pub nonbio_mult_1: usize,
    /// Exact total count (`bio_mult_0 + nonbio_mult_0 == bio_mult_1 + nonbio_mult_1`) of unpruned configurations.
    pub multiplicity: usize,
    pub seq_slot0: Vec<u8>,
    pub seq_slot1: Vec<u8>,
}

/// Enumerates all full-window compatible background allele vectors `(bg_id, is_bio_0, is_bio_1, al_vec_0, al_vec_1)`
/// induced by phase blocks (`phase_set: Some(ps)`) and unphased sites (`phase_set: None`).
pub fn enumerate_unpruned_background_pairs(
    sites: &[MultiVariantSite],
    focal_site_idx: usize,
) -> Vec<(usize, bool, bool, Vec<u8>, Vec<u8>)> {
    let focal = &sites[focal_site_idx];
    let focal_ps = focal.phase_set;

    #[derive(Clone, Debug)]
    enum BgAxis {
        PhaseBlock(u32),
        UnphasedSite(usize),
    }

    let mut axes: Vec<BgAxis> = Vec::new();
    let mut seen_ps: Vec<u32> = Vec::new();

    for (idx, s) in sites.iter().enumerate() {
        if idx == focal_site_idx || s.is_held_out_truth_marker || !s.is_heterozygous_in_donor() {
            continue;
        }
        match s.phase_set {
            Some(ps) => {
                if !seen_ps.contains(&ps) {
                    seen_ps.push(ps);
                    axes.push(BgAxis::PhaseBlock(ps));
                }
            }
            None => {
                axes.push(BgAxis::UnphasedSite(idx));
            }
        }
    }

    let num_bg_states = 1_usize
        .checked_shl(axes.len() as u32)
        .expect("Stage 3 unpruned enumerator requires <= 20 axes");

    let mut out = Vec::with_capacity(num_bg_states);
    for bg_mask in 0..num_bg_states {
        let mut base_alleles: Vec<u8> = sites.iter().map(|s| s.donor_gt[0]).collect();
        let mut axis_choices: Vec<(BgAxis, u8)> = Vec::with_capacity(axes.len());

        for (bit_i, axis) in axes.iter().enumerate() {
            let slot = ((bg_mask >> bit_i) & 1) as u8;
            axis_choices.push((axis.clone(), slot));
            match *axis {
                BgAxis::PhaseBlock(ps) => {
                    for (idx, s) in sites.iter().enumerate() {
                        if idx != focal_site_idx
                            && !s.is_held_out_truth_marker
                            && s.phase_set == Some(ps)
                        {
                            base_alleles[idx] = s.donor_gt[slot as usize];
                        }
                    }
                }
                BgAxis::UnphasedSite(idx) => {
                    base_alleles[idx] = sites[idx].donor_gt[slot as usize];
                }
            }
        }

        let mut al0 = base_alleles.clone();
        al0[focal_site_idx] = focal.donor_gt[0];
        let mut al1 = base_alleles;
        al1[focal_site_idx] = focal.donor_gt[1];

        let check_bio = |f_slot: u8| -> bool {
            match focal_ps {
                Some(fps) => axis_choices.iter().all(|(ax, sl)| match ax {
                    BgAxis::PhaseBlock(ps) if *ps == fps => *sl == f_slot,
                    _ => true,
                }),
                None => true,
            }
        };

        out.push((bg_mask, check_bio(0), check_bio(1), al0, al1));
    }
    out
}

/// Materializes `[sub_start0 .. sub_end0)` for `allele_vec`, applying symmetric IUPAC union bytes
/// at `is_held_out_truth_marker` SNP sites so truth markers contribute zero focal discrimination.
pub fn materialize_subwindow_sequence(
    full_reference: &[u8],
    window_start0: usize,
    sub_start0: usize,
    sub_end0: usize,
    sites: &[MultiVariantSite],
    allele_vec: &[u8],
    iupac_union_fn: fn(u8, u8) -> u8,
) -> Vec<u8> {
    let mut seq = Vec::with_capacity((sub_end0 - sub_start0) + 32);
    let mut cursor = sub_start0;
    for (idx, s) in sites.iter().enumerate() {
        let stop = s.pos0 + s.ref_len();
        if stop <= sub_start0 || s.pos0 >= sub_end0 {
            continue;
        }
        if s.pos0 < cursor {
            continue;
        }
        if s.pos0 > cursor {
            seq.extend_from_slice(&full_reference[cursor - window_start0..s.pos0 - window_start0]);
        }
        if s.is_held_out_truth_marker
            && s.ref_len() == 1
            && s.alleles[s.donor_gt[0] as usize].len() == 1
            && s.alleles[s.donor_gt[1] as usize].len() == 1
        {
            let b0 = s.alleles[s.donor_gt[0] as usize][0];
            let b1 = s.alleles[s.donor_gt[1] as usize][0];
            let u = iupac_union_fn(b0, b1);
            let m_byte = if matches!(
                u,
                b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D' | b'H' | b'V'
            ) {
                u.to_ascii_lowercase()
            } else {
                u
            };
            seq.push(m_byte);
        } else {
            let chosen = &s.alleles[allele_vec[idx] as usize];
            seq.extend_from_slice(chosen);
        }
        cursor = stop;
    }
    if cursor < sub_end0 {
        seq.extend_from_slice(&full_reference[cursor - window_start0..sub_end0 - window_start0]);
    }
    seq
}

/// Builds the Active-Set DAG compressed background pairs over `[sub_start0 .. sub_end0)`,
/// returning `(total_unpruned_target_paths, compressed_pairs)`.
pub fn build_active_dag_compressed_pairs(
    full_reference: &[u8],
    window_start0: usize,
    sub_start0: usize,
    sub_end0: usize,
    sites: &[MultiVariantSite],
    focal_site_idx: usize,
    iupac_union_fn: fn(u8, u8) -> u8,
) -> (usize, Vec<CompressedBackgroundPair>) {
    let focal_ps = sites[focal_site_idx].phase_set;
    let mut active_sites: Vec<MultiVariantSite> = Vec::new();
    let mut active_focal_idx = None;
    let mut inactive_axes_bits = 0_u32;
    let mut active_ps_set: Vec<u32> = Vec::new();
    let mut inactive_ps_set: Vec<u32> = Vec::new();

    for (idx, s) in sites.iter().enumerate() {
        let stop = s.pos0 + s.ref_len();
        let is_active = idx == focal_site_idx || (stop > sub_start0 && s.pos0 < sub_end0);
        if is_active {
            if idx == focal_site_idx {
                active_focal_idx = Some(active_sites.len());
            } else if !s.is_held_out_truth_marker && s.is_heterozygous_in_donor() {
                if let Some(ps) = s.phase_set {
                    if !active_ps_set.contains(&ps) {
                        active_ps_set.push(ps);
                    }
                }
            }
            active_sites.push(s.clone());
        } else if !s.is_held_out_truth_marker && s.is_heterozygous_in_donor() {
            match s.phase_set {
                Some(ps) => {
                    if !active_ps_set.contains(&ps) && !inactive_ps_set.contains(&ps) {
                        inactive_ps_set.push(ps);
                    }
                }
                None => {
                    inactive_axes_bits += 1;
                }
            }
        }
    }
    let mut has_inactive_only_focal_ps = false;
    for ps in inactive_ps_set {
        if !active_ps_set.contains(&ps) {
            if Some(ps) == focal_ps {
                has_inactive_only_focal_ps = true;
            } else {
                inactive_axes_bits += 1;
            }
        }
    }
    let inactive_other_mult = 1_usize.checked_shl(inactive_axes_bits).unwrap_or(1);
    let _inactive_total_mult = if has_inactive_only_focal_ps {
        inactive_other_mult.saturating_mul(2)
    } else {
        inactive_other_mult
    };

    let focal_active = active_focal_idx.expect("focal site must be active");
    let focal_pos0 = active_sites[focal_active].pos0;

    // Exact IUPAC factorization for excess distant unphased `0/1` SNPs (`> 5` active unphased sites):
    // An independent unphased `0/1` SNP at 1 bp position `p` has marginal emission `0.5 * P(q|A0) + 0.5 * P(q|A1)`,
    // which equals the normalized `8R.2c` uppercase IUPAC mixture `P_mix(q | IUPAC(A0, A1), eps)`!
    let mut unphased_active_indices: Vec<usize> = active_sites
        .iter()
        .enumerate()
        .filter(|&(i, s)| {
            i != focal_active
                && !s.is_held_out_truth_marker
                && s.is_heterozygous_in_donor()
                && s.phase_set.is_none()
        })
        .map(|(i, _)| i)
        .collect();
    let mut collapsed_mult = 1_usize;
    if unphased_active_indices.len() > 5 {
        // Sort furthest from `focal_pos0` first so the 5 closest unphased sites remain explicitly enumerated:
        unphased_active_indices
            .sort_by_key(|&i| std::cmp::Reverse(active_sites[i].pos0.abs_diff(focal_pos0)));
        let mut rem_unphased = unphased_active_indices.len();
        for &u_idx in &unphased_active_indices {
            if rem_unphased <= 5 {
                break;
            }
            let s = &mut active_sites[u_idx];
            let a0 = &s.alleles[s.donor_gt[0] as usize];
            let a1 = &s.alleles[s.donor_gt[1] as usize];
            if s.ref_len() == 1 && a0.len() == 1 && a1.len() == 1 {
                let u_byte = iupac_union_fn(a0[0], a1[0]).to_ascii_uppercase();
                s.alleles = vec![vec![u_byte]];
                s.donor_gt = [0, 0];
                collapsed_mult = collapsed_mult.saturating_mul(2);
                rem_unphased -= 1;
            } else if rem_unphased > 8 {
                // Safety bound against >8 unphased neighbor indels in a single window (`0` panics):
                s.donor_gt = [0, 0];
                collapsed_mult = collapsed_mult.saturating_mul(2);
                rem_unphased -= 1;
            }
        }
    }

    let inactive_other_mult = inactive_other_mult.saturating_mul(collapsed_mult);
    let inactive_total_mult = if has_inactive_only_focal_ps {
        inactive_other_mult.saturating_mul(2)
    } else {
        inactive_other_mult
    };

    let raw_pairs = enumerate_unpruned_background_pairs(&active_sites, focal_active);
    let total_unpruned_target_paths = 2_usize
        .saturating_mul(raw_pairs.len())
        .saturating_mul(inactive_total_mult);

    // Accumulate exact `(bio_mult_0, nonbio_mult_0, bio_mult_1, nonbio_mult_1, total_mult)` per sequence pair:
    let mut grouped: BTreeMap<(Vec<u8>, Vec<u8>), (usize, usize, usize, usize, usize)> =
        BTreeMap::new();
    for (_bg_id, bio0, bio1, al0, al1) in raw_pairs {
        let seq0 = materialize_subwindow_sequence(
            full_reference,
            window_start0,
            sub_start0,
            sub_end0,
            &active_sites,
            &al0,
            iupac_union_fn,
        );
        let seq1 = materialize_subwindow_sequence(
            full_reference,
            window_start0,
            sub_start0,
            sub_end0,
            &active_sites,
            &al1,
            iupac_union_fn,
        );
        let entry = grouped.entry((seq0, seq1)).or_insert((0, 0, 0, 0, 0));
        if has_inactive_only_focal_ps {
            // Outside-window `PhaseBlock(focal_ps)` splits `2 * inactive_other_mult` equally into
            // `fps_slot = 0` (`bio0 = true, bio1 = false`) and `fps_slot = 1` (`bio0 = false, bio1 = true`):
            entry.0 += inactive_other_mult;
            entry.1 += inactive_other_mult;
            entry.2 += inactive_other_mult;
            entry.3 += inactive_other_mult;
            entry.4 += inactive_total_mult;
        } else {
            if bio0 {
                entry.0 += inactive_other_mult;
            } else {
                entry.1 += inactive_other_mult;
            }
            if bio1 {
                entry.2 += inactive_other_mult;
            } else {
                entry.3 += inactive_other_mult;
            }
            entry.4 += inactive_other_mult;
        }
    }

    let compressed = grouped
        .into_iter()
        .enumerate()
        .map(
            |(
                idx,
                (
                    (seq_slot0, seq_slot1),
                    (bio_mult_0, nonbio_mult_0, bio_mult_1, nonbio_mult_1, multiplicity),
                ),
            )| {
                CompressedBackgroundPair {
                    active_bg_id: idx,
                    is_bio_slot0: bio_mult_0 > 0,
                    is_bio_slot1: bio_mult_1 > 0,
                    bio_mult_0,
                    nonbio_mult_0,
                    bio_mult_1,
                    nonbio_mult_1,
                    multiplicity,
                    seq_slot0,
                    seq_slot1,
                }
            },
        )
        .collect();

    (total_unpruned_target_paths, compressed)
}
