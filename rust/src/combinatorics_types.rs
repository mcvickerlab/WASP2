#![forbid(unsafe_code)]
//! Shared equivalence-envelope coordinate representation for indel counterfactual queries.

/// Exact maximal equivalence-envelope coordinates `[env_start, env_end_h)` on `H_0` and `H_1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EquivalenceEnvelope {
    pub env_start: usize,
    pub env_end_ref: usize,
    pub env_end_alt: usize,
    pub len_ref: usize,
    pub len_alt: usize,
    pub delta_abs: usize,
}

#[allow(dead_code)]
impl EquivalenceEnvelope {
    pub fn env_end(&self, allele: u8) -> usize {
        if allele == 0 {
            self.env_end_ref
        } else {
            self.env_end_alt
        }
    }

    pub fn env_len(&self, allele: u8) -> usize {
        if allele == 0 {
            self.len_ref
        } else {
            self.len_alt
        }
    }

    pub fn shorter_surplus(&self, allele: u8) -> usize {
        self.len_ref.max(self.len_alt) - self.env_len(allele)
    }
}
