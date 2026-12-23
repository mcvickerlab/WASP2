use rust_htslib::bam;

// Matches rust-htslib's internal decode table for BAM 4-bit base encoding.
// See: rust-htslib bam/record.rs `DECODE_BASE`.
const DECODE_BASE: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

// 256-entry lookup table decoding each packed byte (2 x 4-bit nibbles) in a single load.
const DECODE_PAIR: [[u8; 2]; 256] = {
    let mut table = [[0u8; 2]; 256];
    let mut packed = 0usize;
    while packed < 256 {
        table[packed] = [DECODE_BASE[packed >> 4], DECODE_BASE[packed & 0x0F]];
        packed += 1;
    }
    table
};

/// Decode a BAM record's 4-bit encoded sequence into `out`.
///
/// This avoids the heavy `read.seq().as_bytes()` allocation by reusing `out`.
pub fn decode_seq_into(read: &bam::Record, out: &mut Vec<u8>) {
    let seq = read.seq();
    let len = seq.len();
    let encoded = seq.encoded;

    out.clear();
    out.resize(len, 0);

    let (pairs, rem) = out.as_chunks_mut::<2>();
    for (dst, &packed) in pairs.iter_mut().zip(encoded.iter()) {
        *dst = DECODE_PAIR[packed as usize];
    }
    if let Some(last) = rem.first_mut() {
        if let Some(&packed) = encoded.get(pairs.len()) {
            *last = DECODE_BASE[(packed >> 4) as usize];
        }
    }
}

/// Copy a BAM record's qualities into `out` (reusing the allocation).
pub fn copy_qual_into(read: &bam::Record, out: &mut Vec<u8>) {
    let qual = read.qual();
    out.clear();
    out.extend_from_slice(qual);
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString};

    fn make_record(seq: &[u8], qual: &[u8]) -> bam::Record {
        let cigar = CigarString(vec![Cigar::Match(seq.len() as u32)]);
        let mut rec = bam::Record::new();
        rec.set(b"q1", Some(&cigar), seq, qual);
        rec.set_pos(100);
        rec
    }

    #[test]
    fn decode_seq_into_matches_rust_htslib() {
        let seq = b"ACGTNACGTN";
        let qual = vec![10u8; seq.len()];
        let rec = make_record(seq, &qual);

        let mut buf = Vec::new();
        decode_seq_into(&rec, &mut buf);
        assert_eq!(buf, rec.seq().as_bytes());

        // Reuse the buffer with a different length.
        let rec2 = make_record(b"NNNN", &[1, 2, 3, 4]);
        decode_seq_into(&rec2, &mut buf);
        assert_eq!(buf, rec2.seq().as_bytes());
    }

    #[test]
    fn copy_qual_into_matches_rust_htslib() {
        let seq = b"ACGTN";
        let qual = vec![0u8, 1, 2, 40, 41];
        let rec = make_record(seq, &qual);

        let mut buf = Vec::new();
        copy_qual_into(&rec, &mut buf);
        assert_eq!(buf, rec.qual().to_vec());
    }

    #[test]
    fn decode_seq_into_matches_rust_htslib_even_odd_and_all_iupac_nibbles() {
        // Exercise all 16 BAM 4-bit base encodings and even/odd lengths from 0 to 151.
        let alphabet = b"=ACMGRSVTWYHKDBN";
        let mut buf = Vec::new();
        for len in [0usize, 1, 2, 3, 15, 16, 17, 63, 64, 150, 151] {
            let seq: Vec<u8> = (0..len)
                .map(|i| alphabet[(i * 5 + 1) % alphabet.len()])
                .collect();
            let qual = vec![30u8; len];
            let rec = make_record(&seq, &qual);
            decode_seq_into(&rec, &mut buf);
            assert_eq!(buf, rec.seq().as_bytes(), "mismatch at len={len}");
        }
    }
}
