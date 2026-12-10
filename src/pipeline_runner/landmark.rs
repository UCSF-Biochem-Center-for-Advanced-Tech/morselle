//! Index landmarks for reads whose R1 end was never located.
//!
//! The early demux anchors i5 on the cell-barcode start and i7 on the 3'
//! read-through adapter, which `extract()` only searches after a poly-T. A
//! read that stops before the barcode end has neither, yet still carries an
//! index next to a library constant: on a P7-first run every read begins
//! with P7 → i7 → R2 primer, i.e. in the canonical (P5→P7) frame it ends
//! with `rc(R2 primer)` → i7 → `rc(P7)`.
//!
//! For such reads, place each index from whichever of its two flanking
//! constants survives and let the sample sheet decide, as rdb-convert 0.3.2
//! does ("adapters as landmarks"):
//! - i7 starts at the end of `rc(R2 primer)`, else `index_len` before the
//!   start of `rc(P7)`;
//! - i5 starts at the end of the P5 adapter (`P5` + `CTACAC`), else
//!   `index_len` before the start of the R1 primer.
//!
//! Each constant is matched on its own, so each gets a strict budget (about
//! 12% edits, two-thirds of rdb-convert's 20%): a single loose landmark can
//! fit random sequence. Ties between neighbouring positions (an indel at the
//! constant's edge) are left to the index search's `--index-window` float.

use crate::anchors::{revcomp, P5, P7, R1_PRIMER, R2_PRIMER};

use super::relock::myers_scores;

/// Bases searched at each end of the canonical read: constant + index + the
/// neighbouring constant + slack for a leader and indels.
const END_WINDOW: usize = 100;

/// The P5 adapter as it sits in the read before i5.
const P5_ADAPTER_TAIL: &[u8] = b"CTACAC";

/// Edit budget for a constant matched alone (≈12% of its length).
fn budget(len: usize) -> u32 {
    (len as u32 * 12) / 100
}

/// End (exclusive) of the best match of `pat` in `text`, if within budget.
/// The first of tied ends wins.
fn best_end(pat: &[u8], text: &[u8]) -> Option<usize> {
    if text.len() < pat.len() {
        return None;
    }
    let scores = myers_scores(pat, text);
    let (i, &s) = scores.iter().enumerate().min_by_key(|&(i, &s)| (s, i))?;
    (s <= budget(pat.len())).then_some(i + 1)
}

/// Start of the best match of `pat` in `text`, if within budget: the end of
/// the reversed pattern in the reversed text. The last of tied starts wins.
fn best_start(pat: &[u8], text: &[u8]) -> Option<usize> {
    let rp: Vec<u8> = pat.iter().rev().copied().collect();
    let rt: Vec<u8> = text.iter().rev().copied().collect();
    best_end(&rp, &rt).map(|e| text.len() - e)
}

/// The constants, built once per worker.
pub(crate) struct Landmarks {
    p5_adapter: Vec<u8>,
    r2_rc: Vec<u8>,
    p7_rc: Vec<u8>,
}

impl Default for Landmarks {
    fn default() -> Self {
        Self {
            p5_adapter: [P5, P5_ADAPTER_TAIL].concat(),
            r2_rc: revcomp(R2_PRIMER),
            p7_rc: revcomp(P7),
        }
    }
}

impl Landmarks {
    /// Index starts `(i5, i7)` on a canonical read, from library constants
    /// alone. `None` where no flanking constant was found or the index would
    /// fall outside the read.
    pub(crate) fn index_starts(
        &self,
        seq: &[u8],
        index_len: usize,
    ) -> (Option<usize>, Option<usize>) {
        let n = seq.len();
        let fits = |s: usize| s + index_len <= n;

        let head = &seq[..n.min(END_WINDOW)];
        let i5 = best_end(&self.p5_adapter, head)
            .or_else(|| best_start(R1_PRIMER, head).and_then(|s| s.checked_sub(index_len)))
            .filter(|&s| fits(s));

        let off = n.saturating_sub(END_WINDOW);
        let tail = &seq[off..];
        let i7 = best_end(&self.r2_rc, tail)
            .map(|e| off + e)
            .or_else(|| {
                best_start(&self.p7_rc, tail).and_then(|s| (off + s).checked_sub(index_len))
            })
            .filter(|&s| fits(s));

        (i5, i7)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const I5: &[u8] = b"AGCAGGACAG";
    const I7: &[u8] = b"TTATTCGAGG";

    /// A canonical read that stops inside the cDNA: no R1 end, but the full
    /// 3' structure `rc(R2 primer)` → i7 → `rc(P7)`.
    fn truncated_p7_first() -> Vec<u8> {
        let cdna = b"GATTACAGGCATTCGACCTGAAGTCCGTAGCATGCAAGTTCGA";
        [&cdna[..], &revcomp(R2_PRIMER), I7, &revcomp(P7)].concat()
    }

    #[test]
    fn i7_from_r2_primer() {
        let r = truncated_p7_first();
        let (i5, i7) = Landmarks::default().index_starts(&r, 10);
        assert_eq!(i5, None);
        let s = i7.unwrap();
        assert_eq!(&r[s..s + 10], I7);
    }

    #[test]
    fn i7_from_p7_when_r2_primer_is_unrecognisable() {
        let mut r = truncated_p7_first();
        // Wreck rc(R2 primer) (34 bp at offset 43): every third base.
        for k in (43..43 + 34).step_by(3) {
            r[k] = if r[k] == b'A' { b'C' } else { b'A' };
        }
        let s = Landmarks::default().index_starts(&r, 10).1.unwrap();
        assert_eq!(&r[s..s + 10], I7);
    }

    #[test]
    fn insertion_in_r2_primer_keeps_i7_within_the_index_window() {
        // One extra base 5 bp before the end of rc(R2 primer): the index
        // search floats ±3, so the anchor must land within that.
        let r2 = revcomp(R2_PRIMER);
        let mut r2i = r2[..29].to_vec();
        r2i.push(b'T');
        r2i.extend_from_slice(&r2[29..]);
        let r = [&b"ACGTTGCAAGGCTTAACCGGTA"[..], &r2i, I7, &revcomp(P7)].concat();
        let s = Landmarks::default().index_starts(&r, 10).1.unwrap();
        let truth = 22 + r2i.len();
        assert!(s.abs_diff(truth) <= 1, "anchor {s}, index at {truth}");
    }

    #[test]
    fn i5_from_p5_or_r1_primer() {
        let lm = Landmarks::default();
        let r = [P5, P5_ADAPTER_TAIL, I5, R1_PRIMER, b"ACGTACGTAC"].concat();
        let s = lm.index_starts(&r, 10).0.unwrap();
        assert_eq!(&r[s..s + 10], I5);
        // P5 gone (read starts at i5): the R1 primer places it.
        let r = [I5, R1_PRIMER, b"ACGTACGTAC"].concat();
        assert_eq!(lm.index_starts(&r, 10).0, Some(0));
    }

    #[test]
    fn random_sequence_has_no_landmark() {
        // A fixed pseudo-random read: no constant should match within budget.
        let mut x: u32 = 12345;
        let r: Vec<u8> = (0..150)
            .map(|_| {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
                b"ACGT"[(x >> 16) as usize % 4]
            })
            .collect();
        assert_eq!(Landmarks::default().index_starts(&r, 10), (None, None));
    }
}
