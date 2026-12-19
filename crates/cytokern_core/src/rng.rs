// SPDX-License-Identifier: Apache-2.0

//! PRNG deterministik lintas platform (SplitMix64) tanpa dependensi eksternal.

/// Generator angka acak deterministik berbasis SplitMix64.
///
/// Menghasilkan urutan identik pada Windows, Linux, dan macOS untuk `seed` yang sama.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SeededRng {
    state: u64,
}

impl SeededRng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Bilangan pecahan seragam di rentang `[0.0, 1.0)`.
    pub fn next_f64(&mut self) -> f64 {
        const INV_2_POW_53: f64 = 1.0 / ((1_u64 << 53) as f64);
        ((self.next_u64() >> 11) as f64) * INV_2_POW_53
    }

    /// Bilangan pecahan seragam di rentang `[-1.0, 1.0)`.
    pub fn next_signed_f64(&mut self) -> f64 {
        self.next_f64() * 2.0 - 1.0
    }

    /// Bilangan bulat di rentang `[low, high)`. Mengembalikan `low` jika `low >= high`.
    pub fn gen_range_usize(&mut self, low: usize, high: usize) -> usize {
        if low >= high {
            return low;
        }
        let span = (high - low) as u64;
        low + (self.next_u64() % span) as usize
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_seed_produces_identical_sequence() {
        let mut a = SeededRng::new(42);
        let mut b = SeededRng::new(42);
        for _ in 0..32 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
    }

    #[test]
    fn different_seeds_diverge() {
        let mut a = SeededRng::new(1);
        let mut b = SeededRng::new(2);
        assert_ne!(a.next_u64(), b.next_u64());
    }

    #[test]
    fn float_and_range_outputs_stay_in_bounds() {
        let mut rng = SeededRng::new(1337);
        for _ in 0..200 {
            let f = rng.next_f64();
            let s = rng.next_signed_f64();
            let i = rng.gen_range_usize(1, 31);
            assert!((0.0..1.0).contains(&f));
            assert!((-1.0..1.0).contains(&s));
            assert!((1..31).contains(&i));
        }
    }
}
