// SPDX-License-Identifier: Apache-2.0

//! Grid difusi spasial 2D Finite Volume dengan kondisi batas zero-flux (Neumann).

use std::error::Error;
use std::fmt;

/// Batas stabilitas bilangan Fourier per sub-step (di bawah batas teoritis 0.25).
pub const MAX_STABLE_FO: f64 = 0.20;
/// Batas atas sub-step per panggilan `step()` untuk mencegah hang akibat `dt` ekstrem.
pub const MAX_SUBSTEPS: usize = 100_000;

/// Kesalahan validasi parameter atau langkah waktu pada `DiffusionGrid`.
#[derive(Debug, Clone, PartialEq)]
pub enum DiffusionError {
    ZeroGridDimension,
    GridTooLarge,
    InvalidSpacing,
    InvalidDepth,
    InvalidDiffusionCoeff { index: usize, value: f64 },
    InvalidTimeStep,
    TooManySubsteps { required: f64 },
    OutOfBounds,
    InvalidValue,
}

impl fmt::Display for DiffusionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ZeroGridDimension => write!(f, "dimensi grid harus lebih dari nol"),
            Self::GridTooLarge => write!(f, "ukuran grid atau jumlah zat melampaui batas memori"),
            Self::InvalidSpacing => write!(f, "jarak sel dx_m harus berhingga dan > 0"),
            Self::InvalidDepth => write!(f, "ketebalan medium depth_m harus berhingga dan > 0"),
            Self::InvalidDiffusionCoeff { index, value } => {
                write!(f, "koefisien difusi zat #{index} tidak valid: {value}")
            }
            Self::InvalidTimeStep => write!(f, "langkah waktu dt_s tidak valid"),
            Self::TooManySubsteps { required } => write!(
                f,
                "langkah waktu memerlukan {required:.0} sub-step (melebihi batas {MAX_SUBSTEPS}); perkecil dt atau gunakan solver implisit"
            ),
            Self::OutOfBounds => write!(f, "indeks zat atau koordinat sel di luar batas grid"),
            Self::InvalidValue => write!(f, "nilai konsentrasi harus berhingga dan tidak negatif"),
        }
    }
}

impl Error for DiffusionError {}

/// Grid 2D seragam untuk difusi banyak zat secara kontinu (`mol/m^3` = `mM`).
#[derive(Debug, Clone)]
pub struct DiffusionGrid {
    width: usize,
    height: usize,
    dx_m: f64,
    depth_m: f64,
    diffusion_coeffs_m2_s: Vec<f64>,
    /// Layout datar: `s * (width * height) + y * width + x`.
    concentrations: Vec<f64>,
    /// Buffer sementara berukuran `width * height` agar `step()` bebas alokasi heap.
    scratch: Vec<f64>,
}

impl DiffusionGrid {
    /// Membuat grid baru dengan seluruh konsentrasi awal bernilai 0.0 mol/m^3.
    pub fn new(
        width: usize,
        height: usize,
        dx_m: f64,
        depth_m: f64,
        diffusion_coeffs_m2_s: Vec<f64>,
    ) -> Result<Self, DiffusionError> {
        if width == 0 || height == 0 {
            return Err(DiffusionError::ZeroGridDimension);
        }
        if !dx_m.is_finite() || dx_m <= 0.0 {
            return Err(DiffusionError::InvalidSpacing);
        }
        if !depth_m.is_finite() || depth_m <= 0.0 {
            return Err(DiffusionError::InvalidDepth);
        }
        for (index, &value) in diffusion_coeffs_m2_s.iter().enumerate() {
            if !value.is_finite() || value < 0.0 {
                return Err(DiffusionError::InvalidDiffusionCoeff { index, value });
            }
        }

        let cell_count = width
            .checked_mul(height)
            .ok_or(DiffusionError::GridTooLarge)?;
        let total_slots = diffusion_coeffs_m2_s
            .len()
            .checked_mul(cell_count)
            .ok_or(DiffusionError::GridTooLarge)?;

        Ok(Self {
            width,
            height,
            dx_m,
            depth_m,
            diffusion_coeffs_m2_s,
            concentrations: vec![0.0; total_slots],
            scratch: vec![0.0; cell_count],
        })
    }

    pub fn width(&self) -> usize {
        self.width
    }

    pub fn height(&self) -> usize {
        self.height
    }

    pub fn dx_m(&self) -> f64 {
        self.dx_m
    }

    pub fn depth_m(&self) -> f64 {
        self.depth_m
    }

    /// Volume satu sel grid dalam m^3 (`dx * dy * depth`).
    pub fn cell_volume_m3(&self) -> f64 {
        self.dx_m * self.dx_m * self.depth_m
    }

    pub fn substance_count(&self) -> usize {
        self.diffusion_coeffs_m2_s.len()
    }

    fn slot(&self, substance_idx: usize, x: usize, y: usize) -> Option<usize> {
        if substance_idx >= self.diffusion_coeffs_m2_s.len() || x >= self.width || y >= self.height
        {
            return None;
        }
        let cell_count = self.width * self.height;
        Some(substance_idx * cell_count + y * self.width + x)
    }

    pub fn get(&self, substance_idx: usize, x: usize, y: usize) -> Option<f64> {
        let idx = self.slot(substance_idx, x, y)?;
        Some(self.concentrations[idx])
    }

    pub fn set(
        &mut self,
        substance_idx: usize,
        x: usize,
        y: usize,
        concentration_mol_m3: f64,
    ) -> Result<(), DiffusionError> {
        if !concentration_mol_m3.is_finite() || concentration_mol_m3 < 0.0 {
            return Err(DiffusionError::InvalidValue);
        }
        let idx = self
            .slot(substance_idx, x, y)
            .ok_or(DiffusionError::OutOfBounds)?;
        self.concentrations[idx] = concentration_mol_m3;
        Ok(())
    }

    pub fn fill(
        &mut self,
        substance_idx: usize,
        concentration_mol_m3: f64,
    ) -> Result<(), DiffusionError> {
        if substance_idx >= self.diffusion_coeffs_m2_s.len() {
            return Err(DiffusionError::OutOfBounds);
        }
        if !concentration_mol_m3.is_finite() || concentration_mol_m3 < 0.0 {
            return Err(DiffusionError::InvalidValue);
        }
        let cell_count = self.width * self.height;
        let start = substance_idx * cell_count;
        self.concentrations[start..start + cell_count].fill(concentration_mol_m3);
        Ok(())
    }

    /// Total mol zat pada seluruh grid tertutup.
    pub fn total_moles(&self, substance_idx: usize) -> Option<f64> {
        if substance_idx >= self.diffusion_coeffs_m2_s.len() {
            return None;
        }
        let cell_count = self.width * self.height;
        let start = substance_idx * cell_count;
        let sum_conc: f64 = self.concentrations[start..start + cell_count].iter().sum();
        Some(sum_conc * self.cell_volume_m3())
    }

    /// Memajukan difusi sebesar `dt_s` detik; mengembalikan jumlah sub-step maksimum.
    pub fn step(&mut self, dt_s: f64) -> Result<usize, DiffusionError> {
        if !dt_s.is_finite() || dt_s < 0.0 {
            return Err(DiffusionError::InvalidTimeStep);
        }
        if dt_s == 0.0 || self.diffusion_coeffs_m2_s.is_empty() {
            return Ok(0);
        }

        let cell_count = self.width * self.height;
        let inv_dx_sq = 1.0 / (self.dx_m * self.dx_m);
        let mut max_substeps = 0_usize;

        for (s_idx, &d_coeff) in self.diffusion_coeffs_m2_s.iter().enumerate() {
            if d_coeff == 0.0 {
                continue;
            }

            let fo_total = d_coeff * dt_s * inv_dx_sq;
            if !fo_total.is_finite() {
                return Err(DiffusionError::InvalidTimeStep);
            }

            let raw_substeps = (fo_total / MAX_STABLE_FO).ceil();
            if !raw_substeps.is_finite() || raw_substeps > MAX_SUBSTEPS as f64 {
                return Err(DiffusionError::TooManySubsteps {
                    required: raw_substeps,
                });
            }
            let substeps = if raw_substeps < 1.0 {
                1_usize
            } else {
                raw_substeps as usize
            };
            let fo_sub = fo_total / (substeps as f64);
            max_substeps = max_substeps.max(substeps);

            let start = s_idx * cell_count;
            let curr = &mut self.concentrations[start..start + cell_count];

            for _ in 0..substeps {
                self.scratch.copy_from_slice(curr);

                // Fluks horizontal antar sel: (x, y) <-> (x + 1, y)
                for y in 0..self.height {
                    let row = y * self.width;
                    for x in 0..(self.width - 1) {
                        let a = row + x;
                        let b = a + 1;
                        let flux = fo_sub * (curr[a] - curr[b]);
                        self.scratch[a] -= flux;
                        self.scratch[b] += flux;
                    }
                }

                // Fluks vertikal antar sel: (x, y) <-> (x, y + 1)
                for y in 0..(self.height - 1) {
                    let row = y * self.width;
                    for x in 0..self.width {
                        let a = row + x;
                        let b = a + self.width;
                        let flux = fo_sub * (curr[a] - curr[b]);
                        self.scratch[a] -= flux;
                        self.scratch[b] += flux;
                    }
                }

                curr.copy_from_slice(&self.scratch);
            }
        }

        Ok(max_substeps)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conserves_mass_in_closed_domain() {
        let mut grid =
            DiffusionGrid::new(32, 32, 500e-6 / 32.0, 10e-6, vec![9.0e-10, 6.4e-10]).unwrap();
        grid.set(0, 16, 16, 100.0).unwrap();
        grid.set(1, 8, 24, 50.0).unwrap();

        let before_0 = grid.total_moles(0).unwrap();
        let before_1 = grid.total_moles(1).unwrap();

        for _ in 0..200 {
            grid.step(0.1).unwrap();
        }

        let after_0 = grid.total_moles(0).unwrap();
        let after_1 = grid.total_moles(1).unwrap();
        let rel_err_0 = (after_0 - before_0).abs() / before_0;
        let rel_err_1 = (after_1 - before_1).abs() / before_1;

        assert!(
            rel_err_0 < 1e-12,
            "galat massa zat 0 terlalu besar: {rel_err_0}"
        );
        assert!(
            rel_err_1 < 1e-12,
            "galat massa zat 1 terlalu besar: {rel_err_1}"
        );
    }

    #[test]
    fn lighter_fast_molecule_spreads_further_and_stays_non_negative() {
        let mut grid = DiffusionGrid::new(25, 25, 10e-6, 10e-6, vec![1.6e-9, 6.0e-10]).unwrap();
        grid.set(0, 12, 12, 10.0).unwrap();
        grid.set(1, 12, 12, 10.0).unwrap();

        for _ in 0..50 {
            grid.step(0.1).unwrap();
        }

        let center_fast = grid.get(0, 12, 12).unwrap();
        let center_slow = grid.get(1, 12, 12).unwrap();
        let neighbor_fast = grid.get(0, 13, 12).unwrap();
        let corner_fast = grid.get(0, 0, 0).unwrap();

        assert!(center_fast < center_slow);
        assert!(neighbor_fast > 0.0);
        assert!(corner_fast >= 0.0);
    }

    #[test]
    fn uniform_field_stays_in_equilibrium() {
        let mut grid = DiffusionGrid::new(16, 16, 10e-6, 10e-6, vec![9.0e-10]).unwrap();
        grid.fill(0, 5.0).unwrap();

        grid.step(1.0).unwrap();

        for y in 0..16 {
            for x in 0..16 {
                let c = grid.get(0, x, y).unwrap();
                assert!((c - 5.0).abs() < 1e-15);
            }
        }
    }
}
