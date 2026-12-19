// SPDX-License-Identifier: Apache-2.0

//! Matriks stoikiometri sparse (CSC) berbasis indeks integer rapat untuk jaringan reaksi & transport.

use std::collections::BTreeMap;
use std::error::Error;
use std::fmt;

/// Kesalahan konstruksi atau evaluasi `StoichiometryMatrix`.
#[derive(Debug, Clone, PartialEq)]
pub enum StoichError {
    InvalidCoeff {
        reaction_idx: usize,
        value: f64,
    },
    InvalidFlux {
        reaction_idx: usize,
        value: f64,
    },
    InvalidTimeStep,
    SpeciesOutOfBounds {
        reaction_idx: usize,
        species_idx: usize,
    },
    DimensionMismatch {
        expected: usize,
        actual: usize,
    },
    ReactionOutOfBounds {
        reaction_idx: usize,
    },
}

impl fmt::Display for StoichError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidCoeff {
                reaction_idx,
                value,
            } => {
                write!(
                    f,
                    "koefisien stoikiometri pada reaksi #{reaction_idx} tidak valid: {value}"
                )
            }
            Self::InvalidFlux {
                reaction_idx,
                value,
            } => {
                write!(f, "fluks pada reaksi #{reaction_idx} tidak valid: {value}")
            }
            Self::InvalidTimeStep => write!(f, "langkah waktu dt_s harus berhingga dan >= 0"),
            Self::SpeciesOutOfBounds {
                reaction_idx,
                species_idx,
            } => write!(
                f,
                "indeks spesies #{species_idx} pada reaksi #{reaction_idx} di luar batas"
            ),
            Self::DimensionMismatch { expected, actual } => {
                write!(
                    f,
                    "panjang vektor tidak cocok: diharapkan {expected}, diterima {actual}"
                )
            }
            Self::ReactionOutOfBounds { reaction_idx } => {
                write!(f, "indeks reaksi #{reaction_idx} di luar batas")
            }
        }
    }
}

impl Error for StoichError {}

/// Satu partisipan reaksi bertanda (negatif = substrat, positif = produk).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StoichTerm {
    pub species_idx: usize,
    pub coeff: f64,
}

/// Definisi satu kolom reaksi berbasis indeks integer rapat (tanpa string).
#[derive(Debug, Clone, PartialEq)]
pub struct StoichReaction {
    pub is_reversible: bool,
    pub terms: Vec<StoichTerm>,
}

/// Matriks stoikiometri sparse format CSC (*Compressed Sparse Column*).
///
/// Baris merepresentasikan spesies unik `(substance_id, compartment_id)` sehingga
/// reaksi *transporter* antar kompartemen tidak saling meniadakan.
#[derive(Debug, Clone)]
pub struct StoichiometryMatrix {
    species_count: usize,
    reaction_count: usize,
    /// Offset awal tiap kolom reaksi pada `row_indices` dan `values` (panjang `reaction_count + 1`).
    col_ptrs: Vec<usize>,
    /// Indeks baris spesies untuk setiap entri non-nol.
    row_indices: Vec<usize>,
    /// Koefisien stoikiometri bertanda (negatif = dikonsumsi, positif = dihasilkan).
    values: Vec<f64>,
    /// Arah reversibilitas tiap reaksi (panjang `reaction_count`).
    reversible: Vec<bool>,
}

impl StoichiometryMatrix {
    /// Membangun matriks sparse CSC secara deterministik dari daftar reaksi integer.
    pub fn from_reactions(
        species_count: usize,
        reactions: &[StoichReaction],
    ) -> Result<Self, StoichError> {
        let mut col_ptrs = Vec::with_capacity(reactions.len() + 1);
        let mut row_indices = Vec::new();
        let mut values = Vec::new();
        let mut reversible = Vec::with_capacity(reactions.len());

        col_ptrs.push(0);

        for (reaction_idx, rxn) in reactions.iter().enumerate() {
            let mut merged: BTreeMap<usize, f64> = BTreeMap::new();
            for term in &rxn.terms {
                if !term.coeff.is_finite() {
                    return Err(StoichError::InvalidCoeff {
                        reaction_idx,
                        value: term.coeff,
                    });
                }
                if term.species_idx >= species_count {
                    return Err(StoichError::SpeciesOutOfBounds {
                        reaction_idx,
                        species_idx: term.species_idx,
                    });
                }
                if term.coeff == 0.0 {
                    continue;
                }
                *merged.entry(term.species_idx).or_insert(0.0) += term.coeff;
            }

            for (species_idx, net_coeff) in merged {
                if net_coeff.abs() > 1e-12 {
                    row_indices.push(species_idx);
                    values.push(net_coeff);
                }
            }
            col_ptrs.push(row_indices.len());
            reversible.push(rxn.is_reversible);
        }

        Ok(Self {
            species_count,
            reaction_count: reactions.len(),
            col_ptrs,
            row_indices,
            values,
            reversible,
        })
    }

    pub fn species_count(&self) -> usize {
        self.species_count
    }

    pub fn reaction_count(&self) -> usize {
        self.reaction_count
    }

    pub fn nnz(&self) -> usize {
        self.values.len()
    }

    /// Rasio elemen nol pada matriks dalam rentang `[0.0, 1.0]`.
    pub fn sparsity(&self) -> f64 {
        let total = self.species_count.saturating_mul(self.reaction_count);
        if total == 0 {
            return 0.0;
        }
        let non_zeros = self.values.len().min(total);
        (total - non_zeros) as f64 / total as f64
    }

    pub fn is_reversible(&self, reaction_idx: usize) -> Option<bool> {
        self.reversible.get(reaction_idx).copied()
    }

    /// Iterasi pasangan `(species_idx, coeff)` non-nol pada satu kolom reaksi.
    pub fn column(&self, reaction_idx: usize) -> Option<impl Iterator<Item = (usize, f64)> + '_> {
        let start = *self.col_ptrs.get(reaction_idx)?;
        let end = *self.col_ptrs.get(reaction_idx + 1)?;
        Some(
            self.row_indices[start..end]
                .iter()
                .copied()
                .zip(self.values[start..end].iter().copied()),
        )
    }

    /// Menghitung `out_rates = S * fluxes` (laju perubahan konsentrasi, bebas alokasi heap).
    pub fn apply_fluxes(&self, fluxes: &[f64], out_rates: &mut [f64]) -> Result<(), StoichError> {
        if fluxes.len() != self.reaction_count {
            return Err(StoichError::DimensionMismatch {
                expected: self.reaction_count,
                actual: fluxes.len(),
            });
        }
        if out_rates.len() != self.species_count {
            return Err(StoichError::DimensionMismatch {
                expected: self.species_count,
                actual: out_rates.len(),
            });
        }

        out_rates.fill(0.0);

        for (reaction_idx, &flux) in fluxes.iter().enumerate() {
            if !flux.is_finite() {
                return Err(StoichError::InvalidFlux {
                    reaction_idx,
                    value: flux,
                });
            }
            if flux == 0.0 {
                continue;
            }
            let start = self.col_ptrs[reaction_idx];
            let end = self.col_ptrs[reaction_idx + 1];
            for (&row, &coeff) in self.row_indices[start..end]
                .iter()
                .zip(&self.values[start..end])
            {
                out_rates[row] += coeff * flux;
            }
        }

        Ok(())
    }

    /// Memajukan konsentrasi sebesar `dt_s` dengan pemotongan proporsional agar tak pernah negatif.
    ///
    /// Mengembalikan fraksi langkah efektif `scale` di rentang `[0.0, 1.0]`.
    pub fn step_concentrations(
        &self,
        concs: &mut [f64],
        fluxes: &[f64],
        dt_s: f64,
        scratch_rates: &mut [f64],
    ) -> Result<f64, StoichError> {
        if !dt_s.is_finite() || dt_s < 0.0 {
            return Err(StoichError::InvalidTimeStep);
        }
        if concs.len() != self.species_count {
            return Err(StoichError::DimensionMismatch {
                expected: self.species_count,
                actual: concs.len(),
            });
        }
        if dt_s == 0.0 {
            return Ok(1.0);
        }

        self.apply_fluxes(fluxes, scratch_rates)?;

        let mut scale = 1.0_f64;
        for (&c, &rate) in concs.iter().zip(scratch_rates.iter()) {
            let delta = rate * dt_s;
            if delta < 0.0 {
                let max_step = if c <= 0.0 { 0.0 } else { c / (-delta) };
                scale = scale.min(max_step);
            }
        }

        if scale > 0.0 {
            let eff_dt = dt_s * scale;
            for (c, &rate) in concs.iter_mut().zip(scratch_rates.iter()) {
                *c = (*c + rate * eff_dt).max(0.0);
            }
        }

        Ok(scale)
    }

    /// Menghitung selisih massa molar bersih `sum(S_ij * M_i)` (kg/mol) untuk satu reaksi.
    ///
    /// Mengembalikan `Ok(None)` jika ada partisipan yang belum memiliki massa molar.
    pub fn reaction_mass_delta(
        &self,
        species_molar_mass_kg_mol: &[Option<f64>],
        reaction_idx: usize,
    ) -> Result<Option<f64>, StoichError> {
        if species_molar_mass_kg_mol.len() != self.species_count {
            return Err(StoichError::DimensionMismatch {
                expected: self.species_count,
                actual: species_molar_mass_kg_mol.len(),
            });
        }
        let Some(col) = self.column(reaction_idx) else {
            return Err(StoichError::ReactionOutOfBounds { reaction_idx });
        };

        let mut delta = 0.0_f64;
        for (species_idx, coeff) in col {
            let Some(mw) = species_molar_mass_kg_mol[species_idx] else {
                return Ok(None);
            };
            if !mw.is_finite() {
                return Ok(None);
            }
            delta += coeff * mw;
        }
        Ok(Some(delta))
    }

    /// Mengembalikan residual absolut maksimum dari `S * v` (untuk verifikasi steady-state FBA).
    pub fn max_abs_residual(
        &self,
        fluxes: &[f64],
        scratch_rates: &mut [f64],
    ) -> Result<f64, StoichError> {
        self.apply_fluxes(fluxes, scratch_rates)?;
        Ok(scratch_rates
            .iter()
            .map(|v| v.abs())
            .fold(0.0_f64, f64::max))
    }

    /// Memvalidasi bahwa fluks reaksi ireversibel tidak bernilai negatif.
    pub fn respects_reversibility(&self, fluxes: &[f64]) -> Result<bool, StoichError> {
        if fluxes.len() != self.reaction_count {
            return Err(StoichError::DimensionMismatch {
                expected: self.reaction_count,
                actual: fluxes.len(),
            });
        }
        for (reaction_idx, (&flux, &is_rev)) in fluxes.iter().zip(&self.reversible).enumerate() {
            if !flux.is_finite() {
                return Err(StoichError::InvalidFlux {
                    reaction_idx,
                    value: flux,
                });
            }
            if !is_rev && flux < -1e-12 {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builds_csc_merges_duplicates_and_preserves_transporter() {
        // Spesies: 0=A[ext], 1=A[cyt], 2=B[cyt]
        let reactions = vec![
            StoichReaction {
                is_reversible: false,
                terms: vec![
                    StoichTerm {
                        species_idx: 1,
                        coeff: -0.5,
                    },
                    StoichTerm {
                        species_idx: 1,
                        coeff: -0.5,
                    },
                    StoichTerm {
                        species_idx: 2,
                        coeff: 1.0,
                    },
                ],
            },
            StoichReaction {
                is_reversible: true,
                terms: vec![
                    StoichTerm {
                        species_idx: 0,
                        coeff: -1.0,
                    },
                    StoichTerm {
                        species_idx: 1,
                        coeff: 1.0,
                    },
                ],
            },
            StoichReaction {
                is_reversible: true,
                terms: vec![
                    StoichTerm {
                        species_idx: 2,
                        coeff: -1.0,
                    },
                    StoichTerm {
                        species_idx: 2,
                        coeff: 1.0,
                    },
                ],
            },
        ];

        let matrix = StoichiometryMatrix::from_reactions(3, &reactions).unwrap();
        assert_eq!(matrix.species_count(), 3);
        assert_eq!(matrix.reaction_count(), 3);
        assert_eq!(matrix.nnz(), 4);
        assert!((matrix.sparsity() - (5.0 / 9.0)).abs() < 1e-12);

        let col0: Vec<(usize, f64)> = matrix.column(0).unwrap().collect();
        let col1: Vec<(usize, f64)> = matrix.column(1).unwrap().collect();
        let col2: Vec<(usize, f64)> = matrix.column(2).unwrap().collect();
        assert_eq!(col0, vec![(1, -1.0), (2, 1.0)]);
        assert_eq!(col1, vec![(0, -1.0), (1, 1.0)]);
        assert!(col2.is_empty());
    }

    #[test]
    fn steady_state_flux_zeroes_residual() {
        // Siklus tertutup A[cyt] -> B[cyt] -> A[cyt]
        let reactions = vec![
            StoichReaction {
                is_reversible: false,
                terms: vec![
                    StoichTerm {
                        species_idx: 0,
                        coeff: -1.0,
                    },
                    StoichTerm {
                        species_idx: 1,
                        coeff: 1.0,
                    },
                ],
            },
            StoichReaction {
                is_reversible: false,
                terms: vec![
                    StoichTerm {
                        species_idx: 1,
                        coeff: -1.0,
                    },
                    StoichTerm {
                        species_idx: 0,
                        coeff: 1.0,
                    },
                ],
            },
        ];
        let matrix = StoichiometryMatrix::from_reactions(2, &reactions).unwrap();
        let mut scratch = vec![0.0; 2];
        let max_res = matrix.max_abs_residual(&[3.5, 3.5], &mut scratch).unwrap();
        assert!(max_res < 1e-15);
    }

    #[test]
    fn mass_balance_detects_balanced_and_unbalanced_reactions() {
        let reactions = vec![
            StoichReaction {
                is_reversible: true,
                terms: vec![
                    StoichTerm {
                        species_idx: 0,
                        coeff: -1.0,
                    },
                    StoichTerm {
                        species_idx: 1,
                        coeff: 1.0,
                    },
                ],
            },
            StoichReaction {
                is_reversible: false,
                terms: vec![
                    StoichTerm {
                        species_idx: 1,
                        coeff: -1.0,
                    },
                    StoichTerm {
                        species_idx: 2,
                        coeff: 1.0,
                    },
                ],
            },
        ];
        let matrix = StoichiometryMatrix::from_reactions(3, &reactions).unwrap();
        let masses = vec![Some(0.180), Some(0.180), Some(0.100)];
        let d0 = matrix.reaction_mass_delta(&masses, 0).unwrap().unwrap();
        let d1 = matrix.reaction_mass_delta(&masses, 1).unwrap().unwrap();
        assert!(d0.abs() < 1e-15);
        assert!((d1 - (-0.080)).abs() < 1e-15);

        let incomplete = vec![Some(0.180), None, Some(0.100)];
        assert_eq!(matrix.reaction_mass_delta(&incomplete, 0).unwrap(), None);
    }

    #[test]
    fn step_concentrations_clamps_proportionally_without_negatives() {
        // A + 2 B -> C; B membatasi skala menjadi 0.4
        let reactions = vec![StoichReaction {
            is_reversible: false,
            terms: vec![
                StoichTerm {
                    species_idx: 0,
                    coeff: -1.0,
                },
                StoichTerm {
                    species_idx: 1,
                    coeff: -2.0,
                },
                StoichTerm {
                    species_idx: 2,
                    coeff: 1.0,
                },
            ],
        }];
        let matrix = StoichiometryMatrix::from_reactions(3, &reactions).unwrap();
        let mut concs = vec![10.0, 4.0, 0.0];
        let mut scratch = vec![0.0; 3];
        let scale = matrix
            .step_concentrations(&mut concs, &[5.0], 1.0, &mut scratch)
            .unwrap();

        assert!((scale - 0.4).abs() < 1e-12);
        assert!((concs[0] - 8.0).abs() < 1e-12);
        assert!(concs[1].abs() < 1e-12);
        assert!((concs[2] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn checks_reversibility_and_validation_errors() {
        let reactions = vec![
            StoichReaction {
                is_reversible: false,
                terms: vec![StoichTerm {
                    species_idx: 0,
                    coeff: -1.0,
                }],
            },
            StoichReaction {
                is_reversible: true,
                terms: vec![StoichTerm {
                    species_idx: 0,
                    coeff: 1.0,
                }],
            },
        ];
        let matrix = StoichiometryMatrix::from_reactions(1, &reactions).unwrap();
        assert!(matrix.respects_reversibility(&[1.0, -2.0]).unwrap());
        assert!(!matrix.respects_reversibility(&[-0.5, 0.0]).unwrap());

        let bad_coeff = vec![StoichReaction {
            is_reversible: false,
            terms: vec![StoichTerm {
                species_idx: 0,
                coeff: f64::NAN,
            }],
        }];
        assert!(matches!(
            StoichiometryMatrix::from_reactions(1, &bad_coeff),
            Err(StoichError::InvalidCoeff { .. })
        ));

        let mut concs = vec![1.0];
        let mut scratch = vec![0.0];
        assert_eq!(
            matrix.step_concentrations(&mut concs, &[1.0, 0.0], -1.0, &mut scratch),
            Err(StoichError::InvalidTimeStep)
        );
    }
}
