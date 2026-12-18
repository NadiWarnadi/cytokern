// SPDX-License-Identifier: Apache-2.0

//! Model membran, osmosis, termodinamika dasar, dan kinetika enzim universal Cytokern.

use crate::{R_GAS_J_MOL_K, van_t_hoff_pressure_pa};

/// Klasifikasi dinding sel berdasarkan `data/schema.sql`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WallClass {
    None,
    PeptidoglycanThick,
    PeptidoglycanThin,
    Cellulose,
    Chitin,
    Pseudopeptidoglycan,
}

impl WallClass {
    /// Memetakan nilai kolom `wall_class` di SQLite tanpa bergantung pada nama spesies.
    pub fn parse_str(raw: &str) -> Self {
        match raw {
            "peptidoglycan_thick" => Self::PeptidoglycanThick,
            "peptidoglycan_thin" => Self::PeptidoglycanThin,
            "cellulose" => Self::Cellulose,
            "chitin" => Self::Chitin,
            "pseudopeptidoglycan" => Self::Pseudopeptidoglycan,
            _ => Self::None,
        }
    }

    /// Estimasi batas tahanan turgor mekanis sebelum lisis (Pa).
    ///
    /// Nilai ini merupakan baseline struktural (`estimated`) sampai data biomekanika
    /// per spesies/strain ditambahkan ke katalog.
    pub fn burst_pressure_pa(self, wall_thickness_nm: f64) -> f64 {
        let thickness = if wall_thickness_nm.is_finite() && wall_thickness_nm > 0.0 {
            wall_thickness_nm
        } else {
            0.0
        };
        match self {
            Self::None => 5_000.0,
            Self::PeptidoglycanThin => 200_000.0 + thickness * 25_000.0,
            Self::PeptidoglycanThick => 800_000.0 + thickness * 40_000.0,
            Self::Cellulose => 1_000_000.0 + thickness * 15_000.0,
            Self::Chitin => 900_000.0 + thickness * 18_000.0,
            Self::Pseudopeptidoglycan => 600_000.0 + thickness * 30_000.0,
        }
    }
}

/// Properti fisikokimia zat untuk perhitungan permeabilitas membran pasif.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SubstanceProps {
    pub molar_mass_kg_mol: f64,
    pub xlogp: Option<f64>,
    pub net_charge_ph7: i32,
    pub osmotic_factor: f64,
}

/// Karakteristik penghalang membran entitas.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MembraneContext {
    pub has_outer_membrane: bool,
}

/// Estimasi permeabilitas difusi pasif lintas membran lipid (m/s).
///
/// Menjaga hukum fisika utama: muatan listrik (`net_charge_ph7 != 0`) menghalangi
/// penembusan pasif, molekul kecil tak bermuatan (gas/air) cepat menembus membran,
/// dan membran luar Gram-negatif meredam molekul besar atau polar.
pub fn estimate_membrane_permeability_m_s(
    substance: &SubstanceProps,
    membrane: MembraneContext,
) -> f64 {
    if !substance.molar_mass_kg_mol.is_finite() || substance.molar_mass_kg_mol <= 0.0 {
        return 0.0;
    }

    let xlogp = substance
        .xlogp
        .filter(|v| v.is_finite())
        .unwrap_or(0.0)
        .clamp(-6.0, 6.0);
    let lipo_factor = 10.0_f64.powf(0.45 * xlogp);

    let mw_g_mol = substance.molar_mass_kg_mol * 1000.0;
    let size_factor = if mw_g_mol <= 50.0 {
        200.0 / (1.0 + 0.05 * mw_g_mol)
    } else {
        (-(mw_g_mol - 50.0) / 140.0).exp()
    };

    let charge_factor = if substance.net_charge_ph7 == 0 {
        1.0
    } else {
        let abs_q = f64::from(substance.net_charge_ph7.unsigned_abs());
        1.0e-5 / (1.0 + abs_q)
    };

    let outer_membrane_factor = if membrane.has_outer_membrane {
        if mw_g_mol > 600.0 {
            0.01
        } else if xlogp < 0.0 && mw_g_mol > 100.0 {
            0.15
        } else {
            0.5
        }
    } else {
        1.0
    };

    let base_p_m_s = 1.0e-6;
    (base_p_m_s * lipo_factor * size_factor * charge_factor * outer_membrane_factor)
        .clamp(0.0, 1.0e-2)
}

/// Fluks molar pasif lintas membran (mol/s). Nilai positif berarti arus masuk ke sel.
pub fn passive_membrane_flux_mol_s(
    permeability_m_s: f64,
    area_m2: f64,
    c_out_mol_m3: f64,
    c_in_mol_m3: f64,
) -> Option<f64> {
    if ![permeability_m_s, area_m2, c_out_mol_m3, c_in_mol_m3]
        .iter()
        .all(|v| v.is_finite())
        || permeability_m_s < 0.0
        || area_m2 < 0.0
        || c_out_mol_m3 < 0.0
        || c_in_mol_m3 < 0.0
    {
        return None;
    }
    Some(permeability_m_s * area_m2 * (c_out_mol_m3 - c_in_mol_m3))
}

/// Status mekanis sel akibat selisih tekanan osmotik.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OsmoticStatus {
    Lysis,
    HypotonicSwelling,
    Balanced,
    HypertonicShrinking,
}

/// Mengevaluasi selisih tekanan osmotik (`Pi_in - Pi_out`, Pa) dan status dinding sel.
pub fn evaluate_osmotic_status(
    temp_k: f64,
    osm_in_mol_m3: f64,
    osm_out_mol_m3: f64,
    wall_class: WallClass,
    wall_thickness_nm: f64,
) -> Option<(f64, OsmoticStatus)> {
    let p_in = van_t_hoff_pressure_pa(temp_k, osm_in_mol_m3)?;
    let p_out = van_t_hoff_pressure_pa(temp_k, osm_out_mol_m3)?;
    let delta_p = p_in - p_out;
    let burst = wall_class.burst_pressure_pa(wall_thickness_nm);

    let status = if delta_p > burst {
        OsmoticStatus::Lysis
    } else if delta_p > 100.0 {
        OsmoticStatus::HypotonicSwelling
    } else if delta_p < -100.0 {
        OsmoticStatus::HypertonicShrinking
    } else {
        OsmoticStatus::Balanced
    };

    Some((delta_p, status))
}

/// Faktor aktivitas suhu ternormalisasi `[0.0, 1.0]`.
pub fn temp_activity_factor(
    temp_k: f64,
    min_temp_k: f64,
    opt_temp_k: f64,
    max_temp_k: f64,
) -> Option<f64> {
    if !([temp_k, min_temp_k, opt_temp_k, max_temp_k]
        .iter()
        .all(|v| v.is_finite())
        && min_temp_k < opt_temp_k
        && opt_temp_k < max_temp_k)
    {
        return None;
    }
    if temp_k <= min_temp_k || temp_k >= max_temp_k {
        return Some(0.0);
    }
    if temp_k <= opt_temp_k {
        let q10 = 2.0_f64.powf((temp_k - opt_temp_k) / 10.0);
        let q10_min = 2.0_f64.powf((min_temp_k - opt_temp_k) / 10.0);
        Some(((q10 - q10_min) / (1.0 - q10_min)).clamp(0.0, 1.0))
    } else {
        let frac = (temp_k - opt_temp_k) / (max_temp_k - opt_temp_k);
        Some((1.0 - frac * frac).clamp(0.0, 1.0))
    }
}

/// Faktor aktivitas pH berbentuk lonceng Gaussian ternormalisasi `[0.0, 1.0]`.
pub fn ph_activity_factor(ph: f64, opt_ph: f64, sigma_ph: f64) -> Option<f64> {
    if ![ph, opt_ph, sigma_ph].iter().all(|v| v.is_finite()) || sigma_ph <= 0.0 {
        return None;
    }
    let diff = ph - opt_ph;
    Some((-(diff * diff) / (2.0 * sigma_ph * sigma_ph)).exp())
}

/// Menghitung energi bebas Gibbs aktual (J/mol) dari `delta_g0` dan kuosien reaksi `Q`.
pub fn compute_gibbs_delta_g(
    delta_g0_j_mol: f64,
    temp_k: f64,
    reaction_quotient_q: f64,
) -> Option<f64> {
    if ![delta_g0_j_mol, temp_k, reaction_quotient_q]
        .iter()
        .all(|v| v.is_finite())
        || temp_k < 0.0
        || reaction_quotient_q <= 0.0
    {
        return None;
    }
    Some(delta_g0_j_mol + R_GAS_J_MOL_K * temp_k * reaction_quotient_q.ln())
}

/// Jenis regulasi/inhibisi reaksi sesuai tabel `interactions`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InteractionKind {
    CompetitiveInhibition,
    NoncompetitiveInhibition,
    AllostericInhibition,
    Activation,
}

/// Efek satu modulator (obat/metabolit/ligan) terhadap enzim target.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ModifierEffect {
    pub kind: InteractionKind,
    pub concentration_mol_m3: f64,
    pub ki_or_kd_mol_m3: f64,
    /// Penguat aktivitas untuk tipe `Activation` (diabaikan untuk inhibisi).
    pub alpha: f64,
}

/// Parameter reaksi enzimatik Michaelis–Menten multi-substrat.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReactionKinetics {
    pub kcat_s_inv: f64,
    pub enzyme_conc_mol_m3: f64,
    pub km_mol_m3: f64,
}

impl ReactionKinetics {
    /// Menghitung laju reaksi (`mol / (m^3 * s)`) dengan koreksi suhu, pH, dan modulator.
    pub fn rate_mol_m3_s(
        &self,
        substrate_concs_mol_m3: &[f64],
        modifiers: &[ModifierEffect],
        temp_factor: f64,
        ph_factor: f64,
    ) -> Option<f64> {
        if ![
            self.kcat_s_inv,
            self.enzyme_conc_mol_m3,
            self.km_mol_m3,
            temp_factor,
            ph_factor,
        ]
        .iter()
        .all(|v| v.is_finite())
            || self.kcat_s_inv < 0.0
            || self.enzyme_conc_mol_m3 < 0.0
            || self.km_mol_m3 <= 0.0
            || temp_factor < 0.0
            || ph_factor < 0.0
        {
            return None;
        }
        if substrate_concs_mol_m3.is_empty() {
            return Some(0.0);
        }

        let mut km_scale = 1.0_f64;
        let mut reg_factor = 1.0_f64;
        for m in modifiers {
            if ![m.concentration_mol_m3, m.ki_or_kd_mol_m3]
                .iter()
                .all(|v| v.is_finite())
                || m.concentration_mol_m3 < 0.0
                || m.ki_or_kd_mol_m3 <= 0.0
            {
                return None;
            }
            let ratio = m.concentration_mol_m3 / m.ki_or_kd_mol_m3;
            match m.kind {
                InteractionKind::CompetitiveInhibition => {
                    km_scale += ratio;
                }
                InteractionKind::NoncompetitiveInhibition
                | InteractionKind::AllostericInhibition => {
                    reg_factor /= 1.0 + ratio;
                }
                InteractionKind::Activation => {
                    if !m.alpha.is_finite() || m.alpha < 0.0 {
                        return None;
                    }
                    let frac =
                        m.concentration_mol_m3 / (m.ki_or_kd_mol_m3 + m.concentration_mol_m3);
                    reg_factor *= 1.0 + m.alpha * frac;
                }
            }
        }

        let km_app = self.km_mol_m3 * km_scale;
        let mut saturation = 1.0_f64;
        for &s in substrate_concs_mol_m3 {
            if !s.is_finite() || s < 0.0 {
                return None;
            }
            saturation *= s / (km_app + s);
        }

        Some(
            self.kcat_s_inv
                * self.enzyme_conc_mol_m3
                * temp_factor
                * ph_factor
                * reg_factor
                * saturation,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn charge_blocks_passive_permeation_even_with_positive_xlogp() {
        let o2 = SubstanceProps {
            molar_mass_kg_mol: 0.032,
            xlogp: Some(-1.1),
            net_charge_ph7: 0,
            osmotic_factor: 1.0,
        };
        let chloride = SubstanceProps {
            molar_mass_kg_mol: 0.03545,
            xlogp: Some(0.8),
            net_charge_ph7: -1,
            osmotic_factor: 1.0,
        };
        let ampicillin = SubstanceProps {
            molar_mass_kg_mol: 0.34940,
            xlogp: Some(-1.1),
            net_charge_ph7: 0,
            osmotic_factor: 1.0,
        };

        let gram_pos = MembraneContext {
            has_outer_membrane: false,
        };
        let gram_neg = MembraneContext {
            has_outer_membrane: true,
        };

        let p_o2 = estimate_membrane_permeability_m_s(&o2, gram_pos);
        let p_cl = estimate_membrane_permeability_m_s(&chloride, gram_pos);
        let p_amp_pos = estimate_membrane_permeability_m_s(&ampicillin, gram_pos);
        let p_amp_neg = estimate_membrane_permeability_m_s(&ampicillin, gram_neg);

        assert!(
            p_o2 > p_cl * 1000.0,
            "O2 harus jauh lebih permeabel dari Cl-"
        );
        assert!(
            p_amp_pos > p_amp_neg,
            "membran luar Gram-negatif harus menahan ampisilin"
        );
    }

    #[test]
    fn osmosis_lyses_wallless_cell_but_not_thick_peptidoglycan() {
        // Selisih ~25.8 kPa (10 mM lebih pekat di dalam sel pada 37 C)
        let (_, naked) = evaluate_osmotic_status(310.15, 10.0, 0.0, WallClass::None, 0.0).unwrap();
        let (_, gram_pos) =
            evaluate_osmotic_status(310.15, 10.0, 0.0, WallClass::PeptidoglycanThick, 30.0)
                .unwrap();
        let (_, hyper) = evaluate_osmotic_status(310.15, 10.0, 20.0, WallClass::None, 0.0).unwrap();

        assert_eq!(naked, OsmoticStatus::Lysis);
        assert_eq!(gram_pos, OsmoticStatus::HypotonicSwelling);
        assert_eq!(hyper, OsmoticStatus::HypertonicShrinking);
    }

    #[test]
    fn enzyme_kinetics_respects_temp_ph_and_inhibition() {
        let rxn = ReactionKinetics {
            kcat_s_inv: 100.0,
            enzyme_conc_mol_m3: 1.0e-3,
            km_mol_m3: 1.0,
        };

        let t_opt = temp_activity_factor(310.15, 281.15, 310.15, 321.15).unwrap();
        let t_hot = temp_activity_factor(325.0, 281.15, 310.15, 321.15).unwrap();
        let ph_opt = ph_activity_factor(7.0, 7.0, 1.5).unwrap();
        let ph_acid = ph_activity_factor(4.0, 7.0, 1.5).unwrap();

        let base = rxn.rate_mol_m3_s(&[1.0], &[], t_opt, ph_opt).unwrap();
        let inhibited_comp = rxn
            .rate_mol_m3_s(
                &[1.0],
                &[ModifierEffect {
                    kind: InteractionKind::CompetitiveInhibition,
                    concentration_mol_m3: 2.0,
                    ki_or_kd_mol_m3: 1.0,
                    alpha: 0.0,
                }],
                t_opt,
                ph_opt,
            )
            .unwrap();
        let inhibited_noncomp = rxn
            .rate_mol_m3_s(
                &[1.0],
                &[ModifierEffect {
                    kind: InteractionKind::NoncompetitiveInhibition,
                    concentration_mol_m3: 1.0,
                    ki_or_kd_mol_m3: 1.0,
                    alpha: 0.0,
                }],
                t_opt,
                ph_opt,
            )
            .unwrap();
        let denatured = rxn.rate_mol_m3_s(&[1.0], &[], t_hot, ph_opt).unwrap();
        let acidic = rxn.rate_mol_m3_s(&[1.0], &[], t_opt, ph_acid).unwrap();

        assert!((base - 0.05).abs() < 1e-12);
        assert!(inhibited_comp < base);
        assert!((inhibited_noncomp - 0.025).abs() < 1e-12);
        assert_eq!(denatured, 0.0);
        assert!(acidic < base * 0.2);
    }

    #[test]
    fn gibbs_delta_g_matches_equilibrium_shift() {
        // Pada Q = 1.0, ln(Q) = 0 -> Delta G == Delta G0
        let dg_std = compute_gibbs_delta_g(-10_000.0, 310.15, 1.0).unwrap();
        let dg_prod_high = compute_gibbs_delta_g(-10_000.0, 310.15, 100.0).unwrap();
        assert!((dg_std - (-10_000.0)).abs() < 1e-12);
        assert!(dg_prod_high > dg_std);
    }
}
