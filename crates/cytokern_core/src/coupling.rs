// SPDX-License-Identifier: Apache-2.0

//! Kopel operator-splitting: difusi 2D, membran pasif eksak, reaksi/transporter, dan osmosis dinamis.

use std::collections::BTreeMap;
use std::error::Error;
use std::fmt;

use crate::biology::{OsmoticStatus, WallClass, evaluate_osmotic_status};
use crate::diffusion::DiffusionGrid;
use crate::stoichiometry::{StoichReaction, StoichTerm, StoichiometryMatrix};

/// Kesalahan inisialisasi atau eksekusi langkah kopel fisika-biokimia.
#[derive(Debug, Clone, PartialEq)]
pub enum CouplingError {
    InvalidConfig(&'static str),
    EmptySubstances,
    IndexOutOfBounds { label: &'static str, idx: usize },
    Diffusion(String),
    Stoich(String),
}

impl fmt::Display for CouplingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidConfig(msg) => write!(f, "konfigurasi kopel tidak valid: {msg}"),
            Self::EmptySubstances => write!(f, "daftar zat aktif kopel tidak boleh kosong"),
            Self::IndexOutOfBounds { label, idx } => {
                write!(f, "indeks {label} #{idx} di luar batas")
            }
            Self::Diffusion(msg) => write!(f, "galat grid difusi: {msg}"),
            Self::Stoich(msg) => write!(f, "galat matriks stoikiometri: {msg}"),
        }
    }
}

impl Error for CouplingError {}

/// Klasifikasi lokasi kompartemen protein target agar permeasi membran diterapkan akurat.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TargetCompartment {
    Extracellular,
    Periplasm,
    Intracellular,
    NonCellular,
}

impl TargetCompartment {
    pub fn parse_str(compartment_id: Option<&str>, domain_class: &str) -> Self {
        if domain_class == "virus" || domain_class == "viroid" || domain_class == "prion" {
            return Self::NonCellular;
        }
        match compartment_id.unwrap_or("cytoplasm") {
            "extracellular" => Self::Extracellular,
            "periplasm" => Self::Periplasm,
            "capsid" => Self::NonCellular,
            _ => Self::Intracellular,
        }
    }
}

/// Mode inhibisi yang dibaca dari kolom `interactions.interaction_type`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CoupledInhibitionMode {
    Competitive,
    NonCompetitive,
    Allosteric,
    BindingOnly,
}

impl CoupledInhibitionMode {
    pub fn parse_str(interaction_type: &str) -> Self {
        match interaction_type {
            "competitive_inhibition" => Self::Competitive,
            "noncompetitive_inhibition" => Self::NonCompetitive,
            "allosteric_inhibition" => Self::Allosteric,
            _ => Self::BindingOnly,
        }
    }

    pub fn is_inhibitory(self) -> bool {
        matches!(
            self,
            Self::Competitive | Self::NonCompetitive | Self::Allosteric
        )
    }
}

/// Properti fisik zat aktif pada sisi kopel membran dan osmosis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoupledSubstance {
    pub permeability_m_s: f64,
    pub molar_mass_kg_mol: Option<f64>,
    pub osmotic_factor: f64,
}

/// Satu partisipan reaksi yang sudah dipetakan ke indeks integer zat aktif.
#[derive(Debug, Clone, PartialEq)]
pub struct CoupledParticipant {
    pub substance_idx: usize,
    pub compartment_id: String,
    pub is_substrate: bool,
    pub stoich_coeff: f64,
}

/// Definisi reaksi yang dimuat dari SQLite untuk dikopel ke loop simulasi.
#[derive(Debug, Clone, PartialEq)]
pub struct CoupledReactionSpec {
    pub catalyst_protein_id: Option<String>,
    pub is_reversible: bool,
    pub km_mol_m3: Option<f64>,
    pub kcat_s_inv: Option<f64>,
    pub participants: Vec<CoupledParticipant>,
}

/// Relasi interaksi zat -> protein target yang terhubung ke organisme simulasi.
#[derive(Debug, Clone, PartialEq)]
pub struct CoupledInteractionSpec {
    pub actor_substance_idx: usize,
    pub target_protein_id: String,
    pub target_compartment: TargetCompartment,
    pub mode: CoupledInhibitionMode,
    pub ki_or_kd_mol_m3: f64,
}

/// Parameter lingkungan dan sel/koloni pada voxel pusat kopel.
#[derive(Debug, Clone)]
pub struct CoupledCellConfig {
    pub cell_x: usize,
    pub cell_y: usize,
    pub cell_count: f64,
    pub cell_volume_m3: f64,
    pub cell_surface_area_m2: f64,
    pub node_volume_m3: f64,
    pub wall_class: WallClass,
    pub wall_thickness_nm: f64,
    pub is_cellular: bool,
    pub temperature_k: f64,
    pub ph: f64,
    pub opt_temp_k: Option<f64>,
    pub min_temp_k: Option<f64>,
    pub max_temp_k: Option<f64>,
    pub opt_ph: Option<f64>,
    pub base_internal_osm_mol_m3: f64,
    pub base_external_osm_mol_m3: f64,
    pub enable_reactions: bool,
    pub fallback_vmax_mol_m3_s: f64,
    pub fallback_km_mol_m3: f64,
    pub viability_decay_rate_s_inv: f64,
}

/// Laporan hasil satu *tick* simulasi terkopel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoupledStepReport {
    pub substeps: usize,
    pub osmotic_dp_kpa: f64,
    pub osmotic_status: Option<OsmoticStatus>,
    pub viability: f64,
    pub active_flux_l1: f64,
    pub max_occupancy: f64,
    pub reaction_step_scale: f64,
}

#[derive(Debug, Clone)]
struct CompiledRateMeta {
    catalyst_protein_id: Option<String>,
    is_reversible: bool,
    vmax_mol_m3_s: f64,
    km_mol_m3: f64,
    substrates: Vec<(usize, f64)>,
    products: Vec<(usize, f64)>,
}

#[derive(Debug, Clone)]
struct CompiledTransporter {
    meta: CompiledRateMeta,
    ext_terms: Vec<(usize, f64)>,
    int_terms: Vec<(usize, f64)>,
}

/// Luas permukaan bola ekuivalen `A = (36 * pi * V^2)^(1/3)` (m^2).
pub fn sphere_surface_area_m2(volume_m3: f64) -> f64 {
    if !volume_m3.is_finite() || volume_m3 <= 0.0 {
        return 0.0;
    }
    (36.0 * std::f64::consts::PI * volume_m3 * volume_m3).cbrt()
}

/// Faktor aktivitas suhu memakai kurva asimetris Cardinal Temperature Model II (Rosso et al. 1993).
pub fn thermal_activity_factor(
    temp_k: f64,
    opt_temp_k: Option<f64>,
    min_temp_k: Option<f64>,
    max_temp_k: Option<f64>,
) -> f64 {
    let (Some(t_opt), Some(t_min), Some(t_max)) = (opt_temp_k, min_temp_k, max_temp_k) else {
        return 1.0;
    };
    if !(temp_k.is_finite()
        && t_opt.is_finite()
        && t_min.is_finite()
        && t_max.is_finite()
        && t_min < t_opt
        && t_opt < t_max)
    {
        return 1.0;
    }
    if temp_k <= t_min || temp_k >= t_max {
        return 0.0;
    }

    let num = (temp_k - t_max) * (temp_k - t_min).powi(2);
    let inner =
        (t_opt - t_min) * (temp_k - t_opt) - (t_opt - t_max) * (t_opt + t_min - 2.0 * temp_k);
    let den = (t_opt - t_min) * inner;
    if den.abs() < 1e-18 {
        return 0.0;
    }
    (num / den).clamp(0.0, 1.0)
}

/// Faktor aktivitas pH memakai kurva lonceng Gaussian (lebar standar `sigma = 1.5` unit pH).
pub fn ph_activity_factor_bell(ph: f64, opt_ph: Option<f64>) -> f64 {
    let Some(p_opt) = opt_ph else {
        return 1.0;
    };
    if !ph.is_finite() || !p_opt.is_finite() {
        return 1.0;
    }
    let z = (ph - p_opt) / 1.5;
    (-0.5 * z * z).exp().clamp(0.0, 1.0)
}

/// Solusi analitik eksak pertukaran membran pasif antar dua kompartemen tercampur sempurna.
///
/// `conductance_m3_s = P_m_s * A_m2`. Konservasi mol (`v_ext * c_ext + v_int * c_int`) eksak hingga
/// presisi floating-point dan bebas *overshoot* meskipun laju permeasi sangat kaku.
pub fn exact_membrane_exchange(
    c_ext: f64,
    c_int: f64,
    conductance_m3_s: f64,
    v_ext_m3: f64,
    v_int_m3: f64,
    dt_s: f64,
) -> (f64, f64) {
    if conductance_m3_s <= 0.0 || dt_s <= 0.0 || v_ext_m3 <= 0.0 || v_int_m3 <= 0.0 {
        return (c_ext.max(0.0), c_int.max(0.0));
    }

    let v_tot = v_ext_m3 + v_int_m3;
    let c_eq = (v_ext_m3 * c_ext + v_int_m3 * c_int) / v_tot;
    let k_ex = conductance_m3_s * (1.0 / v_int_m3 + 1.0 / v_ext_m3);
    let decay = (-k_ex * dt_s).exp();
    let delta_new = (c_ext - c_int) * decay;

    let c_ext_new = (c_eq + (v_int_m3 / v_tot) * delta_new).max(0.0);
    let c_int_new = (c_eq - (v_ext_m3 / v_tot) * delta_new).max(0.0);
    (c_ext_new, c_int_new)
}

#[allow(clippy::too_many_arguments)]
fn evaluate_rate_with_inhibition(
    meta: &CompiledRateMeta,
    intracellular_concs: &[f64],
    grid: &DiffusionGrid,
    cell_x: usize,
    cell_y: usize,
    is_transporter: bool,
    ext_substances: &[usize],
    env_factor: f64,
    inhib_pairs: &[(CoupledInhibitionMode, f64)],
) -> f64 {
    let mut vmax_scale = env_factor;
    let mut km_scale = 1.0_f64;
    for &(mode, i_over_ki) in inhib_pairs {
        match mode {
            CoupledInhibitionMode::Competitive => km_scale += i_over_ki,
            CoupledInhibitionMode::NonCompetitive | CoupledInhibitionMode::Allosteric => {
                vmax_scale /= 1.0 + i_over_ki;
            }
            CoupledInhibitionMode::BindingOnly => {}
        }
    }

    let km_eff = meta.km_mol_m3 * km_scale;
    if km_eff <= 0.0 || vmax_scale <= 0.0 {
        return 0.0;
    }

    let concentration_of = |s_idx: usize, is_ext: bool| -> f64 {
        if is_transporter && is_ext {
            grid.get(s_idx, cell_x, cell_y).unwrap_or(0.0).max(0.0)
        } else {
            intracellular_concs[s_idx].max(0.0)
        }
    };

    let mut sub_drive = 1.0_f64;
    for &(s_idx, _coeff) in &meta.substrates {
        let is_ext = is_transporter && ext_substances.contains(&s_idx);
        let c = concentration_of(s_idx, is_ext);
        sub_drive *= c / (km_eff + c);
    }

    let net_drive = if meta.is_reversible && !meta.products.is_empty() {
        let mut prod_drive = 1.0_f64;
        for &(s_idx, _coeff) in &meta.products {
            let is_ext = is_transporter && ext_substances.contains(&s_idx);
            let c = concentration_of(s_idx, is_ext);
            prod_drive *= c / (km_eff + c);
        }
        sub_drive - prod_drive
    } else {
        sub_drive
    };

    meta.vmax_mol_m3_s * vmax_scale * net_drive
}

fn compile_rate_meta(
    rxn: &CoupledReactionSpec,
    fallback_vmax_mol_m3_s: f64,
    fallback_km_mol_m3: f64,
) -> CompiledRateMeta {
    // Bila kinetika SQLite lengkap (km & kcat), gunakan nilai basis katalis; bila kosong pakai fallback skenario.
    let (vmax_mol_m3_s, km_mol_m3) = match (rxn.km_mol_m3, rxn.kcat_s_inv) {
        (Some(km), Some(kcat)) if km > 0.0 && kcat > 0.0 => (kcat * 1e-3, km),
        _ => (fallback_vmax_mol_m3_s, fallback_km_mol_m3),
    };

    let mut substrates = Vec::new();
    let mut products = Vec::new();
    for p in &rxn.participants {
        if p.is_substrate {
            substrates.push((p.substance_idx, p.stoich_coeff));
        } else {
            products.push((p.substance_idx, p.stoich_coeff));
        }
    }

    CompiledRateMeta {
        catalyst_protein_id: rxn.catalyst_protein_id.clone(),
        is_reversible: rxn.is_reversible,
        vmax_mol_m3_s,
        km_mol_m3,
        substrates,
        products,
    }
}

/// State koloni/sel terkopel terhadap satu `DiffusionGrid` ekstraseluler.
#[derive(Debug, Clone)]
pub struct CoupledCellState {
    pub config: CoupledCellConfig,
    pub substances: Vec<CoupledSubstance>,
    pub intracellular_concs: Vec<f64>,
    pub interactions: Vec<CoupledInteractionSpec>,
    pub last_occupancies: Vec<f64>,
    pub viability: f64,
    intracellular_matrix: StoichiometryMatrix,
    intracellular_meta: Vec<CompiledRateMeta>,
    transporters: Vec<CompiledTransporter>,
    ext_substances_by_transporter: Vec<Vec<usize>>,
    protein_interactions: BTreeMap<String, Vec<usize>>,
    flux_scratch: Vec<f64>,
    rate_scratch: Vec<f64>,
    inhib_scratch: Vec<(CoupledInhibitionMode, f64)>,
}

impl CoupledCellState {
    pub fn new(
        config: CoupledCellConfig,
        substances: Vec<CoupledSubstance>,
        reactions: &[CoupledReactionSpec],
        interactions: Vec<CoupledInteractionSpec>,
    ) -> Result<Self, CouplingError> {
        if substances.is_empty() {
            return Err(CouplingError::EmptySubstances);
        }
        if !config.cell_count.is_finite() || config.cell_count <= 0.0 {
            return Err(CouplingError::InvalidConfig("cell_count harus > 0"));
        }
        if !config.cell_volume_m3.is_finite() || config.cell_volume_m3 <= 0.0 {
            return Err(CouplingError::InvalidConfig("cell_volume_m3 harus > 0"));
        }
        if !config.cell_surface_area_m2.is_finite() || config.cell_surface_area_m2 < 0.0 {
            return Err(CouplingError::InvalidConfig(
                "cell_surface_area_m2 harus >= 0",
            ));
        }
        if !config.node_volume_m3.is_finite() || config.node_volume_m3 <= 0.0 {
            return Err(CouplingError::InvalidConfig("node_volume_m3 harus > 0"));
        }
        if config.is_cellular && config.cell_count * config.cell_volume_m3 >= config.node_volume_m3
        {
            return Err(CouplingError::InvalidConfig(
                "volume total koloni harus lebih kecil dari volume voxel grid",
            ));
        }
        if !config.fallback_km_mol_m3.is_finite() || config.fallback_km_mol_m3 <= 0.0 {
            return Err(CouplingError::InvalidConfig("fallback_km_mol_m3 harus > 0"));
        }
        if !config.fallback_vmax_mol_m3_s.is_finite() || config.fallback_vmax_mol_m3_s < 0.0 {
            return Err(CouplingError::InvalidConfig(
                "fallback_vmax_mol_m3_s harus >= 0",
            ));
        }
        if !config.viability_decay_rate_s_inv.is_finite() || config.viability_decay_rate_s_inv < 0.0
        {
            return Err(CouplingError::InvalidConfig(
                "viability_decay_rate_s_inv harus >= 0",
            ));
        }

        let sub_count = substances.len();
        let mut stoich_rxns = Vec::new();
        let mut intracellular_meta = Vec::new();
        let mut transporters = Vec::new();
        let mut ext_substances_by_transporter = Vec::new();

        for rxn in reactions {
            for p in &rxn.participants {
                if p.substance_idx >= sub_count {
                    return Err(CouplingError::IndexOutOfBounds {
                        label: "reaction participant substance",
                        idx: p.substance_idx,
                    });
                }
            }

            let meta = compile_rate_meta(
                rxn,
                config.fallback_vmax_mol_m3_s,
                config.fallback_km_mol_m3,
            );
            let touches_ext = rxn
                .participants
                .iter()
                .any(|p| p.compartment_id == "extracellular");

            if touches_ext {
                let mut ext_terms = Vec::new();
                let mut int_terms = Vec::new();
                let mut ext_sub_indices = Vec::new();
                for p in &rxn.participants {
                    let signed = if p.is_substrate {
                        -p.stoich_coeff
                    } else {
                        p.stoich_coeff
                    };
                    if p.compartment_id == "extracellular" {
                        ext_terms.push((p.substance_idx, signed));
                        if p.is_substrate {
                            ext_sub_indices.push(p.substance_idx);
                        }
                    } else {
                        int_terms.push((p.substance_idx, signed));
                    }
                }
                ext_substances_by_transporter.push(ext_sub_indices);
                transporters.push(CompiledTransporter {
                    meta,
                    ext_terms,
                    int_terms,
                });
            } else {
                let terms: Vec<StoichTerm> = rxn
                    .participants
                    .iter()
                    .map(|p| StoichTerm {
                        species_idx: p.substance_idx,
                        coeff: if p.is_substrate {
                            -p.stoich_coeff
                        } else {
                            p.stoich_coeff
                        },
                    })
                    .collect();
                stoich_rxns.push(StoichReaction {
                    is_reversible: rxn.is_reversible,
                    terms,
                });
                intracellular_meta.push(meta);
            }
        }

        let mut protein_interactions: BTreeMap<String, Vec<usize>> = BTreeMap::new();
        for (ix_idx, ix) in interactions.iter().enumerate() {
            if ix.actor_substance_idx >= sub_count {
                return Err(CouplingError::IndexOutOfBounds {
                    label: "interaction actor substance",
                    idx: ix.actor_substance_idx,
                });
            }
            if !ix.ki_or_kd_mol_m3.is_finite() || ix.ki_or_kd_mol_m3 <= 0.0 {
                return Err(CouplingError::InvalidConfig(
                    "interaction ki_or_kd_mol_m3 harus > 0",
                ));
            }
            protein_interactions
                .entry(ix.target_protein_id.clone())
                .or_default()
                .push(ix_idx);
        }

        let intracellular_matrix = StoichiometryMatrix::from_reactions(sub_count, &stoich_rxns)
            .map_err(|err| CouplingError::Stoich(err.to_string()))?;
        let flux_scratch = vec![0.0_f64; intracellular_meta.len()];
        let rate_scratch = vec![0.0_f64; sub_count];
        let last_occupancies = vec![0.0_f64; interactions.len()];

        Ok(Self {
            config,
            substances,
            intracellular_concs: vec![0.0_f64; sub_count],
            interactions,
            last_occupancies,
            viability: 1.0,
            intracellular_matrix,
            intracellular_meta,
            transporters,
            ext_substances_by_transporter,
            protein_interactions,
            flux_scratch,
            rate_scratch,
            inhib_scratch: Vec::new(),
        })
    }

    pub fn total_cell_volume_m3(&self) -> f64 {
        self.config.cell_count * self.config.cell_volume_m3
    }

    pub fn total_membrane_area_m2(&self) -> f64 {
        self.config.cell_count * self.config.cell_surface_area_m2
    }

    /// Total mol sistem (grid ekstraseluler + pool intraseluler) untuk satu zat.
    pub fn total_system_moles(&self, grid: &DiffusionGrid, substance_idx: usize) -> f64 {
        let ext_mol = grid.total_moles(substance_idx).unwrap_or(0.0);
        if !self.config.is_cellular {
            return ext_mol;
        }
        let int_mol = self
            .intracellular_concs
            .get(substance_idx)
            .copied()
            .unwrap_or(0.0)
            * self.total_cell_volume_m3();
        ext_mol + int_mol
    }

    /// Total massa seluruh zat aktif (kg) pada sistem terkopel.
    pub fn total_system_mass_kg(&self, grid: &DiffusionGrid) -> f64 {
        let mut total = 0.0_f64;
        for (idx, sub) in self.substances.iter().enumerate() {
            if let Some(mw) = sub.molar_mass_kg_mol {
                total += self.total_system_moles(grid, idx) * mw;
            }
        }
        total
    }

    /// Okupansi ikatan tertinggi (`0.0..=1.0`) untuk zat tertentu pada interaksi organisme ini.
    pub fn max_occupancy_for_substance(&self, substance_idx: usize) -> Option<f64> {
        let mut found = None;
        for (ix, &occ) in self.interactions.iter().zip(&self.last_occupancies) {
            if ix.actor_substance_idx == substance_idx {
                found = Some(found.map_or(occ, |cur: f64| cur.max(occ)));
            }
        }
        found
    }

    /// Evaluasi osmosis dinamis berdasarkan osmolaritas dasar + zat aktif di dalam/luar sel.
    pub fn evaluate_osmosis(&self, grid: &DiffusionGrid) -> (f64, Option<OsmoticStatus>) {
        if !self.config.is_cellular {
            return (0.0, None);
        }
        let cx = self.config.cell_x;
        let cy = self.config.cell_y;
        let mut c_int_osm = self.config.base_internal_osm_mol_m3;
        let mut c_ext_osm = self.config.base_external_osm_mol_m3;

        for (idx, sub) in self.substances.iter().enumerate() {
            let c_int = self.intracellular_concs[idx].max(0.0);
            let c_ext = grid.get(idx, cx, cy).unwrap_or(0.0).max(0.0);
            c_int_osm += sub.osmotic_factor * c_int;
            c_ext_osm += sub.osmotic_factor * c_ext;
        }

        match evaluate_osmotic_status(
            self.config.temperature_k,
            c_int_osm,
            c_ext_osm,
            self.config.wall_class,
            self.config.wall_thickness_nm,
        ) {
            Some((dp_pa, status)) => (dp_pa / 1000.0, Some(status)),
            None => (0.0, None),
        }
    }

    /// Perbarui okupansi target saja (berguna pada `tick = 0` sebelum langkah pertama).
    pub fn refresh_occupancies(&mut self, grid: &DiffusionGrid) -> f64 {
        let cx = self.config.cell_x;
        let cy = self.config.cell_y;
        let mut max_occ = 0.0_f64;

        for (ix, slot) in self.interactions.iter().zip(&mut self.last_occupancies) {
            let c_eff = match ix.target_compartment {
                TargetCompartment::Extracellular | TargetCompartment::Periplasm => {
                    grid.get(ix.actor_substance_idx, cx, cy).unwrap_or(0.0)
                }
                TargetCompartment::Intracellular => {
                    self.intracellular_concs[ix.actor_substance_idx]
                }
                TargetCompartment::NonCellular => 0.0,
            }
            .max(0.0);

            let occ = if c_eff > 0.0 {
                c_eff / (c_eff + ix.ki_or_kd_mol_m3)
            } else {
                0.0
            };
            *slot = occ;
            max_occ = max_occ.max(occ);
        }

        max_occ
    }

    fn collect_inhibitions(&mut self, catalyst_protein_id: Option<&str>, grid: &DiffusionGrid) {
        self.inhib_scratch.clear();
        let Some(prot_id) = catalyst_protein_id else {
            return;
        };
        let Some(indices) = self.protein_interactions.get(prot_id) else {
            return;
        };
        let cx = self.config.cell_x;
        let cy = self.config.cell_y;
        for &ix_idx in indices {
            let ix = &self.interactions[ix_idx];
            if !ix.mode.is_inhibitory() {
                continue;
            }
            let c_eff = match ix.target_compartment {
                TargetCompartment::Extracellular | TargetCompartment::Periplasm => {
                    grid.get(ix.actor_substance_idx, cx, cy).unwrap_or(0.0)
                }
                TargetCompartment::Intracellular => {
                    self.intracellular_concs[ix.actor_substance_idx]
                }
                TargetCompartment::NonCellular => 0.0,
            }
            .max(0.0);
            if c_eff > 0.0 {
                self.inhib_scratch
                    .push((ix.mode, c_eff / ix.ki_or_kd_mol_m3));
            }
        }
    }

    /// Memajukan sistem terkopel sebesar `dt_s` dengan operator splitting:
    /// (A) Difusi 2D -> (B) Membran pasif eksak -> (C) Reaksi & transporter -> (D) Okupansi, viabilitas & osmosis.
    pub fn step(
        &mut self,
        grid: &mut DiffusionGrid,
        dt_s: f64,
    ) -> Result<CoupledStepReport, CouplingError> {
        if !dt_s.is_finite() || dt_s < 0.0 {
            return Err(CouplingError::InvalidConfig("dt_s harus >= 0"));
        }

        let cx = self.config.cell_x;
        let cy = self.config.cell_y;
        // Validasi indeks node sebelum memutasi state.
        grid.get(0, cx, cy).ok_or_else(|| {
            CouplingError::Diffusion(format!("node sel ({cx}, {cy}) di luar batas grid"))
        })?;

        // A. Difusi ekstraseluler 2D
        let substeps = grid
            .step(dt_s)
            .map_err(|err| CouplingError::Diffusion(err.to_string()))?;

        if !self.config.is_cellular {
            let max_occupancy = self.refresh_occupancies(grid);
            return Ok(CoupledStepReport {
                substeps,
                osmotic_dp_kpa: 0.0,
                osmotic_status: None,
                viability: self.viability,
                active_flux_l1: 0.0,
                max_occupancy,
                reaction_step_scale: 1.0,
            });
        }

        let v_ext_node = self.config.node_volume_m3;
        let v_int_total = self.total_cell_volume_m3();
        let total_area = self.total_membrane_area_m2();

        // B. Pertukaran membran pasif analitik eksak (bebas overshoot & konservasi mol penuh)
        for (idx, sub) in self.substances.iter().enumerate() {
            let c_ext = grid.get(idx, cx, cy).ok_or_else(|| {
                CouplingError::Diffusion(format!("node ({idx}, {cx}, {cy}) di luar batas grid"))
            })?;
            let c_int = self.intracellular_concs[idx];
            let (c_ext_new, c_int_new) = exact_membrane_exchange(
                c_ext,
                c_int,
                sub.permeability_m_s * total_area,
                v_ext_node,
                v_int_total,
                dt_s,
            );
            grid.set(idx, cx, cy, c_ext_new)
                .map_err(|err| CouplingError::Diffusion(err.to_string()))?;
            self.intracellular_concs[idx] = c_int_new;
        }

        // C. Reaksi intraseluler & transporter lintas kompartemen
        let mut active_flux_l1 = 0.0_f64;
        let mut reaction_step_scale = 1.0_f64;

        if self.config.enable_reactions && dt_s > 0.0 {
            let env_factor = thermal_activity_factor(
                self.config.temperature_k,
                self.config.opt_temp_k,
                self.config.min_temp_k,
                self.config.max_temp_k,
            ) * ph_activity_factor_bell(self.config.ph, self.config.opt_ph)
                * self.viability;

            let empty_ext: [usize; 0] = [];
            for r_idx in 0..self.intracellular_meta.len() {
                let catalyst_id = self.intracellular_meta[r_idx].catalyst_protein_id.clone();
                self.collect_inhibitions(catalyst_id.as_deref(), grid);
                let flux = evaluate_rate_with_inhibition(
                    &self.intracellular_meta[r_idx],
                    &self.intracellular_concs,
                    grid,
                    cx,
                    cy,
                    false,
                    &empty_ext,
                    env_factor,
                    &self.inhib_scratch,
                );
                self.flux_scratch[r_idx] = flux;
                active_flux_l1 += flux.abs();
            }

            if !self.intracellular_meta.is_empty() {
                let scale = self
                    .intracellular_matrix
                    .step_concentrations(
                        &mut self.intracellular_concs,
                        &self.flux_scratch,
                        dt_s,
                        &mut self.rate_scratch,
                    )
                    .map_err(|err| CouplingError::Stoich(err.to_string()))?;
                reaction_step_scale = reaction_step_scale.min(scale);
            }

            for t_idx in 0..self.transporters.len() {
                let catalyst_id = self.transporters[t_idx].meta.catalyst_protein_id.clone();
                self.collect_inhibitions(catalyst_id.as_deref(), grid);
                let flux = evaluate_rate_with_inhibition(
                    &self.transporters[t_idx].meta,
                    &self.intracellular_concs,
                    grid,
                    cx,
                    cy,
                    true,
                    &self.ext_substances_by_transporter[t_idx],
                    env_factor,
                    &self.inhib_scratch,
                );
                if flux.abs() <= 1e-18 {
                    continue;
                }
                active_flux_l1 += flux.abs();

                let dn_unscaled = flux * v_int_total * dt_s;
                let mut scale = 1.0_f64;
                for &(s_idx, coeff) in &self.transporters[t_idx].ext_terms {
                    let delta_c_ext = coeff * dn_unscaled / v_ext_node;
                    if delta_c_ext < 0.0 {
                        let avail = grid.get(s_idx, cx, cy).ok_or_else(|| {
                            CouplingError::Diffusion(format!(
                                "node ({s_idx}, {cx}, {cy}) di luar batas grid"
                            ))
                        })?;
                        let cap = if avail <= 0.0 {
                            0.0
                        } else {
                            avail / (-delta_c_ext)
                        };
                        scale = scale.min(cap);
                    }
                }
                for &(s_idx, coeff) in &self.transporters[t_idx].int_terms {
                    let delta_c_int = coeff * dn_unscaled / v_int_total;
                    if delta_c_int < 0.0 {
                        let avail = self.intracellular_concs[s_idx];
                        let cap = if avail <= 0.0 {
                            0.0
                        } else {
                            avail / (-delta_c_int)
                        };
                        scale = scale.min(cap);
                    }
                }
                reaction_step_scale = reaction_step_scale.min(scale);

                if scale > 0.0 {
                    let dn_eff = dn_unscaled * scale;
                    for &(s_idx, coeff) in &self.transporters[t_idx].ext_terms {
                        let prev = grid.get(s_idx, cx, cy).ok_or_else(|| {
                            CouplingError::Diffusion(format!(
                                "node ({s_idx}, {cx}, {cy}) di luar batas grid"
                            ))
                        })?;
                        let next = (prev + coeff * dn_eff / v_ext_node).max(0.0);
                        grid.set(s_idx, cx, cy, next)
                            .map_err(|err| CouplingError::Diffusion(err.to_string()))?;
                    }
                    for &(s_idx, coeff) in &self.transporters[t_idx].int_terms {
                        let prev = self.intracellular_concs[s_idx];
                        self.intracellular_concs[s_idx] =
                            (prev + coeff * dn_eff / v_int_total).max(0.0);
                    }
                }
            }
        }

        // D. Pembaruan okupansi target, viabilitas orde-satu, dan osmosis dinamis
        let max_occupancy = self.refresh_occupancies(grid);
        let mut survival_prod = 1.0_f64;
        for (ix, &occ) in self.interactions.iter().zip(&self.last_occupancies) {
            if ix.mode.is_inhibitory() {
                survival_prod *= 1.0 - occ;
            }
        }
        let inhibition_load = (1.0 - survival_prod).clamp(0.0, 1.0);
        if self.config.viability_decay_rate_s_inv > 0.0 && dt_s > 0.0 {
            self.viability *=
                (-self.config.viability_decay_rate_s_inv * inhibition_load * dt_s).exp();
        }

        let (osmotic_dp_kpa, osmotic_status) = self.evaluate_osmosis(grid);
        Ok(CoupledStepReport {
            substeps,
            osmotic_dp_kpa,
            osmotic_status,
            viability: self.viability,
            active_flux_l1,
            max_occupancy,
            reaction_step_scale,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_config(is_cellular: bool) -> CoupledCellConfig {
        let vol = 1e-18;
        CoupledCellConfig {
            cell_x: 2,
            cell_y: 2,
            cell_count: 50.0,
            cell_volume_m3: vol,
            cell_surface_area_m2: sphere_surface_area_m2(vol),
            node_volume_m3: 1e-15,
            wall_class: WallClass::parse_str("peptidoglycan_thin"),
            wall_thickness_nm: 4.0,
            is_cellular,
            temperature_k: 310.15,
            ph: 7.0,
            opt_temp_k: Some(310.15),
            min_temp_k: Some(281.15),
            max_temp_k: Some(320.15),
            opt_ph: Some(7.0),
            base_internal_osm_mol_m3: 300.0,
            base_external_osm_mol_m3: 290.0,
            enable_reactions: true,
            fallback_vmax_mol_m3_s: 0.2,
            fallback_km_mol_m3: 1.0,
            viability_decay_rate_s_inv: 0.1,
        }
    }

    #[test]
    fn exact_membrane_exchange_conserves_moles_and_handles_stiff_rates() {
        let v_ext = 1e-15;
        let v_int = 5e-17;
        let m_before = v_ext * 10.0 + v_int * 0.0;

        let (e_zero, i_zero) = exact_membrane_exchange(10.0, 0.0, 0.0, v_ext, v_int, 1.0);
        assert_eq!((e_zero, i_zero), (10.0, 0.0));

        // Kasus sangat kaku (k_ex * dt >> 1) langsung menuju kesetimbangan tanpa overshoot.
        let (e_stiff, i_stiff) = exact_membrane_exchange(10.0, 0.0, 1e-8, v_ext, v_int, 10.0);
        let c_eq = m_before / (v_ext + v_int);
        assert!((e_stiff - c_eq).abs() < 1e-12);
        assert!((i_stiff - c_eq).abs() < 1e-12);
        let m_after = v_ext * e_stiff + v_int * i_stiff;
        assert!((m_after - m_before).abs() / m_before < 1e-14);
    }

    #[test]
    fn charged_vs_neutral_permeability_controls_intracellular_accumulation() {
        let mut grid = DiffusionGrid::new(5, 5, 10e-6, 10e-6, vec![5e-10, 5e-10]).unwrap();
        grid.set(0, 2, 2, 10.0).unwrap();
        grid.set(1, 2, 2, 10.0).unwrap();

        let subs = vec![
            CoupledSubstance {
                permeability_m_s: 1e-5,
                molar_mass_kg_mol: Some(0.18),
                osmotic_factor: 1.0,
            },
            CoupledSubstance {
                permeability_m_s: 1e-15,
                molar_mass_kg_mol: Some(0.18),
                osmotic_factor: 1.0,
            },
        ];
        let mut state = CoupledCellState::new(test_config(true), subs, &[], Vec::new()).unwrap();
        state.step(&mut grid, 0.2).unwrap();

        let c_ext_0 = grid.get(0, 2, 2).unwrap();
        assert!(state.intracellular_concs[0] > 0.5);
        assert!((state.intracellular_concs[0] - c_ext_0).abs() < 1e-2);
        assert!(state.intracellular_concs[1] < 1e-6);
    }

    #[test]
    fn thermal_ctmi_and_ph_bell_peak_at_optimum() {
        assert!(
            (thermal_activity_factor(310.15, Some(310.15), Some(281.15), Some(320.15)) - 1.0).abs()
                < 1e-12
        );
        assert_eq!(
            thermal_activity_factor(280.0, Some(310.15), Some(281.15), Some(320.15)),
            0.0
        );
        assert_eq!(
            thermal_activity_factor(321.0, Some(310.15), Some(281.15), Some(320.15)),
            0.0
        );
        assert!((ph_activity_factor_bell(7.0, Some(7.0)) - 1.0).abs() < 1e-12);
        assert!(ph_activity_factor_bell(5.0, Some(7.0)) < ph_activity_factor_bell(7.0, Some(7.0)));
    }

    #[test]
    fn coupled_step_runs_reactions_respects_inhibition_and_conserves_mass() {
        // 0=A (berdifusi + ditranspor), 1=B (produk enzim A->B), 2=Inhibitor
        let make_setup = |inh_conc: f64| {
            let mut grid =
                DiffusionGrid::new(5, 5, 10e-6, 10e-6, vec![5e-10, 5e-10, 5e-10]).unwrap();
            grid.set(0, 2, 2, 5.0).unwrap();
            grid.set(2, 2, 2, inh_conc).unwrap();

            let subs = vec![
                CoupledSubstance {
                    permeability_m_s: 0.0,
                    molar_mass_kg_mol: Some(0.10),
                    osmotic_factor: 1.0,
                },
                CoupledSubstance {
                    permeability_m_s: 0.0,
                    molar_mass_kg_mol: Some(0.10),
                    osmotic_factor: 1.0,
                },
                CoupledSubstance {
                    permeability_m_s: 0.0,
                    molar_mass_kg_mol: Some(0.20),
                    osmotic_factor: 1.0,
                },
            ];
            let rxns = vec![
                CoupledReactionSpec {
                    catalyst_protein_id: None,
                    is_reversible: true,
                    km_mol_m3: None,
                    kcat_s_inv: None,
                    participants: vec![
                        CoupledParticipant {
                            substance_idx: 0,
                            compartment_id: "extracellular".to_string(),
                            is_substrate: true,
                            stoich_coeff: 1.0,
                        },
                        CoupledParticipant {
                            substance_idx: 0,
                            compartment_id: "cytoplasm".to_string(),
                            is_substrate: false,
                            stoich_coeff: 1.0,
                        },
                    ],
                },
                CoupledReactionSpec {
                    catalyst_protein_id: Some("enz_a".to_string()),
                    is_reversible: false,
                    km_mol_m3: None,
                    kcat_s_inv: None,
                    participants: vec![
                        CoupledParticipant {
                            substance_idx: 0,
                            compartment_id: "cytoplasm".to_string(),
                            is_substrate: true,
                            stoich_coeff: 1.0,
                        },
                        CoupledParticipant {
                            substance_idx: 1,
                            compartment_id: "cytoplasm".to_string(),
                            is_substrate: false,
                            stoich_coeff: 1.0,
                        },
                    ],
                },
            ];
            let ixs = vec![CoupledInteractionSpec {
                actor_substance_idx: 2,
                target_protein_id: "enz_a".to_string(),
                target_compartment: TargetCompartment::Extracellular,
                mode: CoupledInhibitionMode::NonCompetitive,
                ki_or_kd_mol_m3: 0.01,
            }];

            let mut state = CoupledCellState::new(test_config(true), subs, &rxns, ixs).unwrap();
            state.intracellular_concs[0] = 2.0;
            (grid, state)
        };

        let (mut g_ctrl, mut s_ctrl) = make_setup(0.0);
        let m0 = s_ctrl.total_system_mass_kg(&g_ctrl);
        let r_ctrl = s_ctrl.step(&mut g_ctrl, 0.2).unwrap();
        let m1 = s_ctrl.total_system_mass_kg(&g_ctrl);

        let (mut g_inh, mut s_inh) = make_setup(1.0);
        let r_inh = s_inh.step(&mut g_inh, 0.2).unwrap();

        assert!((m1 - m0).abs() / m0 < 1e-13);
        assert!(s_ctrl.intracellular_concs[1] > s_inh.intracellular_concs[1]);
        assert!(r_inh.active_flux_l1 < r_ctrl.active_flux_l1);
        assert!(r_inh.viability < r_ctrl.viability);
        let c_inh_eff = g_inh.get(2, 2, 2).unwrap();
        let expected_occ = c_inh_eff / (c_inh_eff + 0.01);
        assert!((r_inh.max_occupancy - expected_occ).abs() < 1e-12);
        assert!(r_inh.max_occupancy > 0.8);
    }

    #[test]
    fn non_cellular_virus_skips_membrane_and_reactions() {
        let mut grid = DiffusionGrid::new(5, 5, 10e-6, 10e-6, vec![5e-10]).unwrap();
        grid.set(0, 2, 2, 10.0).unwrap();
        let subs = vec![CoupledSubstance {
            permeability_m_s: 1e-5,
            molar_mass_kg_mol: Some(0.18),
            osmotic_factor: 1.0,
        }];
        let mut state = CoupledCellState::new(test_config(false), subs, &[], Vec::new()).unwrap();
        let report = state.step(&mut grid, 0.2).unwrap();

        assert_eq!(state.intracellular_concs[0], 0.0);
        assert_eq!(report.active_flux_l1, 0.0);
        assert_eq!(report.osmotic_status, None);
    }
}
