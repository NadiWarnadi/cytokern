// SPDX-License-Identifier: Apache-2.0

//! Parser dan validator file skenario simulasi `.toml`.

use std::fs;
use std::path::Path;

use serde::Deserialize;

fn default_lang() -> String {
    "id".to_string()
}

fn default_true() -> bool {
    true
}

fn default_temp_k() -> f64 {
    310.15
}

fn default_ph() -> f64 {
    7.0
}

fn default_internal_conc() -> f64 {
    300.0
}

fn default_external_conc() -> f64 {
    290.0
}

fn default_sample_every() -> usize {
    1
}

fn default_grid_dim() -> usize {
    32
}

fn default_domain_width_m() -> f64 {
    500e-6
}

fn default_depth_m() -> f64 {
    10e-6
}

fn default_cell_count() -> f64 {
    10.0
}

fn default_fallback_vmax() -> f64 {
    0.05
}

fn default_fallback_km() -> f64 {
    1.0
}

fn default_viability_decay() -> f64 {
    0.05
}

/// Kompartemen awal penempatan zat dalam skenario.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InitialCompartment {
    #[default]
    Extracellular,
    Intracellular,
}

/// Konfigurasi kopel operator-splitting antara difusi, membran, reaksi, dan osmosis.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CouplingSection {
    #[serde(default)]
    pub enabled: bool,
    #[serde(default = "default_cell_count")]
    pub cell_count: f64,
    #[serde(default = "default_true")]
    pub enable_reactions: bool,
    #[serde(default)]
    pub baseline_metabolite_conc_mol_m3: f64,
    #[serde(default = "default_fallback_vmax")]
    pub fallback_vmax_mol_m3_s: f64,
    #[serde(default = "default_fallback_km")]
    pub fallback_km_mol_m3: f64,
    #[serde(default = "default_viability_decay")]
    pub viability_decay_rate_s_inv: f64,
}

impl Default for CouplingSection {
    fn default() -> Self {
        Self {
            enabled: false,
            cell_count: default_cell_count(),
            enable_reactions: true,
            baseline_metabolite_conc_mol_m3: 0.0,
            fallback_vmax_mol_m3_s: default_fallback_vmax(),
            fallback_km_mol_m3: default_fallback_km(),
            viability_decay_rate_s_inv: default_viability_decay(),
        }
    }
}

/// Lokasi awal pemberian zat pada grid 2D.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Placement {
    #[default]
    Center,
    Border,
    Uniform,
    RandomSpot,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SimulationSection {
    pub name: String,
    pub organism_id: String,
    pub db_path: Option<String>,
    pub output_csv: Option<String>,
    #[serde(default = "default_lang")]
    pub lang: String,
    #[serde(default)]
    pub seed: u64,
    pub total_time_s: f64,
    pub dt_s: f64,
    #[serde(default = "default_true")]
    pub include_reactions: bool,
    #[serde(default = "default_temp_k")]
    pub temperature_k: f64,
    #[serde(default = "default_ph")]
    pub ph: f64,
    #[serde(default = "default_internal_conc")]
    pub internal_conc_mol_m3: f64,
    #[serde(default = "default_external_conc")]
    pub external_conc_mol_m3: f64,
    #[serde(default)]
    pub noise_rel_amplitude: f64,
    #[serde(default = "default_sample_every")]
    pub sample_every_ticks: usize,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GridSection {
    #[serde(default = "default_grid_dim")]
    pub width: usize,
    #[serde(default = "default_grid_dim")]
    pub height: usize,
    #[serde(default = "default_domain_width_m")]
    pub domain_width_m: f64,
    #[serde(default = "default_depth_m")]
    pub depth_m: f64,
}

impl Default for GridSection {
    fn default() -> Self {
        Self {
            width: default_grid_dim(),
            height: default_grid_dim(),
            domain_width_m: default_domain_width_m(),
            depth_m: default_depth_m(),
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SubstanceSpec {
    pub query: String,
    pub initial_conc_mol_m3: f64,
    #[serde(default)]
    pub placement: Placement,
    #[serde(default)]
    pub initial_compartment: InitialCompartment,
}

/// Konfigurasi lengkap satu eksperimen headless.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScenarioConfig {
    pub simulation: SimulationSection,
    #[serde(default)]
    pub grid: GridSection,
    #[serde(default)]
    pub coupling: CouplingSection,
    #[serde(default)]
    pub substances: Vec<SubstanceSpec>,
}

impl ScenarioConfig {
    /// Memvalidasi parameter skenario sebelum alokasi grid atau pembacaan berat.
    pub fn validate(&self) -> Result<(), String> {
        let sim = &self.simulation;
        if sim.name.trim().is_empty() {
            return Err("simulation.name tidak boleh kosong".to_string());
        }
        if sim.organism_id.trim().is_empty() {
            return Err("simulation.organism_id tidak boleh kosong".to_string());
        }
        if !sim.total_time_s.is_finite() || sim.total_time_s <= 0.0 {
            return Err("simulation.total_time_s harus berhingga dan > 0".to_string());
        }
        if !sim.dt_s.is_finite() || sim.dt_s <= 0.0 {
            return Err("simulation.dt_s harus berhingga dan > 0".to_string());
        }
        if sim.dt_s > sim.total_time_s {
            return Err("simulation.dt_s tidak boleh melebihi total_time_s".to_string());
        }
        let ticks = (sim.total_time_s / sim.dt_s).round() as usize;
        if ticks == 0 {
            return Err("jumlah tick hasil pembagian total_time_s / dt_s bernilai 0".to_string());
        }
        if !sim.temperature_k.is_finite() || sim.temperature_k <= 0.0 {
            return Err("simulation.temperature_k harus berhingga dan > 0 K".to_string());
        }
        if !sim.ph.is_finite() || !(0.0..=14.0).contains(&sim.ph) {
            return Err("simulation.ph harus berada di rentang [0, 14]".to_string());
        }
        if !sim.internal_conc_mol_m3.is_finite() || sim.internal_conc_mol_m3 < 0.0 {
            return Err("simulation.internal_conc_mol_m3 harus >= 0".to_string());
        }
        if !sim.external_conc_mol_m3.is_finite() || sim.external_conc_mol_m3 < 0.0 {
            return Err("simulation.external_conc_mol_m3 harus >= 0".to_string());
        }
        if !sim.noise_rel_amplitude.is_finite() || !(0.0..=0.5).contains(&sim.noise_rel_amplitude) {
            return Err("simulation.noise_rel_amplitude harus di rentang [0.0, 0.5]".to_string());
        }
        if sim.sample_every_ticks == 0 {
            return Err("simulation.sample_every_ticks harus >= 1".to_string());
        }

        if self.grid.width < 3 || self.grid.height < 3 {
            return Err("grid.width dan grid.height minimal 3".to_string());
        }
        if !self.grid.domain_width_m.is_finite() || self.grid.domain_width_m <= 0.0 {
            return Err("grid.domain_width_m harus berhingga dan > 0".to_string());
        }
        if !self.grid.depth_m.is_finite() || self.grid.depth_m <= 0.0 {
            return Err("grid.depth_m harus berhingga dan > 0".to_string());
        }

        for (i, sub) in self.substances.iter().enumerate() {
            if sub.query.trim().is_empty() {
                return Err(format!("substances[{i}].query tidak boleh kosong"));
            }
            if !sub.initial_conc_mol_m3.is_finite() || sub.initial_conc_mol_m3 < 0.0 {
                return Err(format!(
                    "substances[{i}].initial_conc_mol_m3 harus berhingga dan >= 0"
                ));
            }
        }
        let cpl = &self.coupling;
        if !cpl.cell_count.is_finite() || cpl.cell_count <= 0.0 {
            return Err("coupling.cell_count harus berhingga dan > 0".to_string());
        }
        if !cpl.baseline_metabolite_conc_mol_m3.is_finite()
            || cpl.baseline_metabolite_conc_mol_m3 < 0.0
        {
            return Err("coupling.baseline_metabolite_conc_mol_m3 harus >= 0".to_string());
        }
        if !cpl.fallback_vmax_mol_m3_s.is_finite() || cpl.fallback_vmax_mol_m3_s < 0.0 {
            return Err("coupling.fallback_vmax_mol_m3_s harus >= 0".to_string());
        }
        if !cpl.fallback_km_mol_m3.is_finite() || cpl.fallback_km_mol_m3 <= 0.0 {
            return Err("coupling.fallback_km_mol_m3 harus > 0".to_string());
        }
        if !cpl.viability_decay_rate_s_inv.is_finite() || cpl.viability_decay_rate_s_inv < 0.0 {
            return Err("coupling.viability_decay_rate_s_inv harus >= 0".to_string());
        }

        Ok(())
    }
}

/// Mem-parse dan memvalidasi teks TOML menjadi `ScenarioConfig`.
pub fn parse_scenario_str(text: &str) -> Result<ScenarioConfig, String> {
    let config: ScenarioConfig =
        toml::from_str(text).map_err(|err| format!("gagal mem-parse skenario TOML: {err}"))?;
    config.validate()?;
    Ok(config)
}

/// Membaca file `.toml` dari disk, mem-parse, lalu memvalidasi isinya.
pub fn load_scenario(path: &Path) -> Result<ScenarioConfig, String> {
    let raw = fs::read_to_string(path)
        .map_err(|err| format!("gagal membaca file skenario {}: {err}", path.display()))?;
    parse_scenario_str(&raw).map_err(|err| format!("{}: {err}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_valid_scenario_with_defaults() {
        let toml_text = r#"
[simulation]
name = "smoke"
organism_id = "tax:511145"
total_time_s = 2.0
dt_s = 0.5

[[substances]]
query = "ampisilin"
initial_conc_mol_m3 = 0.05
placement = "border"
"#;
        let cfg = parse_scenario_str(toml_text).unwrap();
        assert_eq!(cfg.simulation.seed, 0);
        assert_eq!(cfg.simulation.lang, "id");
        assert_eq!(cfg.grid.width, 32);
        assert_eq!(cfg.substances[0].placement, Placement::Border);
    }

    #[test]
    fn rejects_unknown_fields() {
        let bad = r#"
[simulation]
name = "bad"
organism_id = "tax:511145"
total_time_s = 1.0
dt_s = 0.5
typo_key = 123
"#;
        assert!(parse_scenario_str(bad).is_err());
    }

    #[test]
    fn rejects_invalid_physics_bounds() {
        let bad_dt = r#"
[simulation]
name = "bad_dt"
organism_id = "tax:511145"
total_time_s = 1.0
dt_s = 2.0
"#;
        assert!(parse_scenario_str(bad_dt).is_err());

        let bad_ph = r#"
[simulation]
name = "bad_ph"
organism_id = "tax:511145"
total_time_s = 1.0
dt_s = 0.5
ph = 15.0
"#;
        assert!(parse_scenario_str(bad_ph).is_err());
    }
}

#[test]
fn parses_coupling_section_and_rejects_invalid_values() {
    let ok_toml = r#"
[simulation]
name = "coupled_ok"
organism_id = "tax:511145"
total_time_s = 5.0
dt_s = 0.2

[coupling]
enabled = true
cell_count = 50.0
baseline_metabolite_conc_mol_m3 = 1.0

[[substances]]
query = "ampisilin"
initial_conc_mol_m3 = 0.05
placement = "border"
initial_compartment = "extracellular"
"#;
    let cfg = parse_scenario_str(ok_toml).unwrap();
    assert!(cfg.coupling.enabled);
    assert_eq!(cfg.coupling.cell_count, 50.0);
    assert_eq!(
        cfg.substances[0].initial_compartment,
        InitialCompartment::Extracellular
    );

    let bad_toml = r#"
[simulation]
name = "coupled_bad"
organism_id = "tax:511145"
total_time_s = 5.0
dt_s = 0.2

[coupling]
enabled = true
cell_count = 0.0
"#;
    assert!(parse_scenario_str(bad_toml).is_err());
}
