// SPDX-License-Identifier: Apache-2.0

//! Kernel fisika dan biokimia universal Cytokern (bebas I/O & lintas platform).

use std::f64::consts::PI;

pub mod diffusion;
pub use diffusion::{DiffusionError, DiffusionGrid};
pub mod biology;
pub mod rng;
pub mod stoichiometry;
pub use biology::{
    InteractionKind, MembraneContext, ModifierEffect, OsmoticStatus, ReactionKinetics,
    SubstanceProps, WallClass, compute_gibbs_delta_g, estimate_membrane_permeability_m_s,
    evaluate_osmotic_status, passive_membrane_flux_mol_s, ph_activity_factor, temp_activity_factor,
};
pub use rng::SeededRng;
pub mod coupling;
pub use coupling::{
    CoupledCellConfig, CoupledCellState, CoupledInhibitionMode, CoupledInteractionSpec,
    CoupledParticipant, CoupledReactionSpec, CoupledStepReport, CoupledSubstance, CouplingError,
    TargetCompartment, exact_membrane_exchange, ph_activity_factor_bell, sphere_surface_area_m2,
    thermal_activity_factor,
};

pub use stoichiometry::{StoichError, StoichReaction, StoichTerm, StoichiometryMatrix};

/// Konstanta gas ideal (J / (mol * K)).
pub const R_GAS_J_MOL_K: f64 = 8.314_462_618;
/// Konstanta Boltzmann (J / K).
pub const K_BOLTZMANN_J_K: f64 = 1.380_649e-23;
/// Bilangan Avogadro (1 / mol).
pub const N_AVOGADRO: f64 = 6.022_140_76e23;
/// Viskositas dinamis air pada 37 °C / 310.15 K (Pa * s).
pub const WATER_VISCOSITY_37C_PA_S: f64 = 6.915e-4;
/// Massa jenis efektif molekul organik kecil untuk estimasi radius hidrodinamik (kg / m^3).
pub const DEFAULT_MOLECULE_DENSITY_KG_M3: f64 = 1500.0;

/// Menghitung pH dari konsentrasi ion H+ dalam mol/m^3 (setara mM).
pub fn compute_ph(h_conc_mol_m3: f64) -> Option<f64> {
    if !h_conc_mol_m3.is_finite() || h_conc_mol_m3 <= 0.0 {
        return None;
    }
    // Konversi mol/m^3 (mM) -> mol/L (M) dengan pembagian 1000.
    Some(-(h_conc_mol_m3 / 1000.0).log10())
}

/// Menghitung tekanan osmotik van 't Hoff (Pa) dari total osmolaritas (mol/m^3).
pub fn van_t_hoff_pressure_pa(temp_k: f64, osmotic_sum_mol_m3: f64) -> Option<f64> {
    if !temp_k.is_finite()
        || !osmotic_sum_mol_m3.is_finite()
        || temp_k < 0.0
        || osmotic_sum_mol_m3 < 0.0
    {
        return None;
    }
    Some(R_GAS_J_MOL_K * temp_k * osmotic_sum_mol_m3)
}

/// Estimasi koefisien difusi Stokes–Einstein (m^2/s) dari massa molar (kg/mol).
///
/// Catatan: untuk molekul gas sangat kecil (seperti O2), model kontinum ini cenderung
/// sedikit di bawah nilai eksperimental dan dapat diganti data `empirical` di tahap kurasi.
pub fn estimate_diffusion_m2_s(
    molar_mass_kg_mol: f64,
    temp_k: f64,
    viscosity_pa_s: f64,
    density_kg_m3: f64,
) -> Option<f64> {
    if !molar_mass_kg_mol.is_finite()
        || !temp_k.is_finite()
        || !viscosity_pa_s.is_finite()
        || !density_kg_m3.is_finite()
        || molar_mass_kg_mol <= 0.0
        || temp_k < 0.0
        || viscosity_pa_s <= 0.0
        || density_kg_m3 <= 0.0
    {
        return None;
    }
    let radius_m = (3.0 * molar_mass_kg_mol / (4.0 * PI * density_kg_m3 * N_AVOGADRO)).cbrt();
    Some(K_BOLTZMANN_J_K * temp_k / (6.0 * PI * viscosity_pa_s * radius_m))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ph_matches_neutral_water() {
        // 1e-7 M = 1e-4 mol/m^3 -> pH 7.0
        let ph = compute_ph(1e-4).expect("pH harus valid");
        assert!((ph - 7.0).abs() < 1e-12);
        assert!(compute_ph(0.0).is_none());
        assert!(compute_ph(-1.0).is_none());
    }

    #[test]
    fn osmotic_pressure_returns_pascal() {
        // 10 mM (10 mol/m^3) pada 37 C (310.15 K)
        let pressure = van_t_hoff_pressure_pa(310.15, 10.0).expect("tekanan harus valid");
        assert!((pressure - 25_787.305_809_727).abs() < 1e-6);
        assert!(van_t_hoff_pressure_pa(-5.0, 10.0).is_none());
    }

    #[test]
    fn stokes_einstein_glucose_order_of_magnitude() {
        // D-glukosa (0.18016 kg/mol) di air 37 C ≈ 9.0e-10 m^2/s
        let d = estimate_diffusion_m2_s(
            0.18016,
            310.15,
            WATER_VISCOSITY_37C_PA_S,
            DEFAULT_MOLECULE_DENSITY_KG_M3,
        )
        .expect("koefisien difusi harus valid");
        assert!(
            (5e-10..1.5e-9).contains(&d),
            "nilai D glukosa tidak wajar: {d}"
        );
        assert!(estimate_diffusion_m2_s(0.0, 310.15, WATER_VISCOSITY_37C_PA_S, 1500.0).is_none());
    }
}
