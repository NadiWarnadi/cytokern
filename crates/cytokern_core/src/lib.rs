// SPDX-License-Identifier: Apache-2.0

//! Kernel fisika dan biokimia universal Cytokern (bebas I/O & lintas platform).

/// Konstanta gas ideal (J / (mol * K)).
pub const R_GAS_J_MOL_K: f64 = 8.314_462_618;
/// Konstanta Boltzmann (J / K).
pub const K_BOLTZMANN_J_K: f64 = 1.380_649e-23;
/// Bilangan Avogadro (1 / mol).
pub const N_AVOGADRO: f64 = 6.022_140_76e23;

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
}
