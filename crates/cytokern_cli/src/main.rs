// SPDX-License-Identifier: Apache-2.0

//! Runner CLI headless Cytokern untuk Linux server, CI, dan Workbench.

use std::env;
use std::path::PathBuf;
use std::process::ExitCode;

use cytokern_core::{
    DEFAULT_MOLECULE_DENSITY_KG_M3, DiffusionGrid, WATER_VISCOSITY_37C_PA_S, compute_ph,
    estimate_diffusion_m2_s,
};

fn parse_db_path() -> PathBuf {
    let mut args = env::args().skip(1);
    while let Some(arg) = args.next() {
        if arg == "--db"
            && let Some(val) = args.next()
        {
            return PathBuf::from(val);
        }
    }
    PathBuf::from("data").join("cytokern.db")
}

fn main() -> ExitCode {
    let db_path = parse_db_path();
    if !db_path.exists() {
        eprintln!(
            "Database tidak ditemukan: {}\nJalankan `python etl/fetch_substances.py` terlebih dahulu.",
            db_path.display()
        );
        return ExitCode::FAILURE;
    }

    let summary = match cytokern_io::inspect_db(&db_path) {
        Ok(s) => s,
        Err(err) => {
            eprintln!("Gagal membaca database {}: {err}", db_path.display());
            return ExitCode::FAILURE;
        }
    };

    let substances = match cytokern_io::load_substances(&db_path, "id") {
        Ok(list) => list,
        Err(err) => {
            eprintln!("Gagal memuat senyawa dari {}: {err}", db_path.display());
            return ExitCode::FAILURE;
        }
    };

    let temp_k = 310.15;
    let d_coeffs: Vec<f64> = substances
        .iter()
        .map(|s| {
            s.molar_mass_kg_mol
                .and_then(|mw| {
                    estimate_diffusion_m2_s(
                        mw,
                        temp_k,
                        WATER_VISCOSITY_37C_PA_S,
                        DEFAULT_MOLECULE_DENSITY_KG_M3,
                    )
                })
                .unwrap_or(0.0)
        })
        .collect();

    let width = 32_usize;
    let height = 32_usize;
    let dx_m = 500e-6 / width as f64;
    let depth_m = 10e-6;
    let center = (width / 2, height / 2);

    let mut grid = match DiffusionGrid::new(width, height, dx_m, depth_m, d_coeffs.clone()) {
        Ok(g) => g,
        Err(err) => {
            eprintln!("Gagal menginisialisasi grid difusi: {err}");
            return ExitCode::FAILURE;
        }
    };

    let mut initial_moles = Vec::with_capacity(substances.len());
    for i in 0..substances.len() {
        let _ = grid.set(i, center.0, center.1, 10.0);
        initial_moles.push(grid.total_moles(i).unwrap_or(0.0));
    }

    let dt_s = 0.2;
    let steps = 50_usize;
    let mut max_substeps = 0_usize;
    for _ in 0..steps {
        match grid.step(dt_s) {
            Ok(sub) => max_substeps = max_substeps.max(sub),
            Err(err) => {
                eprintln!("Simulasi difusi gagal: {err}");
                return ExitCode::FAILURE;
            }
        }
    }

    let max_rel_err = substances
        .iter()
        .enumerate()
        .map(|(i, _)| {
            let before = initial_moles[i];
            if before == 0.0 {
                return 0.0;
            }
            let after = grid.total_moles(i).unwrap_or(0.0);
            (after - before).abs() / before
        })
        .fold(0.0_f64, f64::max);

    let ph_check = compute_ph(1e-4).unwrap_or(f64::NAN);
    println!("Cytokern CLI OK");
    println!("Database       : {}", db_path.display());
    println!("Schema version : {}", summary.schema_version);
    println!("Jumlah senyawa : {}", summary.substance_count);
    println!("Sanity pH      : {ph_check:.2}");
    println!(
        "Difusi 2D      : {width}x{height} sel, dx={:.2} um, t={:.1} s, max_substeps/tick={max_substeps}",
        dx_m * 1e6,
        dt_s * steps as f64
    );
    println!("Galat massa    : {max_rel_err:.3e} (batas kontrak < 1.000e-9)");

    if !substances.is_empty() {
        let mut by_mass: Vec<usize> = (0..substances.len()).collect();
        by_mass.sort_by(|&a, &b| {
            let ma = substances[a].molar_mass_kg_mol.unwrap_or(f64::INFINITY);
            let mb = substances[b].molar_mass_kg_mol.unwrap_or(f64::INFINITY);
            ma.total_cmp(&mb)
        });

        let sample_positions = [
            0,
            1,
            by_mass.len() / 2,
            by_mass.len() - 2,
            by_mass.len() - 1,
        ];
        let mut shown = Vec::new();
        println!("\nSampel difusi dinamis (diurutkan dari massa molar, tanpa hardcode spesies):");
        for pos in sample_positions {
            let idx = by_mass[pos];
            if shown.contains(&idx) {
                continue;
            }
            shown.push(idx);
            let s = &substances[idx];
            let mw = s.molar_mass_kg_mol.unwrap_or(0.0);
            let c_center = grid.get(idx, center.0, center.1).unwrap_or(0.0);
            let c_adj = grid.get(idx, center.0 + 1, center.1).unwrap_or(0.0);
            println!(
                "  {:<22} | M={mw:.5} kg/mol | D={:.3e} m^2/s | pusat={c_center:.4} mM | sebelahnya={c_adj:.4} mM",
                s.display_name, d_coeffs[idx]
            );
        }
    }

    ExitCode::SUCCESS
}
