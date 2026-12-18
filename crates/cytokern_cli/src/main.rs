// SPDX-License-Identifier: Apache-2.0

//! Runner CLI headless Cytokern untuk Linux server, CI, dan Workbench.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::path::PathBuf;
use std::process::ExitCode;

use cytokern_core::{
    DEFAULT_MOLECULE_DENSITY_KG_M3, DiffusionGrid, MembraneContext, SubstanceProps,
    WATER_VISCOSITY_37C_PA_S, WallClass, compute_ph, estimate_diffusion_m2_s,
    estimate_membrane_permeability_m_s, evaluate_osmotic_status,
};
use cytokern_io::ReactionRecord;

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

fn is_transporter(rxn: &ReactionRecord) -> bool {
    let comps: BTreeSet<&str> = rxn
        .participants
        .iter()
        .map(|p| p.compartment_id.as_str())
        .collect();
    comps.len() > 1
}

fn format_equation(rxn: &ReactionRecord, names: &BTreeMap<&str, &str>) -> String {
    let mut lhs = Vec::new();
    let mut rhs = Vec::new();
    for p in &rxn.participants {
        let label = names
            .get(p.substance_id.as_str())
            .copied()
            .unwrap_or(p.substance_id.as_str());
        let term = if (p.stoich_coeff - 1.0).abs() < 1e-9 {
            format!("{label}[{}]", p.compartment_id)
        } else {
            format!("{} {label}[{}]", p.stoich_coeff, p.compartment_id)
        };
        if p.role == "substrate" {
            lhs.push(term);
        } else {
            rhs.push(term);
        }
    }
    let arrow = if rxn.is_reversible { "<=>" } else { "->" };
    format!("{} {arrow} {}", lhs.join(" + "), rhs.join(" + "))
}

fn main() -> ExitCode {
    let db_path = parse_db_path();
    if !db_path.exists() {
        eprintln!(
            "Database tidak ditemukan: {}\nJalankan skrip ETL terlebih dahulu.",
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
            eprintln!("Gagal memuat senyawa: {err}");
            return ExitCode::FAILURE;
        }
    };
    let organisms = match cytokern_io::load_organisms(&db_path, "id") {
        Ok(list) => list,
        Err(err) => {
            eprintln!("Gagal memuat organisme: {err}");
            return ExitCode::FAILURE;
        }
    };
    let reactions = match cytokern_io::load_reactions(&db_path, "id") {
        Ok(list) => list,
        Err(err) => {
            eprintln!("Gagal memuat reaksi: {err}");
            return ExitCode::FAILURE;
        }
    };

    let missing_mass = substances
        .iter()
        .filter(|s| s.molar_mass_kg_mol.is_none())
        .count();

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

    let transporter_count = reactions.iter().filter(|r| is_transporter(r)).count();
    let enzyme_count = reactions.len().saturating_sub(transporter_count);
    let kinetic_ready_count = reactions
        .iter()
        .filter(|r| r.km_mol_m3.is_some() && r.kcat_s_inv.is_some())
        .count();
    let fba_only_count = reactions.len().saturating_sub(kinetic_ready_count);

    let ph_check = compute_ph(1e-4).unwrap_or(f64::NAN);
    println!("Cytokern CLI OK");
    println!("Database       : {}", db_path.display());
    println!("Schema version : {}", summary.schema_version);
    println!(
        "Katalog        : {} organisme, {} senyawa ({missing_mass} tanpa massa molar), {} protein, {} gen",
        summary.organism_count, summary.substance_count, summary.protein_count, summary.gene_count
    );
    println!(
        "Reaksi         : {} total ({enzyme_count} enzim, {transporter_count} transporter; {kinetic_ready_count} kinetika lengkap, {fba_only_count} mode FBA/stoikiometri)",
        summary.reaction_count
    );
    println!("Sanity pH      : {ph_check:.2}");
    println!(
        "Difusi 2D      : {width}x{height} sel, dx={:.2} um, t={:.1} s, max_substeps/tick={max_substeps}",
        dx_m * 1e6,
        dt_s * steps as f64
    );
    println!("Galat massa    : {max_rel_err:.3e} (batas kontrak < 1.000e-9)");

    if let Some(org) = organisms.first() {
        let wall = WallClass::parse_str(&org.wall_class);
        let membrane = MembraneContext {
            has_outer_membrane: org.has_outer_membrane,
        };
        let osm_eval = evaluate_osmotic_status(
            org.opt_temp_k.unwrap_or(temp_k),
            300.0,
            290.0,
            wall,
            org.wall_thickness_nm,
        );

        println!(
            "\nUji membran & osmosis (dinamis dari data {}):",
            org.display_name
        );
        println!(
            "  Dinding: {} ({:.1} nm) | outer_membrane={} | burst≈{:.0} kPa",
            org.wall_class,
            org.wall_thickness_nm,
            org.has_outer_membrane,
            wall.burst_pressure_pa(org.wall_thickness_nm) / 1000.0
        );
        if let Some((dp, status)) = osm_eval {
            println!(
                "  Delta Pi (+10 mM di dalam) = {:.1} kPa -> {status:?}",
                dp / 1000.0
            );
        }

        let mut perms: Vec<(usize, f64)> = substances
            .iter()
            .enumerate()
            .filter_map(|(i, s)| {
                let mw = s.molar_mass_kg_mol?;
                let p = estimate_membrane_permeability_m_s(
                    &SubstanceProps {
                        molar_mass_kg_mol: mw,
                        xlogp: s.xlogp,
                        net_charge_ph7: s.net_charge_ph7,
                        osmotic_factor: s.osmotic_factor,
                    },
                    membrane,
                );
                Some((i, p))
            })
            .collect();
        perms.sort_by(|a, b| b.1.total_cmp(&a.1));

        println!("  Tercepat menembus membran pasif (3 teratas):");
        for &(idx, p) in perms.iter().take(3) {
            let s = &substances[idx];
            println!(
                "    {:<22} | q={:+} | P={p:.3e} m/s",
                s.display_name, s.net_charge_ph7
            );
        }
        println!("  Paling tertahan membran pasif (3 terbawah):");
        for &(idx, p) in perms.iter().rev().take(3) {
            let s = &substances[idx];
            println!(
                "    {:<22} | q={:+} | P={p:.3e} m/s",
                s.display_name, s.net_charge_ph7
            );
        }
    }

    let name_map: BTreeMap<&str, &str> = substances
        .iter()
        .map(|s| (s.substance_id.as_str(), s.display_name.as_str()))
        .collect();
    println!("\nSampel reaksi nyata dari SQLite:");
    if let Some(rxn) = reactions.iter().find(|r| !is_transporter(r)) {
        println!(
            "  [Enzim]       {} -> {}",
            rxn.reaction_id,
            format_equation(rxn, &name_map)
        );
    }
    if let Some(rxn) = reactions.iter().find(|r| is_transporter(r)) {
        println!(
            "  [Transporter] {} -> {}",
            rxn.reaction_id,
            format_equation(rxn, &name_map)
        );
    }

    ExitCode::SUCCESS
}
