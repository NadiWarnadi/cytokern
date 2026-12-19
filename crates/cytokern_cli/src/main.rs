// SPDX-License-Identifier: Apache-2.0

//! Runner CLI headless Cytokern untuk Linux server, CI, dan Workbench.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::mem::size_of;
use std::path::PathBuf;
use std::process::ExitCode;

use cytokern_core::{
    DEFAULT_MOLECULE_DENSITY_KG_M3, DiffusionGrid, MembraneContext, StoichReaction, StoichTerm,
    StoichiometryMatrix, SubstanceProps, WATER_VISCOSITY_37C_PA_S, WallClass, compute_ph,
    estimate_diffusion_m2_s, estimate_membrane_permeability_m_s, evaluate_osmotic_status,
};
use cytokern_io::{ReactionRecord, SubstanceRecord};

struct CliArgs {
    db_path: PathBuf,
    organism_id: Option<String>,
    includes: Vec<String>,
    include_reactions: bool,
    all_substances: bool,
}

fn parse_args() -> Result<CliArgs, String> {
    let mut db_path = PathBuf::from("data").join("cytokern.db");
    let mut organism_id = None;
    let mut includes = Vec::new();
    let mut include_reactions = true;
    let mut all_substances = false;

    let mut args = env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--db" => {
                let Some(val) = args.next() else {
                    return Err("argumen --db memerlukan path file".to_string());
                };
                db_path = PathBuf::from(val);
            }
            "--organism" => {
                let Some(val) = args.next() else {
                    return Err("argumen --organism memerlukan organism_id".to_string());
                };
                organism_id = Some(val);
            }
            "--include" => {
                let Some(val) = args.next() else {
                    return Err(
                        "argumen --include memerlukan nama, rumus, atau substance_id".to_string(),
                    );
                };
                includes.push(val);
            }
            "--no-reactions" => include_reactions = false,
            "--all-substances" => all_substances = true,
            other => {
                return Err(format!(
                    "argumen tidak dikenal: {other}\nOpsi: --db <path> [--organism <id>] [--include <zat>]... [--no-reactions] [--all-substances]"
                ));
            }
        }
    }

    Ok(CliArgs {
        db_path,
        organism_id,
        includes,
        include_reactions,
        all_substances,
    })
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

fn report_stoichiometry_network(
    reactions: &[ReactionRecord],
    substances: &[SubstanceRecord],
    id_to_index: &BTreeMap<String, usize>,
    name_map: &BTreeMap<&str, &str>,
) {
    let mut species_map: BTreeMap<(String, String), usize> = BTreeMap::new();
    let mut species_labels: Vec<String> = Vec::new();
    let mut species_masses: Vec<Option<f64>> = Vec::new();
    let mut active_rxns: Vec<&ReactionRecord> = Vec::new();
    let mut stoich_rxns: Vec<StoichReaction> = Vec::new();
    let mut skipped_rxns = 0_usize;

    for rxn in reactions {
        if rxn
            .participants
            .iter()
            .any(|p| !id_to_index.contains_key(&p.substance_id))
        {
            skipped_rxns += 1;
            continue;
        }

        let mut terms = Vec::with_capacity(rxn.participants.len());
        for p in &rxn.participants {
            let key = (p.substance_id.clone(), p.compartment_id.clone());
            let species_idx = if let Some(&idx) = species_map.get(&key) {
                idx
            } else {
                let idx = species_labels.len();
                let label = name_map
                    .get(p.substance_id.as_str())
                    .copied()
                    .unwrap_or(p.substance_id.as_str());
                species_labels.push(format!("{label}[{}]", p.compartment_id));
                let mw = id_to_index
                    .get(&p.substance_id)
                    .and_then(|&s_idx| substances[s_idx].molar_mass_kg_mol);
                species_masses.push(mw);
                species_map.insert(key, idx);
                idx
            };

            let coeff = if p.role == "substrate" {
                -p.stoich_coeff
            } else {
                p.stoich_coeff
            };
            terms.push(StoichTerm { species_idx, coeff });
        }

        stoich_rxns.push(StoichReaction {
            is_reversible: rxn.is_reversible,
            terms,
        });
        active_rxns.push(rxn);
    }

    let matrix = match StoichiometryMatrix::from_reactions(species_labels.len(), &stoich_rxns) {
        Ok(m) => m,
        Err(err) => {
            eprintln!("  [ERR] Gagal membangun matriks stoikiometri: {err}");
            return;
        }
    };

    println!("\nMatriks stoikiometri & neraca jaringan:");
    println!(
        "  Dimensi S      : {} spesies (zat x kompartemen) x {} reaksi, nnz={} (sparsity {:.1}%)",
        matrix.species_count(),
        matrix.reaction_count(),
        matrix.nnz(),
        matrix.sparsity() * 100.0
    );
    if skipped_rxns > 0 {
        println!("  Reaksi dilewati: {skipped_rxns} (partisipan di luar active set)");
    }

    let mut checked = 0_usize;
    let mut missing_mw = 0_usize;
    let mut exact_balanced = 0_usize;
    let mut minor_gap = 0_usize;
    let mut large_gap = 0_usize;
    let mut imbalances: Vec<(usize, f64)> = Vec::new();

    for r_idx in 0..matrix.reaction_count() {
        match matrix.reaction_mass_delta(&species_masses, r_idx) {
            Ok(Some(dm)) => {
                checked += 1;
                let abs_g = dm.abs() * 1000.0;
                if abs_g < 0.5 {
                    exact_balanced += 1;
                } else if abs_g <= 2.5 {
                    minor_gap += 1;
                    imbalances.push((r_idx, dm));
                } else {
                    large_gap += 1;
                    imbalances.push((r_idx, dm));
                }
            }
            Ok(None) => missing_mw += 1,
            Err(err) => eprintln!("  [WARN] Audit massa gagal pada reaksi #{r_idx}: {err}"),
        }
    }

    println!(
        "  Neraca massa   : {exact_balanced}/{checked} seimbang (<0.5 g/mol), {minor_gap} selisih proton/kecil (0.5-2.5 g/mol), {large_gap} selisih >2.5 g/mol, {missing_mw} tanpa massa molar"
    );
    if !imbalances.is_empty() {
        imbalances.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
        println!(
            "  Selisih massa terbesar (top 5, biasanya beda bentuk protonasi PubChem vs BiGG):"
        );
        for &(r_idx, dm) in imbalances.iter().take(5) {
            let rxn = active_rxns[r_idx];
            println!(
                "    {:<18} | dM={:+.4} g/mol ({})",
                rxn.reaction_id,
                dm * 1000.0,
                rxn.display_name
            );
        }
    }

    if let Some(enz_idx) = active_rxns.iter().position(|r| !is_transporter(r)) {
        let mut fluxes = vec![0.0; matrix.reaction_count()];
        let mut rates = vec![0.0; matrix.species_count()];
        fluxes[enz_idx] = 1.0;
        if matrix.apply_fluxes(&fluxes, &mut rates).is_ok() {
            println!(
                "  Uji fluks enzim ({}, v=1.0 mM/s):",
                active_rxns[enz_idx].reaction_id
            );
            for (row, &rate) in rates.iter().enumerate() {
                if rate.abs() > 1e-12 {
                    println!("    {:<28} | dC/dt={:+.2} mM/s", species_labels[row], rate);
                }
            }
        }
    }

    if let Some(tr_idx) = active_rxns.iter().position(|r| is_transporter(r)) {
        let mut concs = vec![0.0; matrix.species_count()];
        let mut fluxes = vec![0.0; matrix.reaction_count()];
        let mut scratch = vec![0.0; matrix.species_count()];
        let mut tr_rows = Vec::new();
        if let Some(col) = matrix.column(tr_idx) {
            for (row, coeff) in col {
                if coeff < 0.0 {
                    concs[row] = 10.0;
                }
                tr_rows.push(row);
            }
        }
        fluxes[tr_idx] = 4.0;
        if let Ok(scale) = matrix.step_concentrations(&mut concs, &fluxes, 3.0, &mut scratch) {
            println!(
                "  Uji clamping transporter ({}, v=4.0 mM/s, dt=3.0 s -> scale={scale:.4}):",
                active_rxns[tr_idx].reaction_id
            );
            for row in tr_rows {
                println!("    {:<28} = {:.4} mM", species_labels[row], concs[row]);
            }
        }
    }
}

fn main() -> ExitCode {
    let args = match parse_args() {
        Ok(a) => a,
        Err(msg) => {
            eprintln!("{msg}");
            return ExitCode::FAILURE;
        }
    };

    if !args.db_path.exists() {
        eprintln!(
            "Database tidak ditemukan: {}\nJalankan skrip ETL terlebih dahulu.",
            args.db_path.display()
        );
        return ExitCode::FAILURE;
    }

    let summary = match cytokern_io::inspect_db(&args.db_path) {
        Ok(s) => s,
        Err(err) => {
            eprintln!("Gagal membaca database {}: {err}", args.db_path.display());
            return ExitCode::FAILURE;
        }
    };
    let organisms = match cytokern_io::load_organisms(&args.db_path, "id") {
        Ok(list) => list,
        Err(err) => {
            eprintln!("Gagal memuat organisme: {err}");
            return ExitCode::FAILURE;
        }
    };
    let reactions = match cytokern_io::load_reactions(&args.db_path, "id") {
        Ok(list) => list,
        Err(err) => {
            eprintln!("Gagal memuat reaksi: {err}");
            return ExitCode::FAILURE;
        }
    };

    let selected_org = match args.organism_id.as_deref() {
        Some(req_id) => match organisms.iter().find(|o| o.organism_id == req_id) {
            Some(org) => Some(org),
            None => {
                eprintln!("Organisme tidak ditemukan di katalog: {req_id}");
                return ExitCode::FAILURE;
            }
        },
        None => organisms.first(),
    };

    let (resolved_include_ids, missing_includes) = if args.includes.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        match cytokern_io::resolve_substance_ids(&args.db_path, &args.includes) {
            Ok(pair) => pair,
            Err(err) => {
                eprintln!("Gagal meresolusi --include: {err}");
                return ExitCode::FAILURE;
            }
        }
    };
    for missing in &missing_includes {
        eprintln!("[WARN] Zat tidak ditemukan di katalog: {missing}");
    }

    let (substances, id_to_index, active_mode) = if args.all_substances {
        let all = match cytokern_io::load_substances(&args.db_path, "id") {
            Ok(list) => list,
            Err(err) => {
                eprintln!("Gagal memuat katalog senyawa: {err}");
                return ExitCode::FAILURE;
            }
        };
        let index_map: BTreeMap<String, usize> = all
            .iter()
            .enumerate()
            .map(|(i, s)| (s.substance_id.clone(), i))
            .collect();
        (all, index_map, "semua katalog (--all-substances)")
    } else {
        let mut active_ids = BTreeSet::new();
        if args.include_reactions {
            let org_filter = selected_org.map(|o| o.organism_id.as_str());
            match cytokern_io::load_reaction_participant_ids(&args.db_path, org_filter) {
                Ok(ids) => active_ids.extend(ids),
                Err(err) => {
                    eprintln!("Gagal mengambil partisipan reaksi: {err}");
                    return ExitCode::FAILURE;
                }
            }
        }
        active_ids.extend(resolved_include_ids.iter().cloned());

        if active_ids.is_empty() {
            eprintln!(
                "Tidak ada zat aktif yang dipilih; hapus --no-reactions atau tambahkan --include <zat>."
            );
            return ExitCode::FAILURE;
        }

        let active_set =
            match cytokern_io::load_active_substances_by_ids(&args.db_path, "id", &active_ids) {
                Ok(set) => set,
                Err(err) => {
                    eprintln!("Gagal memuat active substance set: {err}");
                    return ExitCode::FAILURE;
                }
            };
        let mode = if args.include_reactions {
            "partisipan reaksi + --include"
        } else {
            "hanya --include (--no-reactions)"
        };
        (active_set.substances, active_set.id_to_index, mode)
    };

    let skipped_catalog = summary.substance_count.saturating_sub(substances.len());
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

    let grid_bytes = (substances.len() * width * height + width * height) * size_of::<f64>();
    let grid_kb = grid_bytes as f64 / 1024.0;

    let transporter_count = reactions.iter().filter(|r| is_transporter(r)).count();
    let enzyme_count = reactions.len().saturating_sub(transporter_count);
    let kinetic_ready_count = reactions
        .iter()
        .filter(|r| r.km_mol_m3.is_some() && r.kcat_s_inv.is_some())
        .count();
    let fba_only_count = reactions.len().saturating_sub(kinetic_ready_count);

    let ph_check = compute_ph(1e-4).unwrap_or(f64::NAN);
    println!("Cytokern CLI OK");
    println!("Database       : {}", args.db_path.display());
    println!("Schema version : {}", summary.schema_version);
    println!(
        "Katalog        : {} organisme, {} senyawa, {} protein, {} gen",
        summary.organism_count, summary.substance_count, summary.protein_count, summary.gene_count
    );
    println!(
        "Active set     : {} zat dimuat ({skipped_catalog} zat katalog tidak dialokasikan; {missing_mass} tanpa massa molar) [{active_mode}]",
        substances.len()
    );
    println!(
        "Reaksi         : {} total ({enzyme_count} enzim, {transporter_count} transporter; {kinetic_ready_count} kinetika lengkap, {fba_only_count} mode FBA/stoikiometri)",
        summary.reaction_count
    );
    println!("Sanity pH      : {ph_check:.2}");
    println!(
        "Difusi 2D      : {width}x{height} sel, dx={:.2} um, t={:.1} s, max_substeps/tick={max_substeps}, buffer={grid_kb:.1} KiB",
        dx_m * 1e6,
        dt_s * steps as f64
    );
    println!("Galat massa    : {max_rel_err:.3e} (batas kontrak < 1.000e-9)");

    if let Some(org) = selected_org {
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

        if !resolved_include_ids.is_empty() {
            let mut printed = BTreeSet::new();
            println!("  Zat tambahan (--include):");
            for sid in &resolved_include_ids {
                if !printed.insert(sid.as_str()) {
                    continue;
                }
                let Some(&idx) = id_to_index.get(sid) else {
                    continue;
                };
                let s = &substances[idx];
                let mw = s.molar_mass_kg_mol.unwrap_or(0.0);
                let p = s
                    .molar_mass_kg_mol
                    .map(|m| {
                        estimate_membrane_permeability_m_s(
                            &SubstanceProps {
                                molar_mass_kg_mol: m,
                                xlogp: s.xlogp,
                                net_charge_ph7: s.net_charge_ph7,
                                osmotic_factor: s.osmotic_factor,
                            },
                            membrane,
                        )
                    })
                    .unwrap_or(0.0);
                let c_center = grid.get(idx, center.0, center.1).unwrap_or(0.0);
                println!(
                    "    {:<24} | M={mw:.5} kg/mol | D={:.3e} m^2/s | q={:+} | P={p:.3e} m/s | pusat={c_center:.4} mM",
                    s.display_name, d_coeffs[idx], s.net_charge_ph7
                );
            }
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

        println!("  Tercepat menembus membran pasif (3 teratas di active set):");
        for &(idx, p) in perms.iter().take(3) {
            let s = &substances[idx];
            println!(
                "    {:<22} | q={:+} | P={p:.3e} m/s",
                s.display_name, s.net_charge_ph7
            );
        }
        println!("  Paling tertahan membran pasif (3 terbawah di active set):");
        for &(idx, p) in perms.iter().rev().take(3) {
            let s = &substances[idx];
            println!(
                "    {:<22} | q={:+} | P={p:.3e} m/s",
                s.display_name, s.net_charge_ph7
            );
        }
    }

    if !substances.is_empty() {
        let mut by_mass: Vec<usize> = (0..substances.len()).collect();
        by_mass.sort_by(|&a, &b| {
            let ma = substances[a].molar_mass_kg_mol.unwrap_or(f64::INFINITY);
            let mb = substances[b].molar_mass_kg_mol.unwrap_or(f64::INFINITY);
            ma.total_cmp(&mb)
        });

        let n = by_mass.len();
        let sample_positions = [0, 1, n / 2, n.saturating_sub(2), n.saturating_sub(1)];
        let mut shown = Vec::new();
        println!("\nSampel difusi dinamis (diurutkan dari massa molar di active set):");
        for pos in sample_positions {
            let Some(&idx) = by_mass.get(pos) else {
                continue;
            };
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

    let name_map: BTreeMap<&str, &str> = substances
        .iter()
        .map(|s| (s.substance_id.as_str(), s.display_name.as_str()))
        .collect();
    if args.include_reactions || args.all_substances {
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
        report_stoichiometry_network(&reactions, &substances, &id_to_index, &name_map);
    }

    ExitCode::SUCCESS
}
