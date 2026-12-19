// SPDX-License-Identifier: Apache-2.0

//! Runner CLI headless Cytokern untuk Linux server, CI, dan Workbench.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::mem::size_of;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use cytokern_core::{
    CoupledCellConfig, CoupledCellState, CoupledInhibitionMode, CoupledInteractionSpec,
    CoupledParticipant, CoupledReactionSpec, CoupledSubstance, DEFAULT_MOLECULE_DENSITY_KG_M3,
    DiffusionGrid, MembraneContext, SeededRng, StoichReaction, StoichTerm, StoichiometryMatrix,
    SubstanceProps, TargetCompartment, WATER_VISCOSITY_37C_PA_S, WallClass, compute_ph,
    estimate_diffusion_m2_s, estimate_membrane_permeability_m_s, evaluate_osmotic_status,
    sphere_surface_area_m2,
};
use cytokern_io::{
    InitialCompartment, InteractionRecord, OrganismRecord, Placement, ReactionRecord,
    ScenarioConfig, SubstanceRecord,
};

struct CliArgs {
    db_path: Option<PathBuf>,
    scenario_path: Option<PathBuf>,
    output_csv: Option<PathBuf>,
    organism_id: Option<String>,
    includes: Vec<String>,
    include_reactions: bool,
    all_substances: bool,
}

fn parse_args() -> Result<CliArgs, String> {
    let mut db_path = None;
    let mut scenario_path = None;
    let mut output_csv = None;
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
                db_path = Some(PathBuf::from(val));
            }
            "--scenario" => {
                let Some(val) = args.next() else {
                    return Err("argumen --scenario memerlukan path file .toml".to_string());
                };
                scenario_path = Some(PathBuf::from(val));
            }
            "--out" => {
                let Some(val) = args.next() else {
                    return Err("argumen --out memerlukan path file .csv".to_string());
                };
                output_csv = Some(PathBuf::from(val));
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
                    "argumen tidak dikenal: {other}\nOpsi: [--scenario <file.toml> [--out <file.csv>]] [--db <path>] [--organism <id>] [--include <zat>]... [--no-reactions] [--all-substances]"
                ));
            }
        }
    }

    Ok(CliArgs {
        db_path,
        scenario_path,
        output_csv,
        organism_id,
        includes,
        include_reactions,
        all_substances,
    })
}

fn csv_escape(field: &str) -> String {
    if field.contains(',') || field.contains('"') || field.contains('\n') || field.contains('\r') {
        format!("\"{}\"", field.replace('"', "\"\""))
    } else {
        field.to_string()
    }
}

fn run_coupled_scenario(args: &CliArgs, config: &ScenarioConfig) -> Result<(), String> {
    let sim = &config.simulation;
    let grid_cfg = &config.grid;
    let cpl = &config.coupling;

    let db_path = args
        .db_path
        .clone()
        .or_else(|| sim.db_path.as_ref().map(PathBuf::from))
        .unwrap_or_else(|| PathBuf::from("data").join("cytokern.db"));
    if !db_path.exists() {
        return Err(format!("Database tidak ditemukan: {}", db_path.display()));
    }

    let out_path = args
        .output_csv
        .clone()
        .or_else(|| sim.output_csv.as_ref().map(PathBuf::from))
        .unwrap_or_else(|| PathBuf::from("out").join(format!("{}.csv", sim.name)));
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)
            .map_err(|err| format!("gagal membuat folder output {}: {err}", parent.display()))?;
    }

    let organisms = cytokern_io::load_organisms(&db_path, &sim.lang)
        .map_err(|err| format!("gagal memuat organisme: {err}"))?;
    let org = organisms
        .iter()
        .find(|o| o.organism_id == sim.organism_id)
        .ok_or_else(|| format!("organisme tidak ditemukan di DB: {}", sim.organism_id))?;

    let all_reactions = cytokern_io::load_reactions(&db_path, &sim.lang)
        .map_err(|err| format!("gagal memuat reaksi: {err}"))?;
    let interactions = cytokern_io::load_interactions(&db_path, &sim.lang)
        .map_err(|err| format!("gagal memuat interaksi: {err}"))?;

    let queries: Vec<String> = config.substances.iter().map(|s| s.query.clone()).collect();
    let (resolved_ids, missing_queries) = if queries.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        cytokern_io::resolve_substance_ids(&db_path, &queries)
            .map_err(|err| format!("gagal meresolusi zat skenario: {err}"))?
    };
    if !missing_queries.is_empty() {
        return Err(format!(
            "zat dalam skenario tidak ditemukan di katalog: {}",
            missing_queries.join(", ")
        ));
    }

    let participant_ids: BTreeSet<String> = if sim.include_reactions {
        cytokern_io::load_reaction_participant_ids(&db_path, Some(&org.organism_id))
            .map_err(|err| format!("gagal memuat partisipan reaksi: {err}"))?
            .into_iter()
            .collect()
    } else {
        BTreeSet::new()
    };

    let mut active_ids = participant_ids.clone();
    active_ids.extend(resolved_ids.iter().cloned());
    if active_ids.is_empty() {
        return Err(
            "active set kosong; tambahkan [[substances]] atau aktifkan include_reactions"
                .to_string(),
        );
    }

    let active = cytokern_io::load_active_substances_by_ids(&db_path, &sim.lang, &active_ids)
        .map_err(|err| format!("gagal memuat active substance set: {err}"))?;
    let substances = &active.substances;
    if substances.is_empty() {
        return Err("tidak ada senyawa aktif yang berhasil dimuat".to_string());
    }

    let is_cellular = !matches!(org.domain_class.as_str(), "virus" | "viroid" | "prion");
    let membrane = MembraneContext {
        has_outer_membrane: org.has_outer_membrane,
    };

    let d_coeffs: Vec<f64> = substances
        .iter()
        .map(|s| {
            s.molar_mass_kg_mol
                .and_then(|mw| {
                    estimate_diffusion_m2_s(
                        mw,
                        sim.temperature_k,
                        WATER_VISCOSITY_37C_PA_S,
                        DEFAULT_MOLECULE_DENSITY_KG_M3,
                    )
                })
                .unwrap_or(0.0)
        })
        .collect();

    let coupled_subs: Vec<CoupledSubstance> = substances
        .iter()
        .map(|s| {
            let perm = s
                .molar_mass_kg_mol
                .map(|mw| {
                    estimate_membrane_permeability_m_s(
                        &SubstanceProps {
                            molar_mass_kg_mol: mw,
                            xlogp: s.xlogp,
                            net_charge_ph7: s.net_charge_ph7,
                            osmotic_factor: s.osmotic_factor,
                        },
                        membrane,
                    )
                })
                .unwrap_or(0.0);
            CoupledSubstance {
                permeability_m_s: perm,
                molar_mass_kg_mol: s.molar_mass_kg_mol,
                osmotic_factor: s.osmotic_factor,
            }
        })
        .collect();

    let coupled_rxns: Vec<CoupledReactionSpec> = if sim.include_reactions && is_cellular {
        all_reactions
            .iter()
            .filter(|rxn| {
                rxn.participants
                    .iter()
                    .all(|p| active.id_to_index.contains_key(&p.substance_id))
            })
            .map(|rxn| CoupledReactionSpec {
                catalyst_protein_id: rxn.catalyst_protein_id.clone(),
                is_reversible: rxn.is_reversible,
                km_mol_m3: rxn.km_mol_m3,
                kcat_s_inv: rxn.kcat_s_inv,
                participants: rxn
                    .participants
                    .iter()
                    .map(|p| CoupledParticipant {
                        substance_idx: active.id_to_index[&p.substance_id],
                        compartment_id: p.compartment_id.clone(),
                        is_substrate: p.role == "substrate",
                        stoich_coeff: p.stoich_coeff,
                    })
                    .collect(),
            })
            .collect()
    } else {
        Vec::new()
    };

    let coupled_ixs: Vec<CoupledInteractionSpec> = interactions
        .iter()
        .filter(|ix| {
            ix.actor_type == "substance"
                && ix.target_organism_id.as_deref() == Some(org.organism_id.as_str())
        })
        .filter_map(|ix| {
            let &actor_idx = active.id_to_index.get(&ix.actor_id)?;
            let ki = ix.ki_or_kd_mol_m3?;
            if !ki.is_finite() || ki <= 0.0 {
                return None;
            }
            Some(CoupledInteractionSpec {
                actor_substance_idx: actor_idx,
                target_protein_id: ix.target_protein_id.clone(),
                target_compartment: TargetCompartment::parse_str(
                    ix.target_compartment_id.as_deref(),
                    &org.domain_class,
                ),
                mode: CoupledInhibitionMode::parse_str(&ix.interaction_type),
                ki_or_kd_mol_m3: ki,
            })
        })
        .collect();

    let dx_m = grid_cfg.domain_width_m / grid_cfg.width as f64;
    let node_vol_m3 = dx_m * dx_m * grid_cfg.depth_m;
    let total_vol_m3 = (grid_cfg.width * grid_cfg.height) as f64 * node_vol_m3;
    let center = (grid_cfg.width / 2, grid_cfg.height / 2);
    let edge = (0, grid_cfg.height / 2);
    let cell_volume_m3 = org.cell_volume_fl.unwrap_or_else(|| {
        eprintln!(
            "[WARN] cell_volume_fl kosong untuk {}; memakai fallback 1.0 fL",
            org.organism_id
        );
        1.0
    }) * 1e-18;

    let mut grid = DiffusionGrid::new(
        grid_cfg.width,
        grid_cfg.height,
        dx_m,
        grid_cfg.depth_m,
        d_coeffs,
    )
    .map_err(|err| format!("gagal menginisialisasi grid difusi: {err}"))?;

    let cell_config = CoupledCellConfig {
        cell_x: center.0,
        cell_y: center.1,
        cell_count: cpl.cell_count,
        cell_volume_m3,
        cell_surface_area_m2: sphere_surface_area_m2(cell_volume_m3),
        node_volume_m3: node_vol_m3,
        wall_class: WallClass::parse_str(&org.wall_class),
        wall_thickness_nm: org.wall_thickness_nm,
        is_cellular,
        temperature_k: sim.temperature_k,
        ph: sim.ph,
        opt_temp_k: org.opt_temp_k,
        min_temp_k: org.min_temp_k,
        max_temp_k: org.max_temp_k,
        opt_ph: org.opt_ph,
        base_internal_osm_mol_m3: sim.internal_conc_mol_m3,
        base_external_osm_mol_m3: sim.external_conc_mol_m3,
        enable_reactions: cpl.enable_reactions,
        fallback_vmax_mol_m3_s: cpl.fallback_vmax_mol_m3_s,
        fallback_km_mol_m3: cpl.fallback_km_mol_m3,
        viability_decay_rate_s_inv: cpl.viability_decay_rate_s_inv,
    };

    let rxn_count = coupled_rxns.len();
    let ix_count = coupled_ixs.len();
    let mut state = CoupledCellState::new(cell_config, coupled_subs, &coupled_rxns, coupled_ixs)
        .map_err(|err| format!("gagal menginisialisasi state terkopel: {err}"))?;

    if is_cellular && cpl.baseline_metabolite_conc_mol_m3 > 0.0 {
        for sid in &participant_ids {
            if let Some(&idx) = active.id_to_index.get(sid) {
                state.intracellular_concs[idx] = cpl.baseline_metabolite_conc_mol_m3;
            }
        }
    }

    let mut rng = SeededRng::new(sim.seed);
    let mut tracked_indices = Vec::new();
    for (spec, sid) in config.substances.iter().zip(&resolved_ids) {
        let Some(&idx) = active.id_to_index.get(sid) else {
            continue;
        };
        if !tracked_indices.contains(&idx) {
            tracked_indices.push(idx);
        }
        let jitter = if sim.noise_rel_amplitude > 0.0 {
            1.0 + rng.next_signed_f64() * sim.noise_rel_amplitude
        } else {
            1.0
        };
        let eff_conc = (spec.initial_conc_mol_m3 * jitter).max(0.0);

        match spec.initial_compartment {
            InitialCompartment::Intracellular => {
                if is_cellular {
                    state.intracellular_concs[idx] += eff_conc;
                }
            }
            InitialCompartment::Extracellular => match spec.placement {
                Placement::Center => {
                    let prev = grid.get(idx, center.0, center.1).unwrap_or(0.0);
                    grid.set(idx, center.0, center.1, prev + eff_conc)
                        .map_err(|err| err.to_string())?;
                }
                Placement::Border => {
                    for y in 0..grid_cfg.height {
                        for x in 0..grid_cfg.width {
                            if x == 0
                                || x == grid_cfg.width - 1
                                || y == 0
                                || y == grid_cfg.height - 1
                            {
                                let prev = grid.get(idx, x, y).unwrap_or(0.0);
                                grid.set(idx, x, y, prev + eff_conc)
                                    .map_err(|err| err.to_string())?;
                            }
                        }
                    }
                }
                Placement::Uniform => {
                    for y in 0..grid_cfg.height {
                        for x in 0..grid_cfg.width {
                            let prev = grid.get(idx, x, y).unwrap_or(0.0);
                            grid.set(idx, x, y, prev + eff_conc)
                                .map_err(|err| err.to_string())?;
                        }
                    }
                }
                Placement::RandomSpot => {
                    let rx = rng.gen_range_usize(1, grid_cfg.width - 1);
                    let ry = rng.gen_range_usize(1, grid_cfg.height - 1);
                    let prev = grid.get(idx, rx, ry).unwrap_or(0.0);
                    grid.set(idx, rx, ry, prev + eff_conc)
                        .map_err(|err| err.to_string())?;
                }
            },
        }
    }

    if tracked_indices.is_empty() {
        for i in 0..substances.len().min(3) {
            tracked_indices.push(i);
        }
    }

    let initial_mass_kg = state.total_system_mass_kg(&grid);
    let (init_dp_kpa, init_status) = state.evaluate_osmosis(&grid);
    state.refresh_occupancies(&grid);

    let file = File::create(&out_path)
        .map_err(|err| format!("gagal membuat file CSV {}: {err}", out_path.display()))?;
    let mut writer = BufWriter::new(file);
    writeln!(
        writer,
        "tick,time_s,seed,organism_id,temperature_k,ph,osmotic_dp_kpa,osmotic_status,viability,active_flux_l1,substeps,substance_id,display_name,center_ext_mM,center_int_mM,edge_ext_mM,mean_ext_mM,total_sys_mol,system_mass_rel_err,target_occupancy"
    )
    .map_err(|err| format!("gagal menulis header CSV: {err}"))?;

    let ticks = (sim.total_time_s / sim.dt_s).round() as usize;
    let seed = sim.seed;
    let temp_k = sim.temperature_k;
    let ph = sim.ph;
    let org_esc = csv_escape(&org.organism_id);

    let mut rows_written = 0_usize;
    let mut max_sys_mass_err = 0.0_f64;
    let mut max_substeps_all = 0_usize;
    let mut last_dp_kpa = init_dp_kpa;
    let mut last_status = init_status;
    let mut last_flux_l1 = 0.0_f64;

    for tick in 0..=ticks {
        let (substeps, dp_kpa, status, flux_l1) = if tick == 0 {
            (0, init_dp_kpa, init_status, 0.0)
        } else {
            let report = state
                .step(&mut grid, sim.dt_s)
                .map_err(|err| format!("simulasi terkopel gagal di tick {tick}: {err}"))?;
            (
                report.substeps,
                report.osmotic_dp_kpa,
                report.osmotic_status,
                report.active_flux_l1,
            )
        };
        max_substeps_all = max_substeps_all.max(substeps);
        last_dp_kpa = dp_kpa;
        last_status = status;
        last_flux_l1 = flux_l1;

        let curr_mass_kg = state.total_system_mass_kg(&grid);
        let sys_mass_rel_err = if initial_mass_kg > 0.0 {
            (curr_mass_kg - initial_mass_kg).abs() / initial_mass_kg
        } else {
            0.0
        };
        max_sys_mass_err = max_sys_mass_err.max(sys_mass_rel_err);

        let should_write = tick == ticks || tick % sim.sample_every_ticks == 0;
        if !should_write {
            continue;
        }

        let time_s = tick as f64 * sim.dt_s;
        let status_label = match status {
            Some(s) => format!("{s:?}"),
            None => {
                if is_cellular {
                    "Unknown".to_string()
                } else {
                    "VirionNonCell".to_string()
                }
            }
        };
        let viability = state.viability;

        for &idx in &tracked_indices {
            let sub = &substances[idx];
            let sid_esc = csv_escape(&sub.substance_id);
            let name_esc = csv_escape(&sub.display_name);
            let c_ext_center = grid.get(idx, center.0, center.1).unwrap_or(0.0);
            let c_int_center = state.intracellular_concs[idx];
            let c_ext_edge = grid.get(idx, edge.0, edge.1).unwrap_or(0.0);
            let ext_mol = grid.total_moles(idx).unwrap_or(0.0);
            let c_ext_mean = if total_vol_m3 > 0.0 {
                ext_mol / total_vol_m3
            } else {
                0.0
            };
            let total_sys_mol = state.total_system_moles(&grid, idx);
            let occ_str = match state.max_occupancy_for_substance(idx) {
                Some(occ) => format!("{occ:.6}"),
                None => String::new(),
            };

            writeln!(
                writer,
                "{tick},{time_s:.4},{seed},{org_esc},{temp_k:.2},{ph:.2},{dp_kpa:.2},{status_label},{viability:.6},{flux_l1:.6},{substeps},{sid_esc},{name_esc},{c_ext_center:.6},{c_int_center:.6},{c_ext_edge:.6},{c_ext_mean:.6},{total_sys_mol:.6e},{sys_mass_rel_err:.3e},{occ_str}"
            )
            .map_err(|err| format!("gagal menulis baris CSV: {err}"))?;
            rows_written += 1;
        }
    }

    writer
        .flush()
        .map_err(|err| format!("gagal flush file CSV {}: {err}", out_path.display()))?;

    let format_status = |s: Option<cytokern_core::OsmoticStatus>| -> String {
        match s {
            Some(val) => format!("{val:?}"),
            None => {
                if is_cellular {
                    "Unknown".to_string()
                } else {
                    "VirionNonCell".to_string()
                }
            }
        }
    };

    println!("Cytokern Coupled Scenario OK");
    println!("Skenario       : {} (seed={seed})", sim.name);
    println!(
        "Organisme      : {} ({}) | koloni={:.0} sel",
        org.display_name, org.organism_id, cpl.cell_count
    );
    println!(
        "Active set     : {} zat | {rxn_count} reaksi | {ix_count} interaksi ({} dilacak ke CSV)",
        substances.len(),
        tracked_indices.len()
    );
    println!(
        "Grid & waktu   : {}x{}, dx={:.2} um, t={:.2} s ({ticks} tick, max_substeps={max_substeps_all})",
        grid_cfg.width,
        grid_cfg.height,
        dx_m * 1e6,
        sim.total_time_s
    );
    println!(
        "Osmosis        : {:.2} kPa ({}) -> {:.2} kPa ({})",
        init_dp_kpa,
        format_status(init_status),
        last_dp_kpa,
        format_status(last_status)
    );
    println!(
        "Viability      : 1.0000 -> {:.4} | active_flux_l1 akhir={last_flux_l1:.4} mM/s",
        state.viability
    );
    println!("Galat massa kg : {max_sys_mass_err:.3e} (sistem penuh: difusi + membran + reaksi)");
    println!(
        "Output CSV     : {} ({rows_written} baris)",
        out_path.display()
    );

    for &idx in &tracked_indices {
        let occ_label = match state.max_occupancy_for_substance(idx) {
            Some(occ) => format!("{occ:.4}"),
            None => "-".to_string(),
        };
        println!(
            "  {:<20} | ext={:.5} mM | int={:.5} mM | occ={occ_label}",
            substances[idx].display_name,
            grid.get(idx, center.0, center.1).unwrap_or(0.0),
            state.intracellular_concs[idx]
        );
    }

    Ok(())
}

fn run_scenario(args: &CliArgs, scenario_path: &Path) -> Result<(), String> {
    let config = cytokern_io::load_scenario(scenario_path)?;
    if config.coupling.enabled {
        return run_coupled_scenario(args, &config);
    }
    let sim = &config.simulation;
    let grid_cfg = &config.grid;

    let db_path = args
        .db_path
        .clone()
        .or_else(|| sim.db_path.as_ref().map(PathBuf::from))
        .unwrap_or_else(|| PathBuf::from("data").join("cytokern.db"));
    if !db_path.exists() {
        return Err(format!("Database tidak ditemukan: {}", db_path.display()));
    }

    let out_path = args
        .output_csv
        .clone()
        .or_else(|| sim.output_csv.as_ref().map(PathBuf::from))
        .unwrap_or_else(|| PathBuf::from("out").join(format!("{}.csv", sim.name)));
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)
            .map_err(|err| format!("gagal membuat folder output {}: {err}", parent.display()))?;
    }

    let organisms = cytokern_io::load_organisms(&db_path, &sim.lang)
        .map_err(|err| format!("gagal memuat organisme: {err}"))?;
    let org = organisms
        .iter()
        .find(|o| o.organism_id == sim.organism_id)
        .ok_or_else(|| format!("organisme tidak ditemukan di DB: {}", sim.organism_id))?;

    let interactions = cytokern_io::load_interactions(&db_path, &sim.lang)
        .map_err(|err| format!("gagal memuat interaksi: {err}"))?;

    let queries: Vec<String> = config.substances.iter().map(|s| s.query.clone()).collect();
    let (resolved_ids, missing_queries) = if queries.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        cytokern_io::resolve_substance_ids(&db_path, &queries)
            .map_err(|err| format!("gagal meresolusi zat skenario: {err}"))?
    };
    if !missing_queries.is_empty() {
        return Err(format!(
            "zat dalam skenario tidak ditemukan di katalog: {}",
            missing_queries.join(", ")
        ));
    }

    let mut active_ids = BTreeSet::new();
    if sim.include_reactions {
        let participant_ids =
            cytokern_io::load_reaction_participant_ids(&db_path, Some(&org.organism_id))
                .map_err(|err| format!("gagal memuat partisipan reaksi: {err}"))?;
        active_ids.extend(participant_ids);
    }
    active_ids.extend(resolved_ids.iter().cloned());

    if active_ids.is_empty() {
        return Err(
            "active set kosong; tambahkan [[substances]] atau aktifkan include_reactions"
                .to_string(),
        );
    }

    let active = cytokern_io::load_active_substances_by_ids(&db_path, &sim.lang, &active_ids)
        .map_err(|err| format!("gagal memuat active substance set: {err}"))?;
    let substances = &active.substances;
    if substances.is_empty() {
        return Err("tidak ada senyawa aktif yang berhasil dimuat".to_string());
    }

    let d_coeffs: Vec<f64> = substances
        .iter()
        .map(|s| {
            s.molar_mass_kg_mol
                .and_then(|mw| {
                    estimate_diffusion_m2_s(
                        mw,
                        sim.temperature_k,
                        WATER_VISCOSITY_37C_PA_S,
                        DEFAULT_MOLECULE_DENSITY_KG_M3,
                    )
                })
                .unwrap_or(0.0)
        })
        .collect();

    let dx_m = grid_cfg.domain_width_m / grid_cfg.width as f64;
    let total_vol_m3 = (grid_cfg.width * grid_cfg.height) as f64 * dx_m * dx_m * grid_cfg.depth_m;
    let center = (grid_cfg.width / 2, grid_cfg.height / 2);
    let edge = (0, grid_cfg.height / 2);

    let mut grid = DiffusionGrid::new(
        grid_cfg.width,
        grid_cfg.height,
        dx_m,
        grid_cfg.depth_m,
        d_coeffs,
    )
    .map_err(|err| format!("gagal menginisialisasi grid difusi: {err}"))?;

    let mut rng = SeededRng::new(sim.seed);
    let mut tracked_indices = Vec::new();

    for (spec, sid) in config.substances.iter().zip(&resolved_ids) {
        let Some(&idx) = active.id_to_index.get(sid) else {
            continue;
        };
        if !tracked_indices.contains(&idx) {
            tracked_indices.push(idx);
        }
        let jitter = if sim.noise_rel_amplitude > 0.0 {
            1.0 + rng.next_signed_f64() * sim.noise_rel_amplitude
        } else {
            1.0
        };
        let eff_conc = (spec.initial_conc_mol_m3 * jitter).max(0.0);

        match spec.placement {
            Placement::Center => {
                let prev = grid.get(idx, center.0, center.1).unwrap_or(0.0);
                grid.set(idx, center.0, center.1, prev + eff_conc)
                    .map_err(|err| err.to_string())?;
            }
            Placement::Border => {
                for y in 0..grid_cfg.height {
                    for x in 0..grid_cfg.width {
                        if x == 0 || x == grid_cfg.width - 1 || y == 0 || y == grid_cfg.height - 1 {
                            let prev = grid.get(idx, x, y).unwrap_or(0.0);
                            grid.set(idx, x, y, prev + eff_conc)
                                .map_err(|err| err.to_string())?;
                        }
                    }
                }
            }
            Placement::Uniform => {
                for y in 0..grid_cfg.height {
                    for x in 0..grid_cfg.width {
                        let prev = grid.get(idx, x, y).unwrap_or(0.0);
                        grid.set(idx, x, y, prev + eff_conc)
                            .map_err(|err| err.to_string())?;
                    }
                }
            }
            Placement::RandomSpot => {
                let rx = rng.gen_range_usize(1, grid_cfg.width - 1);
                let ry = rng.gen_range_usize(1, grid_cfg.height - 1);
                let prev = grid.get(idx, rx, ry).unwrap_or(0.0);
                grid.set(idx, rx, ry, prev + eff_conc)
                    .map_err(|err| err.to_string())?;
            }
        }
    }

    if tracked_indices.is_empty() {
        for i in 0..substances.len().min(3) {
            grid.set(i, center.0, center.1, 1.0)
                .map_err(|err| err.to_string())?;
            tracked_indices.push(i);
        }
    }

    let mut initial_moles = vec![0.0_f64; substances.len()];
    for (idx, slot) in initial_moles.iter_mut().enumerate() {
        *slot = grid.total_moles(idx).unwrap_or(0.0);
    }

    let ki_map: BTreeMap<&str, f64> = interactions
        .iter()
        .filter(|ix| {
            ix.actor_type == "substance"
                && ix.target_organism_id.as_deref() == Some(org.organism_id.as_str())
        })
        .filter_map(|ix| {
            let ki = ix.ki_or_kd_mol_m3?;
            if ki.is_finite() && ki > 0.0 {
                Some((ix.actor_id.as_str(), ki))
            } else {
                None
            }
        })
        .fold(BTreeMap::new(), |mut acc, (actor, ki)| {
            acc.entry(actor)
                .and_modify(|cur| {
                    if ki < *cur {
                        *cur = ki;
                    }
                })
                .or_insert(ki);
            acc
        });

    let wall = WallClass::parse_str(&org.wall_class);
    let (dp_kpa, status_label) = if org.domain_class == "virus" {
        (0.0, "VirionNonCell".to_string())
    } else {
        match evaluate_osmotic_status(
            sim.temperature_k,
            sim.internal_conc_mol_m3,
            sim.external_conc_mol_m3,
            wall,
            org.wall_thickness_nm,
        ) {
            Some((dp_pa, status)) => (dp_pa / 1000.0, format!("{status:?}")),
            None => (0.0, "Unknown".to_string()),
        }
    };

    let file = File::create(&out_path)
        .map_err(|err| format!("gagal membuat file CSV {}: {err}", out_path.display()))?;
    let mut writer = BufWriter::new(file);
    writeln!(
        writer,
        "tick,time_s,seed,organism_id,temperature_k,ph,osmotic_dp_kpa,osmotic_status,substeps,substance_id,display_name,center_mM,edge_mM,mean_mM,total_mol,mass_rel_err,target_occupancy"
    )
    .map_err(|err| format!("gagal menulis header CSV: {err}"))?;

    let ticks = (sim.total_time_s / sim.dt_s).round() as usize;
    let seed = sim.seed;
    let temp_k = sim.temperature_k;
    let ph = sim.ph;
    let org_esc = csv_escape(&org.organism_id);

    let mut rows_written = 0_usize;
    let mut max_mass_err_all = 0.0_f64;
    let mut max_substeps_all = 0_usize;

    for tick in 0..=ticks {
        let substeps = if tick == 0 {
            0
        } else {
            grid.step(sim.dt_s)
                .map_err(|err| format!("simulasi difusi gagal di tick {tick}: {err}"))?
        };
        max_substeps_all = max_substeps_all.max(substeps);
        let time_s = tick as f64 * sim.dt_s;

        let should_write = tick == ticks || tick % sim.sample_every_ticks == 0;
        for &idx in &tracked_indices {
            let total_mol = grid.total_moles(idx).unwrap_or(0.0);
            let before = initial_moles[idx];
            let rel_err = if before > 0.0 {
                (total_mol - before).abs() / before
            } else {
                0.0
            };
            max_mass_err_all = max_mass_err_all.max(rel_err);

            if !should_write {
                continue;
            }
            let sub = &substances[idx];
            let sid_esc = csv_escape(&sub.substance_id);
            let name_esc = csv_escape(&sub.display_name);
            let c_center = grid.get(idx, center.0, center.1).unwrap_or(0.0);
            let c_edge = grid.get(idx, edge.0, edge.1).unwrap_or(0.0);
            let c_mean = if total_vol_m3 > 0.0 {
                total_mol / total_vol_m3
            } else {
                0.0
            };
            let occ_str = match ki_map.get(sub.substance_id.as_str()) {
                Some(&ki) => format!("{:.6}", c_center / (c_center + ki)),
                None => String::new(),
            };

            writeln!(
                writer,
                "{tick},{time_s:.4},{seed},{org_esc},{temp_k:.2},{ph:.2},{dp_kpa:.2},{status_label},{substeps},{sid_esc},{name_esc},{c_center:.6},{c_edge:.6},{c_mean:.6},{total_mol:.6e},{rel_err:.3e},{occ_str}"
            )
            .map_err(|err| format!("gagal menulis baris CSV: {err}"))?;
            rows_written += 1;
        }
    }

    writer
        .flush()
        .map_err(|err| format!("gagal flush file CSV {}: {err}", out_path.display()))?;

    println!("Cytokern Scenario OK");
    println!("Skenario       : {} (seed={seed})", sim.name);
    println!(
        "Organisme      : {} ({})",
        org.display_name, org.organism_id
    );
    println!(
        "Active set     : {} zat dimuat ({} dilacak ke CSV)",
        substances.len(),
        tracked_indices.len()
    );
    println!(
        "Grid & waktu   : {}x{}, dx={:.2} um, t={:.2} s ({ticks} tick, max_substeps={max_substeps_all})",
        grid_cfg.width,
        grid_cfg.height,
        dx_m * 1e6,
        sim.total_time_s
    );
    println!("Osmosis        : dPi={dp_kpa:.2} kPa -> {status_label}");
    println!("Galat massa    : {max_mass_err_all:.3e} (batas kontrak < 1.000e-9)");
    println!(
        "Output CSV     : {} ({rows_written} baris)",
        out_path.display()
    );

    Ok(())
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

fn report_organism_comparison(organisms: &[OrganismRecord], default_temp_k: f64) {
    if organisms.is_empty() {
        return;
    }
    println!("\nPerbandingan struktural lintas organisme (+10 mM zat terlarut di dalam):");
    for org in organisms {
        let wall = WallClass::parse_str(&org.wall_class);
        let burst_kpa = wall.burst_pressure_pa(org.wall_thickness_nm) / 1000.0;
        let status_text = if org.domain_class == "virus" {
            "virion (non-sel)".to_string()
        } else {
            match evaluate_osmotic_status(
                org.opt_temp_k.unwrap_or(default_temp_k),
                300.0,
                290.0,
                wall,
                org.wall_thickness_nm,
            ) {
                Some((_, status)) => format!("{status:?}"),
                None => "N/A".to_string(),
            }
        };
        println!(
            "  {:<24} | {:<8} | {:<19} | {:>5.1} nm | OM={:<5} | burst≈{:>6.0} kPa | {status_text}",
            org.display_name,
            org.domain_class,
            org.wall_class,
            org.wall_thickness_nm,
            org.has_outer_membrane,
            burst_kpa
        );
    }
}

fn report_selectivity_audit(
    db_path: &Path,
    interactions: &[InteractionRecord],
    organisms: &[OrganismRecord],
    filter_ids: &[String],
) {
    if interactions.is_empty() {
        return;
    }

    let filter_set: BTreeSet<&str> = filter_ids.iter().map(String::as_str).collect();
    let shown: Vec<&InteractionRecord> = if filter_set.is_empty() {
        interactions.iter().collect()
    } else {
        interactions
            .iter()
            .filter(|ix| filter_set.contains(ix.actor_id.as_str()))
            .collect()
    };

    let org_map: BTreeMap<&str, &OrganismRecord> = organisms
        .iter()
        .map(|o| (o.organism_id.as_str(), o))
        .collect();

    println!("\nAudit selektivitas interaksi (obat/racun -> target organisme):");
    if shown.is_empty() {
        println!("  Tidak ada interaksi terdaftar untuk zat --include yang dipilih.");
        return;
    }

    let actor_ids: BTreeSet<String> = shown
        .iter()
        .filter(|ix| ix.actor_type == "substance")
        .map(|ix| ix.actor_id.clone())
        .collect();
    let actor_records: BTreeMap<String, SubstanceRecord> = if actor_ids.is_empty() {
        BTreeMap::new()
    } else {
        match cytokern_io::load_active_substances_by_ids(db_path, "id", &actor_ids) {
            Ok(set) => set
                .substances
                .into_iter()
                .map(|s| (s.substance_id.clone(), s))
                .collect(),
            Err(_) => BTreeMap::new(),
        }
    };

    let mut targeted_orgs: BTreeSet<&str> = BTreeSet::new();
    for ix in &shown {
        let org_id = ix.target_organism_id.as_deref().unwrap_or("");
        if !org_id.is_empty() {
            targeted_orgs.insert(org_id);
        }
        let org_label = org_map
            .get(org_id)
            .map(|o| o.display_name.as_str())
            .unwrap_or("unlinked");
        let ki_str = match ix.ki_or_kd_mol_m3 {
            Some(v) => format!("{:.2} uM", v * 1000.0),
            None => "N/A".to_string(),
        };
        let perm_str = match (actor_records.get(&ix.actor_id), org_map.get(org_id)) {
            (Some(sub), Some(org)) => sub
                .molar_mass_kg_mol
                .map(|mw| {
                    let p = estimate_membrane_permeability_m_s(
                        &SubstanceProps {
                            molar_mass_kg_mol: mw,
                            xlogp: sub.xlogp,
                            net_charge_ph7: sub.net_charge_ph7,
                            osmotic_factor: sub.osmotic_factor,
                        },
                        MembraneContext {
                            has_outer_membrane: org.has_outer_membrane,
                        },
                    );
                    format!("P={p:.2e} m/s")
                })
                .unwrap_or_else(|| "P=N/A".to_string()),
            _ => "P=N/A".to_string(),
        };

        println!(
            "  {:<16} -> {:<22} | {:<23} | Ki/Kd={ki_str:<9} | {perm_str:<13} | {}",
            ix.actor_display_name, org_label, ix.interaction_type, ix.confidence
        );
    }

    let untouched: Vec<&str> = organisms
        .iter()
        .filter(|o| !targeted_orgs.contains(o.organism_id.as_str()))
        .map(|o| o.display_name.as_str())
        .collect();
    if !untouched.is_empty() {
        println!(
            "  Tidak memiliki target pada interaksi di atas: {}",
            untouched.join(", ")
        );
    }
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

    if active_rxns.is_empty() {
        return;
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
        println!("  Selisih massa terbesar (top 5):");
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

fn select_default_organism<'a>(
    db_path: &Path,
    organisms: &'a [OrganismRecord],
) -> Option<&'a OrganismRecord> {
    for org in organisms {
        if let Ok(ids) = cytokern_io::load_reaction_participant_ids(db_path, Some(&org.organism_id))
            && !ids.is_empty()
        {
            return Some(org);
        }
    }
    organisms.first()
}

fn main() -> ExitCode {
    let args = match parse_args() {
        Ok(a) => a,
        Err(msg) => {
            eprintln!("{msg}");
            return ExitCode::FAILURE;
        }
    };

    if let Some(scenario_path) = args.scenario_path.as_deref() {
        return match run_scenario(&args, scenario_path) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                eprintln!("[ERR] {err}");
                ExitCode::FAILURE
            }
        };
    }

    let db_path = args
        .db_path
        .unwrap_or_else(|| PathBuf::from("data").join("cytokern.db"));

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
    let interactions = match cytokern_io::load_interactions(&db_path, "id") {
        Ok(list) => list,
        Err(err) => {
            eprintln!("Gagal memuat interaksi: {err}");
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
        None => select_default_organism(&db_path, &organisms),
    };

    let (resolved_include_ids, missing_includes) = if args.includes.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        match cytokern_io::resolve_substance_ids(&db_path, &args.includes) {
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
        let all = match cytokern_io::load_substances(&db_path, "id") {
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
            match cytokern_io::load_reaction_participant_ids(&db_path, org_filter) {
                Ok(ids) => active_ids.extend(ids),
                Err(err) => {
                    eprintln!("Gagal mengambil partisipan reaksi: {err}");
                    return ExitCode::FAILURE;
                }
            }
        }
        active_ids.extend(resolved_include_ids.iter().cloned());

        if active_ids.is_empty() {
            if !args.include_reactions {
                eprintln!(
                    "Tidak ada zat aktif yang dipilih; hapus --no-reactions atau tambahkan --include <zat>."
                );
                return ExitCode::FAILURE;
            }
            (Vec::new(), BTreeMap::new(), "organisme belum punya reaksi")
        } else {
            let active_set =
                match cytokern_io::load_active_substances_by_ids(&db_path, "id", &active_ids) {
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
        }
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
        "Katalog        : {} organisme, {} senyawa, {} protein, {} gen, {} interaksi",
        summary.organism_count,
        summary.substance_count,
        summary.protein_count,
        summary.gene_count,
        summary.interaction_count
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

    if !substances.is_empty() {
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

        let mut initial_moles = vec![0.0_f64; substances.len()];
        for (i, slot) in initial_moles.iter_mut().enumerate() {
            let _ = grid.set(i, center.0, center.1, 10.0);
            *slot = grid.total_moles(i).unwrap_or(0.0);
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

        let max_rel_err = initial_moles
            .iter()
            .enumerate()
            .map(|(i, &before)| {
                if before == 0.0 {
                    return 0.0;
                }
                let after = grid.total_moles(i).unwrap_or(0.0);
                (after - before).abs() / before
            })
            .fold(0.0_f64, f64::max);

        let grid_bytes = (substances.len() * width * height + width * height) * size_of::<f64>();
        let grid_kb = grid_bytes as f64 / 1024.0;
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

    report_organism_comparison(&organisms, temp_k);
    report_selectivity_audit(&db_path, &interactions, &organisms, &resolved_include_ids);

    let name_map: BTreeMap<&str, &str> = substances
        .iter()
        .map(|s| (s.substance_id.as_str(), s.display_name.as_str()))
        .collect();
    if (args.include_reactions || args.all_substances) && !substances.is_empty() {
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
