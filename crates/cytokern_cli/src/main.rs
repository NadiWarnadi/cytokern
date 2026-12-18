// SPDX-License-Identifier: Apache-2.0

//! Runner CLI headless Cytokern untuk Linux server, CI, dan Workbench.

use std::env;
use std::path::PathBuf;
use std::process::ExitCode;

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

    match cytokern_io::inspect_db(&db_path) {
        Ok(summary) => {
            let ph_check = cytokern_core::compute_ph(1e-4).unwrap_or(f64::NAN);
            println!("Cytokern CLI OK");
            println!("Database       : {}", db_path.display());
            println!("Schema version : {}", summary.schema_version);
            println!("Jumlah senyawa : {}", summary.substance_count);
            println!("Sanity pH netral (1e-4 mol/m^3 H+) = {ph_check:.2}");
            ExitCode::SUCCESS
        }
        Err(err) => {
            eprintln!("Gagal membaca database {}: {err}", db_path.display());
            ExitCode::FAILURE
        }
    }
}
