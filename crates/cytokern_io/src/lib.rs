// SPDX-License-Identifier: Apache-2.0

//! Lapisan I/O Cytokern untuk membaca snapshot SQLite lintas platform.

use std::path::Path;
use std::time::Duration;

use rusqlite::{Connection, Result};

/// Ringkasan metadata dan isi katalog dari database SQLite lokal.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DbSummary {
    pub schema_version: String,
    pub substance_count: usize,
}

/// Membaca ringkasan dari koneksi SQLite yang sudah terbuka.
pub fn inspect_connection(conn: &Connection) -> Result<DbSummary> {
    let schema_version: String = conn.query_row(
        "SELECT value FROM meta WHERE key = 'schema_version'",
        [],
        |row| row.get(0),
    )?;
    let raw_count: i64 = conn.query_row("SELECT COUNT(*) FROM substances", [], |row| row.get(0))?;
    let substance_count = usize::try_from(raw_count).unwrap_or(0);

    Ok(DbSummary {
        schema_version,
        substance_count,
    })
}

/// Membuka file database SQLite lokal lalu membaca ringkasan isinya.
pub fn inspect_db(path: &Path) -> Result<DbSummary> {
    let conn = Connection::open(path)?;
    conn.busy_timeout(Duration::from_secs(30))?;
    inspect_connection(&conn)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn loads_schema_sql_in_memory() {
        let schema_path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
            .join("data")
            .join("schema.sql");
        let schema_sql = fs::read_to_string(&schema_path).expect("gagal membaca data/schema.sql");

        let conn = Connection::open_in_memory().expect("gagal membuka sqlite in-memory");
        conn.execute_batch(&schema_sql)
            .expect("schema.sql tidak valid");
        conn.execute(
            "INSERT INTO data_sources (source_id, name, license_note, retrieved_at) \
             VALUES ('test', 'Unit Test', 'Apache-2.0', '2026-01-01T00:00:00Z')",
            [],
        )
        .expect("gagal menyisipkan data_sources");
        conn.execute(
            "INSERT INTO substances (substance_id, formula, molar_mass_kg_mol, confidence, source_id) \
             VALUES ('XLYOFNOQVPJJNP-UHFFFAOYSA-N', 'H2O', 0.018015, 'empirical', 'test')",
            [],
        )
        .expect("gagal menyisipkan substance uji");

        let summary = inspect_connection(&conn).expect("gagal membaca ringkasan");
        assert_eq!(summary.schema_version, "1");
        assert_eq!(summary.substance_count, 1);
    }
}
