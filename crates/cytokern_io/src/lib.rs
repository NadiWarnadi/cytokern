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

/// Representasi baris senyawa yang dimuat dari database lokal.
#[derive(Debug, Clone, PartialEq)]
pub struct SubstanceRecord {
    pub substance_id: String,
    pub display_name: String,
    pub formula: Option<String>,
    pub molar_mass_kg_mol: Option<f64>,
    pub xlogp: Option<f64>,
    pub net_charge_ph7: i32,
    pub osmotic_factor: f64,
    pub confidence: String,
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

/// Memuat seluruh senyawa secara deterministik dari koneksi SQLite.
pub fn load_substances_from_connection(
    conn: &Connection,
    lang: &str,
) -> Result<Vec<SubstanceRecord>> {
    let mut stmt = conn.prepare(
        "SELECT s.substance_id,
                COALESCE(t.display_name, s.formula, s.substance_id),
                s.formula,
                s.molar_mass_kg_mol,
                s.xlogp,
                s.net_charge_ph7,
                s.osmotic_factor,
                s.confidence
         FROM substances s
         LEFT JOIN translations t
           ON t.entity_type = 'substance'
          AND t.entity_id = s.substance_id
          AND t.lang = ?1
         ORDER BY s.substance_id ASC",
    )?;

    let rows = stmt.query_map([lang], |row| {
        Ok(SubstanceRecord {
            substance_id: row.get(0)?,
            display_name: row.get(1)?,
            formula: row.get(2)?,
            molar_mass_kg_mol: row.get(3)?,
            xlogp: row.get(4)?,
            net_charge_ph7: row.get::<_, Option<i32>>(5)?.unwrap_or(0),
            osmotic_factor: row.get::<_, Option<f64>>(6)?.unwrap_or(1.0),
            confidence: row.get(7)?,
        })
    })?;

    rows.collect()
}

/// Membuka file database SQLite lokal lalu memuat daftar senyawa.
pub fn load_substances(path: &Path, lang: &str) -> Result<Vec<SubstanceRecord>> {
    let conn = Connection::open(path)?;
    conn.busy_timeout(Duration::from_secs(30))?;
    load_substances_from_connection(&conn, lang)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn seed_memory_db() -> Connection {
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
        conn
    }

    #[test]
    fn loads_schema_sql_in_memory() {
        let conn = seed_memory_db();
        let summary = inspect_connection(&conn).expect("gagal membaca ringkasan");
        assert_eq!(summary.schema_version, "1");
        assert_eq!(summary.substance_count, 1);
    }

    #[test]
    fn loads_substances_with_translation_fallback() {
        let conn = seed_memory_db();
        let list = load_substances_from_connection(&conn, "id").expect("gagal memuat senyawa");
        assert_eq!(list.len(), 1);
        assert_eq!(list[0].display_name, "H2O");
        assert_eq!(list[0].osmotic_factor, 1.0);
        assert_eq!(list[0].net_charge_ph7, 0);
    }
}
