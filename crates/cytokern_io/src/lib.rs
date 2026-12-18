// SPDX-License-Identifier: Apache-2.0

//! Lapisan I/O Cytokern untuk membaca snapshot SQLite lintas platform.

use std::collections::BTreeMap;
use std::path::Path;
use std::time::Duration;

use rusqlite::{Connection, Result};

/// Ringkasan metadata dan isi katalog dari database SQLite lokal.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DbSummary {
    pub schema_version: String,
    pub substance_count: usize,
    pub organism_count: usize,
    pub protein_count: usize,
    pub gene_count: usize,
    pub reaction_count: usize,
    pub participant_count: usize,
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

/// Representasi profil fisik organisme/entitas aseluler dari SQLite.
#[derive(Debug, Clone, PartialEq)]
pub struct OrganismRecord {
    pub organism_id: String,
    pub scientific_name: String,
    pub display_name: String,
    pub domain_class: String,
    pub has_outer_membrane: bool,
    pub wall_class: String,
    pub wall_thickness_nm: f64,
    pub cell_volume_fl: Option<f64>,
    pub opt_temp_k: Option<f64>,
    pub min_temp_k: Option<f64>,
    pub max_temp_k: Option<f64>,
    pub opt_ph: Option<f64>,
    pub has_flagella: bool,
}

/// Satu reaktan atau produk dalam sebuah reaksi biokimia/transport.
#[derive(Debug, Clone, PartialEq)]
pub struct ReactionParticipantRecord {
    pub substance_id: String,
    pub compartment_id: String,
    pub role: String,
    pub stoich_coeff: f64,
}

/// Definisi satu reaksi beserta seluruh partisipannya.
#[derive(Debug, Clone, PartialEq)]
pub struct ReactionRecord {
    pub reaction_id: String,
    pub display_name: String,
    pub catalyst_protein_id: Option<String>,
    pub is_reversible: bool,
    pub km_mol_m3: Option<f64>,
    pub kcat_s_inv: Option<f64>,
    pub participants: Vec<ReactionParticipantRecord>,
}

fn count_table(conn: &Connection, sql: &str) -> Result<usize> {
    let raw: i64 = conn.query_row(sql, [], |row| row.get(0))?;
    Ok(usize::try_from(raw).unwrap_or(0))
}

/// Membaca ringkasan dari koneksi SQLite yang sudah terbuka.
pub fn inspect_connection(conn: &Connection) -> Result<DbSummary> {
    let schema_version: String = conn.query_row(
        "SELECT value FROM meta WHERE key = 'schema_version'",
        [],
        |row| row.get(0),
    )?;

    Ok(DbSummary {
        schema_version,
        substance_count: count_table(conn, "SELECT COUNT(*) FROM substances")?,
        organism_count: count_table(conn, "SELECT COUNT(*) FROM organisms")?,
        protein_count: count_table(conn, "SELECT COUNT(*) FROM proteins")?,
        gene_count: count_table(conn, "SELECT COUNT(*) FROM genes")?,
        reaction_count: count_table(conn, "SELECT COUNT(*) FROM reactions")?,
        participant_count: count_table(conn, "SELECT COUNT(*) FROM reaction_participants")?,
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

/// Memuat seluruh organisme secara deterministik dari koneksi SQLite.
pub fn load_organisms_from_connection(
    conn: &Connection,
    lang: &str,
) -> Result<Vec<OrganismRecord>> {
    let mut stmt = conn.prepare(
        "SELECT o.organism_id,
                o.scientific_name,
                COALESCE(t.display_name, o.scientific_name),
                o.domain_class,
                o.has_outer_membrane,
                o.wall_class,
                o.wall_thickness_nm,
                o.cell_volume_fl,
                o.opt_temp_k,
                o.min_temp_k,
                o.max_temp_k,
                o.opt_ph,
                o.has_flagella
         FROM organisms o
         LEFT JOIN translations t
           ON t.entity_type = 'organism'
          AND t.entity_id = o.organism_id
          AND t.lang = ?1
         ORDER BY o.organism_id ASC",
    )?;

    let rows = stmt.query_map([lang], |row| {
        Ok(OrganismRecord {
            organism_id: row.get(0)?,
            scientific_name: row.get(1)?,
            display_name: row.get(2)?,
            domain_class: row.get(3)?,
            has_outer_membrane: row.get::<_, i64>(4)? != 0,
            wall_class: row.get(5)?,
            wall_thickness_nm: row.get::<_, Option<f64>>(6)?.unwrap_or(0.0),
            cell_volume_fl: row.get(7)?,
            opt_temp_k: row.get(8)?,
            min_temp_k: row.get(9)?,
            max_temp_k: row.get(10)?,
            opt_ph: row.get(11)?,
            has_flagella: row.get::<_, i64>(12)? != 0,
        })
    })?;

    rows.collect()
}

/// Membuka file database SQLite lokal lalu memuat daftar organisme.
pub fn load_organisms(path: &Path, lang: &str) -> Result<Vec<OrganismRecord>> {
    let conn = Connection::open(path)?;
    conn.busy_timeout(Duration::from_secs(30))?;
    load_organisms_from_connection(&conn, lang)
}

/// Memuat seluruh reaksi beserta daftar reaktan/produknya secara deterministik.
pub fn load_reactions_from_connection(
    conn: &Connection,
    lang: &str,
) -> Result<Vec<ReactionRecord>> {
    let mut part_stmt = conn.prepare(
        "SELECT reaction_id, substance_id, compartment_id, role, stoich_coeff
         FROM reaction_participants
         ORDER BY reaction_id ASC, role DESC, compartment_id ASC, substance_id ASC",
    )?;
    let mut by_reaction: BTreeMap<String, Vec<ReactionParticipantRecord>> = BTreeMap::new();
    let part_rows = part_stmt.query_map([], |row| {
        Ok((
            row.get::<_, String>(0)?,
            ReactionParticipantRecord {
                substance_id: row.get(1)?,
                compartment_id: row.get(2)?,
                role: row.get(3)?,
                stoich_coeff: row.get(4)?,
            },
        ))
    })?;
    for entry in part_rows {
        let (rxn_id, part) = entry?;
        by_reaction.entry(rxn_id).or_default().push(part);
    }

    let mut rxn_stmt = conn.prepare(
        "SELECT r.reaction_id,
                COALESCE(t.display_name, r.reaction_id),
                r.catalyst_protein_id,
                r.is_reversible,
                r.km_mol_m3,
                r.kcat_s_inv
         FROM reactions r
         LEFT JOIN translations t
           ON t.entity_type = 'reaction'
          AND t.entity_id = r.reaction_id
          AND t.lang = ?1
         ORDER BY r.reaction_id ASC",
    )?;
    let rows = rxn_stmt.query_map([lang], |row| {
        let reaction_id: String = row.get(0)?;
        let participants = by_reaction.remove(&reaction_id).unwrap_or_default();
        Ok(ReactionRecord {
            reaction_id,
            display_name: row.get(1)?,
            catalyst_protein_id: row.get(2)?,
            is_reversible: row.get::<_, i64>(3)? != 0,
            km_mol_m3: row.get(4)?,
            kcat_s_inv: row.get(5)?,
            participants,
        })
    })?;

    rows.collect()
}

/// Membuka file database SQLite lokal lalu memuat daftar reaksi.
pub fn load_reactions(path: &Path, lang: &str) -> Result<Vec<ReactionRecord>> {
    let conn = Connection::open(path)?;
    conn.busy_timeout(Duration::from_secs(30))?;
    load_reactions_from_connection(&conn, lang)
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
        conn.execute_batch(
            "INSERT INTO data_sources (source_id, name, license_note, retrieved_at)
               VALUES ('test', 'Unit Test', 'Apache-2.0', '2026-01-01T00:00:00Z');
             INSERT INTO compartments (compartment_id, is_membrane_bounded)
               VALUES ('cytoplasm', 1), ('extracellular', 0);
             INSERT INTO substances (substance_id, formula, molar_mass_kg_mol, confidence, source_id)
               VALUES ('XLYOFNOQVPJJNP-UHFFFAOYSA-N', 'H2O', 0.018015, 'empirical', 'test');
             INSERT INTO organisms (organism_id, scientific_name, domain_class, has_outer_membrane, wall_class, wall_thickness_nm, confidence, source_id)
               VALUES ('tax:511145', 'Escherichia coli', 'bacteria', 1, 'peptidoglycan_thin', 4.0, 'curated_model', 'test');
             INSERT INTO proteins (protein_id, protein_role, source_id)
               VALUES ('p_t1', 'transporter', 'test');
             INSERT INTO reactions (reaction_id, catalyst_protein_id, is_reversible, confidence, source_id)
               VALUES ('rxn_t1', 'p_t1', 1, 'curated_model', 'test');
             INSERT INTO reaction_participants (reaction_id, substance_id, compartment_id, role, stoich_coeff)
               VALUES ('rxn_t1', 'XLYOFNOQVPJJNP-UHFFFAOYSA-N', 'extracellular', 'substrate', 1.0),
                      ('rxn_t1', 'XLYOFNOQVPJJNP-UHFFFAOYSA-N', 'cytoplasm', 'product', 1.0);",
        )
        .expect("gagal menyisipkan data uji");
        conn
    }

    #[test]
    fn loads_schema_sql_in_memory() {
        let conn = seed_memory_db();
        let summary = inspect_connection(&conn).expect("gagal membaca ringkasan");
        assert_eq!(summary.schema_version, "1");
        assert_eq!(summary.substance_count, 1);
        assert_eq!(summary.organism_count, 1);
        assert_eq!(summary.protein_count, 1);
        assert_eq!(summary.reaction_count, 1);
        assert_eq!(summary.participant_count, 2);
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

    #[test]
    fn loads_organisms_and_reactions_with_participants() {
        let conn = seed_memory_db();
        let orgs = load_organisms_from_connection(&conn, "id").expect("gagal memuat organisme");
        assert_eq!(orgs.len(), 1);
        assert!(orgs[0].has_outer_membrane);
        assert_eq!(orgs[0].wall_class, "peptidoglycan_thin");

        let rxns = load_reactions_from_connection(&conn, "id").expect("gagal memuat reaksi");
        assert_eq!(rxns.len(), 1);
        assert!(rxns[0].is_reversible);
        assert_eq!(rxns[0].participants.len(), 2);
    }
}
