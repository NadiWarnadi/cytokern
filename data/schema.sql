PRAGMA foreign_keys = ON;

-- Versi kontrak skema & metadata build database
CREATE TABLE IF NOT EXISTS meta (
    key TEXT PRIMARY KEY,
    value TEXT NOT NULL
);

INSERT OR REPLACE INTO meta (key, value) VALUES
    ('schema_version', '1'),
    ('unit_system', 'SI_mM_fL_K_s');

-- Registrasi sumber data pihak ketiga & lisensi untuk atribusi transparan
CREATE TABLE IF NOT EXISTS data_sources (
    source_id TEXT PRIMARY KEY,          -- mis. 'pubchem', 'chebi', 'uniprot', 'bigg_ecoli_core'
    name TEXT NOT NULL,
    url TEXT,
    license_note TEXT NOT NULL,
    retrieved_at TEXT NOT NULL           -- ISO-8601 UTC
);

-- Label terjemahan bebas-engine (Indonesia / Inggris / bahasa lain)
CREATE TABLE IF NOT EXISTS translations (
    entity_type TEXT NOT NULL CHECK (entity_type IN ('substance', 'organism', 'protein', 'reaction', 'gene', 'compartment')),
    entity_id TEXT NOT NULL,
    lang TEXT NOT NULL,                  -- mis. 'en', 'id'
    display_name TEXT NOT NULL,
    description TEXT,
    PRIMARY KEY (entity_type, entity_id, lang)
);

-- Katalog zat kimia (nutrisi, ion, gas, metabolit, antibiotik, racun)
CREATE TABLE IF NOT EXISTS substances (
    substance_id TEXT PRIMARY KEY,       -- InChIKey atau 'chebi:<id>'
    formula TEXT,
    smiles TEXT,
    molar_mass_kg_mol REAL,              -- kg/mol
    xlogp REAL,                          -- polaritas / permeabilitas membran pasif
    net_charge_ph7 INTEGER DEFAULT 0,
    pka REAL,
    osmotic_factor REAL DEFAULT 1.0,     -- faktor disosiasi van 't Hoff
    solubility_mol_m3 REAL,
    confidence TEXT NOT NULL DEFAULT 'empirical'
        CHECK (confidence IN ('empirical', 'curated_model', 'estimated', 'missing')),
    source_id TEXT REFERENCES data_sources(source_id)
);

-- Definisi kompartemen biologis baku
CREATE TABLE IF NOT EXISTS compartments (
    compartment_id TEXT PRIMARY KEY,     -- mis. 'extracellular', 'periplasm', 'cytoplasm', 'mitochondria', 'chloroplast', 'nucleus'
    is_membrane_bounded INTEGER NOT NULL DEFAULT 1 CHECK (is_membrane_bounded IN (0, 1))
);

-- Katalog organisme & entitas aseluler (virus, viroid, bakteri, arkea, eukariot)
CREATE TABLE IF NOT EXISTS organisms (
    organism_id TEXT PRIMARY KEY,        -- 'tax:<ncbi_taxid>' atau strain key
    ncbi_taxid INTEGER,
    scientific_name TEXT NOT NULL,
    domain_class TEXT NOT NULL CHECK (domain_class IN (
        'virus', 'viroid', 'prion', 'bacteria', 'archaea', 'eukarya'
    )),
    baltimore_class TEXT CHECK (baltimore_class IN (
        'dsDNA', 'ssDNA', 'dsRNA', 'ssRNA+', 'ssRNA-', 'ssRNA-RT', 'dsDNA-RT'
    )),
    has_envelope INTEGER NOT NULL DEFAULT 0 CHECK (has_envelope IN (0, 1)),
    has_outer_membrane INTEGER NOT NULL DEFAULT 0 CHECK (has_outer_membrane IN (0, 1)),
    wall_class TEXT NOT NULL DEFAULT 'none' CHECK (wall_class IN (
        'none', 'peptidoglycan_thick', 'peptidoglycan_thin', 'cellulose', 'chitin', 'pseudopeptidoglycan'
    )),
    wall_thickness_nm REAL DEFAULT 0.0,
    cell_volume_fl REAL,                 -- femtoliter (= um^3); untuk virus gunakan volume partikel
    opt_temp_k REAL,
    min_temp_k REAL,
    max_temp_k REAL,
    opt_ph REAL,
    has_flagella INTEGER NOT NULL DEFAULT 0 CHECK (has_flagella IN (0, 1)),
    confidence TEXT NOT NULL DEFAULT 'empirical'
        CHECK (confidence IN ('empirical', 'curated_model', 'estimated', 'missing')),
    source_id TEXT REFERENCES data_sources(source_id)
);

-- Daftar kompartemen yang dimiliki suatu organisme
CREATE TABLE IF NOT EXISTS organism_compartments (
    organism_id TEXT NOT NULL REFERENCES organisms(organism_id) ON DELETE CASCADE,
    compartment_id TEXT NOT NULL REFERENCES compartments(compartment_id),
    volume_fraction REAL NOT NULL CHECK (volume_fraction > 0.0 AND volume_fraction <= 1.0),
    PRIMARY KEY (organism_id, compartment_id)
);

-- Katalog protein (enzim, transporter membran, reseptor, kapsid virus)
CREATE TABLE IF NOT EXISTS proteins (
    protein_id TEXT PRIMARY KEY,         -- UniProt Accession atau kanonik lokal
    ec_number TEXT,                      -- mis. '2.7.1.1' untuk heksokinase
    protein_role TEXT NOT NULL CHECK (protein_role IN (
        'enzyme', 'transporter', 'receptor', 'structural', 'regulator', 'viral_capsid'
    )),
    molecular_weight_kda REAL,
    source_id TEXT REFERENCES data_sources(source_id)
);

-- Katalog gen / operon / plasmid untuk Tingkatan 3 (DNA & Regulasi)
CREATE TABLE IF NOT EXISTS genes (
    gene_id TEXT PRIMARY KEY,
    organism_id TEXT NOT NULL REFERENCES organisms(organism_id) ON DELETE CASCADE,
    locus_tag TEXT,
    replicon_type TEXT NOT NULL DEFAULT 'chromosome' CHECK (replicon_type IN (
        'chromosome', 'plasmid', 'viral_genome', 'organelle_dna'
    )),
    operon_id TEXT,
    protein_id TEXT REFERENCES proteins(protein_id),
    baseline_expression REAL NOT NULL DEFAULT 1.0,
    is_essential INTEGER NOT NULL DEFAULT 0 CHECK (is_essential IN (0, 1)),
    source_id TEXT REFERENCES data_sources(source_id)
);

-- Kepemilikan protein oleh organisme (menentukan reaksi & reseptor aktif secara dinamis)
CREATE TABLE IF NOT EXISTS organism_proteins (
    organism_id TEXT NOT NULL REFERENCES organisms(organism_id) ON DELETE CASCADE,
    protein_id TEXT NOT NULL REFERENCES proteins(protein_id),
    compartment_id TEXT NOT NULL REFERENCES compartments(compartment_id),
    baseline_copy_count REAL,            -- opsional untuk stokastik / kinetika
    PRIMARY KEY (organism_id, protein_id, compartment_id)
);

-- Definisi reaksi biokimia / transport generik
CREATE TABLE IF NOT EXISTS reactions (
    reaction_id TEXT PRIMARY KEY,        -- hash kanonik atau ID model terkurasi
    catalyst_protein_id TEXT REFERENCES proteins(protein_id),
    is_reversible INTEGER NOT NULL DEFAULT 0 CHECK (is_reversible IN (0, 1)),
    delta_g0_j_mol REAL,                 -- energi bebas Gibbs standar (J/mol)
    km_mol_m3 REAL,                      -- konstanta afinitas primer (mol/m3 = mM)
    kcat_s_inv REAL,                     -- turnover number (s^-1)
    opt_temp_k REAL,
    opt_ph REAL,
    confidence TEXT NOT NULL DEFAULT 'curated_model'
        CHECK (confidence IN ('empirical', 'curated_model', 'estimated', 'missing')),
    source_id TEXT REFERENCES data_sources(source_id)
);

-- Reaktan & produk per reaksi beserta kompartemen (mendukung pompa ion & transport)
CREATE TABLE IF NOT EXISTS reaction_participants (
    reaction_id TEXT NOT NULL REFERENCES reactions(reaction_id) ON DELETE CASCADE,
    substance_id TEXT NOT NULL REFERENCES substances(substance_id),
    compartment_id TEXT NOT NULL REFERENCES compartments(compartment_id),
    role TEXT NOT NULL CHECK (role IN ('substrate', 'product')),
    stoich_coeff REAL NOT NULL CHECK (stoich_coeff > 0.0),
    PRIMARY KEY (reaction_id, substance_id, compartment_id, role)
);

-- Aturan interaksi lintas entitas (inhibisi obat, aktivasi enzim, pengikatan reseptor virus)
CREATE TABLE IF NOT EXISTS interactions (
    interaction_id TEXT PRIMARY KEY,
    actor_type TEXT NOT NULL CHECK (actor_type IN ('substance', 'protein')),
    actor_id TEXT NOT NULL,              -- merujuk substance_id atau protein_id
    target_protein_id TEXT NOT NULL REFERENCES proteins(protein_id),
    interaction_type TEXT NOT NULL CHECK (interaction_type IN (
        'competitive_inhibition', 'noncompetitive_inhibition', 'activation',
        'receptor_binding', 'membrane_disruption', 'allosteric_inhibition'
    )),
    ki_or_kd_mol_m3 REAL,                -- afinitas ikatan / konstanta inhibisi (mol/m3)
    confidence TEXT NOT NULL DEFAULT 'empirical'
        CHECK (confidence IN ('empirical', 'curated_model', 'estimated', 'missing')),
    source_id TEXT REFERENCES data_sources(source_id)
);

CREATE INDEX IF NOT EXISTS idx_genes_organism ON genes(organism_id);
CREATE INDEX IF NOT EXISTS idx_org_proteins_org ON organism_proteins(organism_id);
CREATE INDEX IF NOT EXISTS idx_rxn_participants_rxn ON reaction_participants(reaction_id);
CREATE INDEX IF NOT EXISTS idx_interactions_target ON interactions(target_protein_id);