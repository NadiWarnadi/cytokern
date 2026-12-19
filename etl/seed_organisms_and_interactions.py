# SPDX-License-Identifier: Apache-2.0
"""Tambahkan organisme pembanding lintas domain, protein target kanonik, dan tabel interactions."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import re
import sqlite3
import sys

ROOT = Path(__file__).resolve().parent.parent
DB_PATH = ROOT / "data" / "cytokern.db"
SOURCE_ID = "cytokern_textbook_baseline"
CID_PATTERN = re.compile(r"PubChem CID (\d+)")

# Kompartemen tambahan agar posisi protein Gram-negatif & virus akurat.
EXTRA_COMPARTMENTS: list[tuple[str, int, str, str]] = [
    ("periplasm", 1, "Periplasm", "Periplasma"),
    ("capsid", 0, "Capsid", "Kapsid"),
]

# Profil organisme pembanding (tanpa mengubah tax:511145 E. coli MG1655 yang sudah ada).
# Format tuple sesuai kolom tabel organisms + terjemahan (en, id).
ORGANISMS: list[dict] = [
    {
        "organism_id": "tax:224308",
        "ncbi_taxid": 224308,
        "scientific_name": "Bacillus subtilis subsp. subtilis str. 168",
        "domain_class": "bacteria",
        "baltimore_class": None,
        "has_envelope": 0,
        "has_outer_membrane": 0,
        "wall_class": "peptidoglycan_thick",
        "wall_thickness_nm": 35.0,
        "cell_volume_fl": 2.5,
        "opt_temp_k": 303.15,   # 30 C
        "min_temp_k": 283.15,   # 10 C
        "max_temp_k": 325.15,   # 52 C
        "opt_ph": 7.0,
        "has_flagella": 1,
        "confidence": "curated_model",
        "compartments": [("cytoplasm", 0.80)],
        "en": ("B. subtilis 168", "Gram-positive model bacterium (thick peptidoglycan wall)"),
        "id": ("B. subtilis 168", "Bakteri model Gram-positif (dinding peptidoglikan tebal)"),
    },
    {
        "organism_id": "tax:4932",
        "ncbi_taxid": 4932,
        "scientific_name": "Saccharomyces cerevisiae",
        "domain_class": "eukarya",
        "baltimore_class": None,
        "has_envelope": 0,
        "has_outer_membrane": 0,
        "wall_class": "chitin",
        "wall_thickness_nm": 120.0,
        "cell_volume_fl": 42.0,
        "opt_temp_k": 303.15,   # 30 C
        "min_temp_k": 278.15,   # 5 C
        "max_temp_k": 315.15,   # 42 C
        "opt_ph": 5.5,
        "has_flagella": 0,
        "confidence": "curated_model",
        "compartments": [("cytoplasm", 0.65)],
        "en": ("S. cerevisiae (yeast)", "Eukaryotic model yeast (fungal cell wall)"),
        "id": ("S. cerevisiae (ragi)", "Ragi model eukariot (dinding sel jamur)"),
    },
    {
        "organism_id": "virus:escherichia_phage_t4",
        "ncbi_taxid": None,     # dibiarkan NULL sampai dicocokkan langsung ke NCBI Taxonomy
        "scientific_name": "Escherichia phage T4",
        "domain_class": "virus",
        "baltimore_class": "dsDNA",
        "has_envelope": 0,
        "has_outer_membrane": 0,
        "wall_class": "none",
        "wall_thickness_nm": 0.0,
        "cell_volume_fl": 0.0008,  # estimasi orde ukuran partikel kepala+ekor (~8e-4 fL)
        "opt_temp_k": 310.15,
        "min_temp_k": 281.15,
        "max_temp_k": 318.15,
        "opt_ph": 7.0,
        "has_flagella": 0,
        "confidence": "estimated",
        "compartments": [("capsid", 1.0)],
        "en": ("Escherichia phage T4", "Acellular dsDNA bacteriophage (non-enveloped)"),
        "id": ("Bakteriofag T4", "Bakteriofag dsDNA aseluler (tanpa selubung lipid)"),
    },
]

# Protein target/struktural kanonik (memakai ID lokal sampai diganti UniProt Accession di pass ETL berikutnya).
PROTEINS: list[dict] = [
    {
        "protein_id": "local:ecoli_pbp_transpeptidase",
        "ec_number": None,
        "protein_role": "enzyme",
        "organism_id": "tax:511145",
        "compartment_id": "periplasm",
        "en": "Penicillin-binding protein (PBP) complex",
        "id": "Kompleks PBP (sintesis peptidoglikan)",
    },
    {
        "protein_id": "local:bsub_pbp_transpeptidase",
        "ec_number": None,
        "protein_role": "enzyme",
        "organism_id": "tax:224308",
        "compartment_id": "extracellular",
        "en": "Penicillin-binding protein (PBP) complex",
        "id": "Kompleks PBP (sintesis peptidoglikan)",
    },
    {
        "protein_id": "local:ecoli_50s_ribosome",
        "ec_number": None,
        "protein_role": "structural",
        "organism_id": "tax:511145",
        "compartment_id": "cytoplasm",
        "en": "Bacterial 50S ribosomal subunit",
        "id": "Subunit ribosom bakteri 50S",
    },
    {
        "protein_id": "local:bsub_50s_ribosome",
        "ec_number": None,
        "protein_role": "structural",
        "organism_id": "tax:224308",
        "compartment_id": "cytoplasm",
        "en": "Bacterial 50S ribosomal subunit",
        "id": "Subunit ribosom bakteri 50S",
    },
    {
        "protein_id": "local:ecoli_30s_ribosome",
        "ec_number": None,
        "protein_role": "structural",
        "organism_id": "tax:511145",
        "compartment_id": "cytoplasm",
        "en": "Bacterial 30S ribosomal subunit",
        "id": "Subunit ribosom bakteri 30S",
    },
    {
        "protein_id": "local:bsub_30s_ribosome",
        "ec_number": None,
        "protein_role": "structural",
        "organism_id": "tax:224308",
        "compartment_id": "cytoplasm",
        "en": "Bacterial 30S ribosomal subunit",
        "id": "Subunit ribosom bakteri 30S",
    },
    {
        "protein_id": "local:ecoli_rnap",
        "ec_number": "2.7.7.6",
        "protein_role": "enzyme",
        "organism_id": "tax:511145",
        "compartment_id": "cytoplasm",
        "en": "Bacterial DNA-directed RNA polymerase",
        "id": "RNA polimerase bakteri",
    },
    {
        "protein_id": "local:bsub_rnap",
        "ec_number": "2.7.7.6",
        "protein_role": "enzyme",
        "organism_id": "tax:224308",
        "compartment_id": "cytoplasm",
        "en": "Bacterial DNA-directed RNA polymerase",
        "id": "RNA polimerase bakteri",
    },
    {
        "protein_id": "local:ecoli_cytochrome_oxidase",
        "ec_number": None,
        "protein_role": "enzyme",
        "organism_id": "tax:511145",
        "compartment_id": "cytoplasm",
        "en": "Terminal cytochrome oxidase complex",
        "id": "Kompleks sitokrom oksidase terminal",
    },
    {
        "protein_id": "local:yeast_80s_ribosome",
        "ec_number": None,
        "protein_role": "structural",
        "organism_id": "tax:4932",
        "compartment_id": "cytoplasm",
        "en": "Eukaryotic 80S ribosome",
        "id": "Ribosom eukariot 80S",
    },
    {
        "protein_id": "local:yeast_cytochrome_c_oxidase",
        "ec_number": None,
        "protein_role": "enzyme",
        "organism_id": "tax:4932",
        "compartment_id": "cytoplasm",
        "en": "Mitochondrial cytochrome c oxidase (Complex IV)",
        "id": "Sitokrom c oksidase mitokondria (Kompleks IV)",
    },
    {
        "protein_id": "local:t4_capsid_major",
        "ec_number": None,
        "protein_role": "viral_capsid",
        "organism_id": "virus:escherichia_phage_t4",
        "compartment_id": "capsid",
        "en": "T4 major capsid protein",
        "id": "Protein kapsid utama fag T4",
    },
]

# Nilai ki_or_kd dalam mol/m^3 (= mM; contoh: 5e-3 mol/m^3 = 5 uM).
# S. cerevisiae & Bakteriofag T4 sengaja tidak diberi target antibiotik bakteri untuk uji selektivitas.
INTERACTION_SPECS: list[dict] = [
    {
        "interaction_id": "ix:ampicillin_ecoli_pbp",
        "cids": {6249},
        "aliases": {"ampicillin", "ampisilin"},
        "target_protein_id": "local:ecoli_pbp_transpeptidase",
        "interaction_type": "competitive_inhibition",
        "ki_or_kd_mol_m3": 5.0e-3,
    },
    {
        "interaction_id": "ix:ampicillin_bsub_pbp",
        "cids": {6249},
        "aliases": {"ampicillin", "ampisilin"},
        "target_protein_id": "local:bsub_pbp_transpeptidase",
        "interaction_type": "competitive_inhibition",
        "ki_or_kd_mol_m3": 1.0e-3,
    },
    {
        "interaction_id": "ix:penicillin_g_ecoli_pbp",
        "cids": set(),
        "aliases": {"penicillin g", "benzylpenicillin"},
        "target_protein_id": "local:ecoli_pbp_transpeptidase",
        "interaction_type": "competitive_inhibition",
        "ki_or_kd_mol_m3": 2.0e-2,
    },
    {
        "interaction_id": "ix:penicillin_g_bsub_pbp",
        "cids": set(),
        "aliases": {"penicillin g", "benzylpenicillin"},
        "target_protein_id": "local:bsub_pbp_transpeptidase",
        "interaction_type": "competitive_inhibition",
        "ki_or_kd_mol_m3": 5.0e-4,
    },
    {
        "interaction_id": "ix:amoxicillin_ecoli_pbp",
        "cids": set(),
        "aliases": {"amoxicillin"},
        "target_protein_id": "local:ecoli_pbp_transpeptidase",
        "interaction_type": "competitive_inhibition",
        "ki_or_kd_mol_m3": 5.0e-3,
    },
    {
        "interaction_id": "ix:amoxicillin_bsub_pbp",
        "cids": set(),
        "aliases": {"amoxicillin"},
        "target_protein_id": "local:bsub_pbp_transpeptidase",
        "interaction_type": "competitive_inhibition",
        "ki_or_kd_mol_m3": 1.0e-3,
    },
    {
        "interaction_id": "ix:chloramphenicol_ecoli_50s",
        "cids": {5959},
        "aliases": {"chloramphenicol", "kloramfenikol"},
        "target_protein_id": "local:ecoli_50s_ribosome",
        "interaction_type": "noncompetitive_inhibition",
        "ki_or_kd_mol_m3": 5.0e-3,
    },
    {
        "interaction_id": "ix:chloramphenicol_bsub_50s",
        "cids": {5959},
        "aliases": {"chloramphenicol", "kloramfenikol"},
        "target_protein_id": "local:bsub_50s_ribosome",
        "interaction_type": "noncompetitive_inhibition",
        "ki_or_kd_mol_m3": 3.0e-3,
    },
    {
        "interaction_id": "ix:tetracycline_ecoli_30s",
        "cids": set(),
        "aliases": {"tetracycline"},
        "target_protein_id": "local:ecoli_30s_ribosome",
        "interaction_type": "competitive_inhibition",
        "ki_or_kd_mol_m3": 1.0e-3,
    },
    {
        "interaction_id": "ix:tetracycline_bsub_30s",
        "cids": set(),
        "aliases": {"tetracycline"},
        "target_protein_id": "local:bsub_30s_ribosome",
        "interaction_type": "competitive_inhibition",
        "ki_or_kd_mol_m3": 1.0e-3,
    },
    {
        "interaction_id": "ix:rifampicin_ecoli_rnap",
        "cids": set(),
        "aliases": {"rifampicin", "rifampin"},
        "target_protein_id": "local:ecoli_rnap",
        "interaction_type": "allosteric_inhibition",
        "ki_or_kd_mol_m3": 1.0e-5,
    },
    {
        "interaction_id": "ix:rifampicin_bsub_rnap",
        "cids": set(),
        "aliases": {"rifampicin", "rifampin"},
        "target_protein_id": "local:bsub_rnap",
        "interaction_type": "allosteric_inhibition",
        "ki_or_kd_mol_m3": 1.0e-5,
    },
    {
        "interaction_id": "ix:cyanide_ecoli_cox",
        "cids": set(),
        "aliases": {"sodium cyanide"},
        "target_protein_id": "local:ecoli_cytochrome_oxidase",
        "interaction_type": "noncompetitive_inhibition",
        "ki_or_kd_mol_m3": 2.0e-2,
    },
    {
        "interaction_id": "ix:cyanide_yeast_cox",
        "cids": set(),
        "aliases": {"sodium cyanide"},
        "target_protein_id": "local:yeast_cytochrome_c_oxidase",
        "interaction_type": "noncompetitive_inhibition",
        "ki_or_kd_mol_m3": 1.0e-2,
    },
]


def load_substance_lookup(conn: sqlite3.Connection) -> tuple[dict[int, str], dict[str, str]]:
    cid_to_sid: dict[int, str] = {}
    alias_to_sid: dict[str, str] = {}

    rows = conn.execute(
        """
        SELECT s.substance_id, t.display_name, t.description
        FROM substances s
        LEFT JOIN translations t
          ON t.entity_type = 'substance'
         AND t.entity_id = s.substance_id
        ORDER BY s.substance_id ASC
        """
    ).fetchall()
    for sid, display_name, description in rows:
        if display_name:
            alias_to_sid.setdefault(display_name.strip().lower(), sid)
        match = CID_PATTERN.search(description or "")
        if match:
            cid_to_sid.setdefault(int(match.group(1)), sid)
    return cid_to_sid, alias_to_sid


def resolve_substance(
    spec: dict,
    cid_to_sid: dict[int, str],
    alias_to_sid: dict[str, str],
) -> str | None:
    for cid in spec["cids"]:
        if cid in cid_to_sid:
            return cid_to_sid[cid]
    for alias in spec["aliases"]:
        sid = alias_to_sid.get(alias.lower())
        if sid is not None:
            return sid
    return None


def main() -> int:
    if not DB_PATH.exists():
        print(f"[ERR] Database tidak ditemukan: {DB_PATH}")
        return 1

    conn = sqlite3.connect(DB_PATH, timeout=30.0)
    try:
        conn.execute("PRAGMA journal_mode = WAL;")
        conn.execute("PRAGMA foreign_keys = ON;")
        conn.execute("PRAGMA busy_timeout = 30000;")

        has_ecoli = conn.execute(
            "SELECT 1 FROM organisms WHERE organism_id = 'tax:511145'"
        ).fetchone()
        if has_ecoli is None:
            print("[ERR] Organisme tax:511145 belum ada. Jalankan etl/import_ecoli_core.py dulu.")
            return 1

        now = datetime.now(timezone.utc).isoformat()
        conn.execute(
            """
            INSERT OR REPLACE INTO data_sources
                (source_id, name, url, license_note, retrieved_at)
            VALUES (?, ?, ?, ?, ?)
            """,
            (
                SOURCE_ID,
                "Cytokern Textbook Structural & Interaction Baseline",
                "https://github.com/NadiWarnadi/cytokern",
                "Curated textbook organism profiles and estimated baseline drug-target affinities; intended to be upgraded with ChEMBL/BRENDA/UniProt API data.",
                now,
            ),
        )

        # 1. Kompartemen tambahan
        for comp_id, is_bounded, name_en, name_id in EXTRA_COMPARTMENTS:
            conn.execute(
                "INSERT OR REPLACE INTO compartments (compartment_id, is_membrane_bounded) VALUES (?, ?)",
                (comp_id, is_bounded),
            )
            for lang, label in (("en", name_en), ("id", name_id)):
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('compartment', ?, ?, ?, ?)
                    """,
                    (comp_id, lang, label, f"Kompartemen struktural {name_en}"),
                )

        # 2. Organisme pembanding
        for org in ORGANISMS:
            conn.execute(
                """
                INSERT OR REPLACE INTO organisms (
                    organism_id, ncbi_taxid, scientific_name, domain_class,
                    baltimore_class, has_envelope, has_outer_membrane,
                    wall_class, wall_thickness_nm, cell_volume_fl,
                    opt_temp_k, min_temp_k, max_temp_k, opt_ph, has_flagella,
                    confidence, source_id
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    org["organism_id"],
                    org["ncbi_taxid"],
                    org["scientific_name"],
                    org["domain_class"],
                    org["baltimore_class"],
                    org["has_envelope"],
                    org["has_outer_membrane"],
                    org["wall_class"],
                    org["wall_thickness_nm"],
                    org["cell_volume_fl"],
                    org["opt_temp_k"],
                    org["min_temp_k"],
                    org["max_temp_k"],
                    org["opt_ph"],
                    org["has_flagella"],
                    org["confidence"],
                    SOURCE_ID,
                ),
            )
            for comp_id, vol_frac in org["compartments"]:
                conn.execute(
                    """
                    INSERT OR REPLACE INTO organism_compartments
                        (organism_id, compartment_id, volume_fraction)
                    VALUES (?, ?, ?)
                    """,
                    (org["organism_id"], comp_id, vol_frac),
                )
            for lang in ("en", "id"):
                label, desc = org[lang]
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('organism', ?, ?, ?, ?)
                    """,
                    (org["organism_id"], lang, label, desc),
                )
            print(
                f"[ORG] {org['organism_id']:<28} | {org['domain_class']:<8} | "
                f"{org['wall_class']} ({org['wall_thickness_nm']:.1f} nm)"
            )

        # 3. Protein target kanonik
        for prot in PROTEINS:
            conn.execute(
                """
                INSERT OR REPLACE INTO proteins
                    (protein_id, ec_number, protein_role, molecular_weight_kda, source_id)
                VALUES (?, ?, ?, NULL, ?)
                """,
                (prot["protein_id"], prot["ec_number"], prot["protein_role"], SOURCE_ID),
            )
            conn.execute(
                """
                INSERT OR REPLACE INTO organism_proteins
                    (organism_id, protein_id, compartment_id, baseline_copy_count)
                VALUES (?, ?, ?, NULL)
                """,
                (prot["organism_id"], prot["protein_id"], prot["compartment_id"]),
            )
            for lang in ("en", "id"):
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('protein', ?, ?, ?, ?)
                    """,
                    (
                        prot["protein_id"],
                        lang,
                        prot[lang],
                        f"Target kanonik ({prot['organism_id']}, {prot['compartment_id']})",
                    ),
                )

        # 4. Interaksi obat/racun -> protein target
        cid_to_sid, alias_to_sid = load_substance_lookup(conn)
        inserted_ix = 0
        missing_ix = 0
        for spec in INTERACTION_SPECS:
            actor_sid = resolve_substance(spec, cid_to_sid, alias_to_sid)
            if actor_sid is None:
                print(
                    f"[WARN] Zat tidak ditemukan di DB untuk {spec['interaction_id']} "
                    f"(aliases={sorted(spec['aliases'])})"
                )
                missing_ix += 1
                continue

            conn.execute(
                """
                INSERT OR REPLACE INTO interactions (
                    interaction_id, actor_type, actor_id, target_protein_id,
                    interaction_type, ki_or_kd_mol_m3, confidence, source_id
                ) VALUES (?, 'substance', ?, ?, ?, ?, 'estimated', ?)
                """,
                (
                    spec["interaction_id"],
                    actor_sid,
                    spec["target_protein_id"],
                    spec["interaction_type"],
                    spec["ki_or_kd_mol_m3"],
                    SOURCE_ID,
                ),
            )
            print(
                f"[IX ] {spec['interaction_id']:<30} | {spec['interaction_type']:<24} | "
                f"Ki/Kd={spec['ki_or_kd_mol_m3'] * 1000.0:.2f} uM"
            )
            inserted_ix += 1

        fk_errors = conn.execute("PRAGMA foreign_key_check;").fetchall()
        if fk_errors:
            conn.rollback()
            print(f"[ERR] Pelanggaran foreign key: {fk_errors}")
            return 1

        conn.commit()
        print(
            f"\nSelesai: {len(ORGANISMS)} organisme baru, {len(PROTEINS)} protein kanonik, "
            f"{inserted_ix} interaksi ditambahkan ({missing_ix} zat dilewati)."
        )
        return 0
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())