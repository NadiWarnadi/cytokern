# SPDX-License-Identifier: Apache-2.0
"""Impor model metabolisme E. coli core (BiGG JSON atau SBML XML) ke SQLite lokal."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import sqlite3
import sys
import xml.etree.ElementTree as ET

import requests

ROOT = Path(__file__).resolve().parent.parent
SCHEMA_PATH = ROOT / "data" / "schema.sql"
DB_PATH = ROOT / "data" / "cytokern.db"
RAW_DIR = ROOT / "etl" / "raw"

MODEL_URLS = [
    ("json", "https://bigg.ucsd.edu/static/models/e_coli_core.json"),
    ("json", "http://bigg.ucsd.edu/static/models/e_coli_core.json"),
    ("xml", "https://bigg.ucsd.edu/static/models/e_coli_core.xml"),
    ("xml", "http://bigg.ucsd.edu/static/models/e_coli_core.xml"),
]

ORGANISM_ID = "tax:511145"
NCBI_TAXID = 511145
SOURCE_ID = "bigg_ecoli_core"

COMPARTMENT_MAP: dict[str, tuple[str, int, str, str]] = {
    "c": ("cytoplasm", 1, "Cytoplasm", "Sitoplasma"),
    "e": ("extracellular", 0, "Extracellular", "Ruang ekstraseluler"),
}

# Pemetaan BiGG base metabolite ID -> PubChem CID di data/cytokern.db.
# lac__D (D-laktat) sengaja TIDAK dipetakan ke CID 107689 (L-laktat) demi akurasi stereokimia.
BIGG_TO_PUBCHEM_CID: dict[str, int] = {
    "h2o": 962,
    "o2": 977,
    "co2": 280,
    "h": 1038,
    "na1": 923,
    "k": 813,
    "cl": 312,
    "nh4": 223,
    "glc__D": 5793,
    "pyr": 1060,
    "accoa": 444493,
    "pi": 1061,
    "atp": 5957,
    "adp": 6022,
    "amp": 6083,
    "nad": 5892,
    "nadh": 439153,
    "etoh": 702,
    "ac": 176,
    "acald": 177,
}

ATOMIC_MASS_G_MOL: dict[str, float] = {
    "H": 1.00794,
    "C": 12.0107,
    "N": 14.0067,
    "O": 15.9994,
    "P": 30.973762,
    "S": 32.065,
    "Na": 22.989769,
    "K": 39.0983,
    "Cl": 35.453,
    "Mg": 24.305,
    "Ca": 40.078,
    "Fe": 55.845,
    "Zn": 65.38,
    "Cu": 63.546,
    "Mn": 54.938045,
    "Co": 58.933195,
    "Se": 78.96,
}

CID_PATTERN = re.compile(r"PubChem CID (\d+)")
FORMULA_TOKEN_PATTERN = re.compile(r"([A-Z][a-z]?)(\d*)")
GENE_TOKEN_PATTERN = re.compile(r"\b([A-Za-z0-9_]+)\b")


def molar_mass_from_formula(formula: str | None) -> float | None:
    """Menghitung massa molar (kg/mol) dari rumus molekul datar (mis. C6H11O9P)."""
    if not formula:
        return None
    cleaned = formula.strip()
    if not cleaned:
        return None
    tokens = FORMULA_TOKEN_PATTERN.findall(cleaned)
    rebuilt = "".join(f"{el}{cnt}" for el, cnt in tokens)
    if rebuilt != cleaned:
        return None
    total_g_mol = 0.0
    for element, count_str in tokens:
        mass = ATOMIC_MASS_G_MOL.get(element)
        if mass is None:
            return None
        count = int(count_str) if count_str else 1
        total_g_mol += mass * count
    return total_g_mol * 1e-3 if total_g_mol > 0.0 else None


def split_bigg_met_id(raw_id: str) -> tuple[str, str]:
    """Pisahkan ID metabolit BiGG (mis. 'M_glc__D_c' atau 'glc__D_c') -> ('glc__D', 'c')."""
    met_id = raw_id[2:] if raw_id.startswith("M_") else raw_id
    if "_" in met_id:
        base, comp = met_id.rsplit("_", 1)
        if base and comp:
            return base, comp
    return met_id, "c"


def extract_annotation_value(annotation: dict | None, key: str) -> str | None:
    if not annotation or key not in annotation:
        return None
    raw = annotation[key]
    item = raw[0] if isinstance(raw, list) and raw else raw
    if not isinstance(item, str) or not item.strip():
        return None
    val = item.strip()
    if "/" in val:
        val = val.rsplit("/", 1)[-1]
    return val


def local_tag(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def attr_by_local(elem: ET.Element, name: str) -> str | None:
    for k, v in elem.attrib.items():
        if local_tag(k) == name:
            return v
    return None


def parse_bigg_json(path: Path) -> dict:
    raw = json.loads(path.read_text(encoding="utf-8"))
    metabolites = []
    for met in raw.get("metabolites", []):
        base_id, comp = split_bigg_met_id(met["id"])
        metabolites.append(
            {
                "raw_id": met["id"],
                "base_id": base_id,
                "compartment": met.get("compartment") or comp,
                "name": met.get("name") or base_id,
                "formula": met.get("formula"),
                "charge": int(met["charge"]) if met.get("charge") is not None else 0,
                "annotation": met.get("annotation") or {},
            }
        )

    genes = [
        {"locus_tag": g["id"], "name": g.get("name") or g["id"]}
        for g in raw.get("genes", [])
    ]

    reactions = []
    for rxn in raw.get("reactions", []):
        lb = float(rxn.get("lower_bound", 0.0))
        ub = float(rxn.get("upper_bound", 0.0))
        reactions.append(
            {
                "id": rxn["id"],
                "name": rxn.get("name") or rxn["id"],
                "metabolites": {k: float(v) for k, v in rxn.get("metabolites", {}).items()},
                "is_reversible": 1 if (lb < 0.0 and ub > 0.0) else 0,
                "gene_reaction_rule": rxn.get("gene_reaction_rule") or "",
                "annotation": rxn.get("annotation") or {},
            }
        )

    return {
        "model_id": raw.get("id", "e_coli_core"),
        "metabolites": metabolites,
        "genes": genes,
        "reactions": reactions,
    }


def parse_sbml_xml(path: Path) -> dict:
    tree = ET.parse(path)
    root = tree.getroot()

    metabolites = []
    genes = []
    reactions = []
    param_values: dict[str, float] = {}

    for elem in root.iter():
        tag = local_tag(elem.tag)
        if tag == "parameter":
            pid = attr_by_local(elem, "id")
            val = attr_by_local(elem, "value")
            if pid and val is not None:
                try:
                    param_values[pid] = float(val)
                except ValueError:
                    pass

    for elem in root.iter():
        tag = local_tag(elem.tag)
        if tag == "species":
            raw_id = attr_by_local(elem, "id") or ""
            base_id, inferred_comp = split_bigg_met_id(raw_id)
            charge_raw = attr_by_local(elem, "charge")
            metabolites.append(
                {
                    "raw_id": raw_id,
                    "base_id": base_id,
                    "compartment": attr_by_local(elem, "compartment") or inferred_comp,
                    "name": attr_by_local(elem, "name") or base_id,
                    "formula": attr_by_local(elem, "chemicalFormula"),
                    "charge": int(charge_raw) if charge_raw is not None else 0,
                    "annotation": {},
                }
            )
        elif tag == "geneProduct":
            raw_gid = attr_by_local(elem, "id") or ""
            locus = raw_gid[2:] if raw_gid.startswith("G_") else raw_gid
            genes.append({"locus_tag": locus, "name": attr_by_local(elem, "label") or locus})
        elif tag == "reaction":
            raw_rid = attr_by_local(elem, "id") or ""
            rid = raw_rid[2:] if raw_rid.startswith("R_") else raw_rid
            stoich: dict[str, float] = {}
            for child in elem:
                ctag = local_tag(child.tag)
                if ctag in ("listOfReactants", "listOfProducts"):
                    sign = -1.0 if ctag == "listOfReactants" else 1.0
                    for sref in child:
                        if local_tag(sref.tag) != "speciesReference":
                            continue
                        sp = attr_by_local(sref, "species")
                        if not sp:
                            continue
                        coeff = float(attr_by_local(sref, "stoichiometry") or "1.0")
                        stoich[sp] = stoich.get(sp, 0.0) + sign * coeff

            lb_id = attr_by_local(elem, "lowerFluxBound")
            ub_id = attr_by_local(elem, "upperFluxBound")
            if lb_id in param_values and ub_id in param_values:
                is_rev = 1 if (param_values[lb_id] < 0.0 and param_values[ub_id] > 0.0) else 0
            else:
                is_rev = 1 if attr_by_local(elem, "reversible") == "true" else 0

            reactions.append(
                {
                    "id": rid,
                    "name": attr_by_local(elem, "name") or rid,
                    "metabolites": stoich,
                    "is_reversible": is_rev,
                    "gene_reaction_rule": "",
                    "annotation": {},
                }
            )

    return {
        "model_id": "e_coli_core",
        "metabolites": metabolites,
        "genes": genes,
        "reactions": reactions,
    }


def obtain_model_file(explicit_file: Path | None, refresh: bool) -> Path:
    if explicit_file is not None:
        if not explicit_file.exists():
            raise FileNotFoundError(f"File model tidak ditemukan: {explicit_file}")
        return explicit_file

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("json", "xml"):
        cached = RAW_DIR / f"e_coli_core.{ext}"
        if cached.exists() and not refresh:
            print(f"[CACHE] Membaca {cached.relative_to(ROOT)}")
            return cached

    session = requests.Session()
    session.headers.update({"User-Agent": "cytokern-etl/0.1 (https://github.com/NadiWarnadi/cytokern)"})
    errors: list[str] = []
    for ext, url in MODEL_URLS:
        try:
            print(f"[FETCH] Mencoba {url} ...")
            resp = session.get(url, timeout=60)
            resp.raise_for_status()
            target = RAW_DIR / f"e_coli_core.{ext}"
            target.write_bytes(resp.content)
            print(f"[SAVE] Disimpan ke {target.relative_to(ROOT)} ({len(resp.content)} bytes)")
            return target
        except requests.RequestException as exc:
            errors.append(f"{url} -> {exc}")

    detail = "\n  ".join(errors)
    raise RuntimeError(
        "Gagal mengunduh model e_coli_core secara otomatis.\n"
        f"  {detail}\n"
        "Unduh manual file `e_coli_core.json` atau `e_coli_core.xml` dari situs BiGG Models "
        "(bigg.ucsd.edu), simpan ke `etl/raw/`, lalu jalankan ulang dengan `--file`."
    )


def load_existing_pubchem_map(conn: sqlite3.Connection) -> tuple[dict[int, str], set[str]]:
    cid_to_id: dict[int, str] = {}
    existing_ids = {row[0] for row in conn.execute("SELECT substance_id FROM substances")}
    rows = conn.execute(
        """
        SELECT entity_id, description
        FROM translations
        WHERE entity_type = 'substance' AND lang = 'en'
        """
    ).fetchall()
    for substance_id, desc in rows:
        match = CID_PATTERN.search(desc or "")
        if match:
            cid_to_id[int(match.group(1))] = substance_id
    return cid_to_id, existing_ids


def resolve_substance_id(
    met: dict,
    cid_to_pubchem_id: dict[int, str],
    existing_ids: set[str],
) -> tuple[str, bool]:
    """Mengembalikan (substance_id, is_existing_pubchem_match)."""
    base_id = met["base_id"]
    cid = BIGG_TO_PUBCHEM_CID.get(base_id)
    if cid is not None and cid in cid_to_pubchem_id:
        return cid_to_pubchem_id[cid], True

    inchikey = extract_annotation_value(met["annotation"], "inchi_key")
    if inchikey and inchikey in existing_ids:
        return inchikey, True

    chebi = extract_annotation_value(met["annotation"], "chebi")
    if chebi:
        digits = re.sub(r"\D+", "", chebi)
        if digits:
            return f"chebi:{digits}", False

    if inchikey:
        return inchikey, False

    return f"bigg:{base_id}", False


def import_model(model: dict) -> None:
    DB_PATH.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(DB_PATH, timeout=30.0)
    try:
        conn.execute("PRAGMA journal_mode = WAL;")
        conn.execute("PRAGMA foreign_keys = ON;")
        conn.execute("PRAGMA busy_timeout = 30000;")
        conn.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))

        now = datetime.now(timezone.utc).isoformat()
        conn.execute(
            """
            INSERT OR REPLACE INTO data_sources
                (source_id, name, url, license_note, retrieved_at)
            VALUES (?, ?, ?, ?, ?)
            """,
            (
                SOURCE_ID,
                "BiGG Models — e_coli_core",
                "https://bigg.ucsd.edu/models/e_coli_core",
                "Academic open metabolic reconstruction (Orth et al., 2010); verify BiGG licensing terms before redistribution.",
                now,
            ),
        )

        # 1. Kompartemen
        for comp_id, is_bounded, name_en, name_id in COMPARTMENT_MAP.values():
            conn.execute(
                """
                INSERT OR REPLACE INTO compartments (compartment_id, is_membrane_bounded)
                VALUES (?, ?)
                """,
                (comp_id, is_bounded),
            )
            for lang, label in (("en", name_en), ("id", name_id)):
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('compartment', ?, ?, ?, ?)
                    """,
                    (comp_id, lang, label, f"Kompartemen model {model['model_id']}"),
                )

        # 2. Organisme E. coli MG1655 (Gram-negatif, dinding peptidoglikan tipis + membran luar)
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
                ORGANISM_ID,
                NCBI_TAXID,
                "Escherichia coli str. K-12 substr. MG1655",
                "bacteria",
                None,
                0,
                1,
                "peptidoglycan_thin",
                4.0,     # representatif Gram-negatif (~2-7 nm)
                1.0,     # representatif volume sel E. coli (~0.7-1.5 fL)
                310.15,  # 37 C
                281.15,  # 8 C
                321.15,  # 48 C
                7.0,
                1,
                "curated_model",
                SOURCE_ID,
            ),
        )
        conn.execute(
            """
            INSERT OR REPLACE INTO organism_compartments
                (organism_id, compartment_id, volume_fraction)
            VALUES (?, 'cytoplasm', 0.80)
            """,
            (ORGANISM_ID,),
        )
        for lang, label, desc in (
            ("en", "E. coli K-12 MG1655 (core)", "Gram-negative model bacterium (core metabolism)"),
            ("id", "E. coli K-12 MG1655 (inti)", "Bakteri model Gram-negatif (metabolisme inti)"),
        ):
            conn.execute(
                """
                INSERT OR REPLACE INTO translations
                    (entity_type, entity_id, lang, display_name, description)
                VALUES ('organism', ?, ?, ?, ?)
                """,
                (ORGANISM_ID, lang, label, desc),
            )

        # 3. Metabolit / Senyawa (jembatani ke PubChem yang sudah ada)
        cid_to_pubchem_id, existing_ids = load_existing_pubchem_map(conn)
        raw_met_to_sid: dict[str, tuple[str, str]] = {}
        matched_count = 0
        added_substances = 0
        seen_new_sids: set[str] = set()

        for met in model["metabolites"]:
            sid, is_existing = resolve_substance_id(met, cid_to_pubchem_id, existing_ids)
            raw_comp = met["compartment"]
            comp_id = COMPARTMENT_MAP[raw_comp][0] if raw_comp in COMPARTMENT_MAP else raw_comp
            raw_met_to_sid[met["raw_id"]] = (sid, comp_id)

            if comp_id not in {v[0] for v in COMPARTMENT_MAP.values()}:
                conn.execute(
                    "INSERT OR IGNORE INTO compartments (compartment_id, is_membrane_bounded) VALUES (?, 1)",
                    (comp_id,),
                )

            if is_existing:
                matched_count += 1
                continue

            if sid in seen_new_sids or sid in existing_ids:
                continue

            seen_new_sids.add(sid)
            formula = met.get("formula")
            mw_kg_mol = molar_mass_from_formula(formula)
            conn.execute(
                """
                INSERT OR REPLACE INTO substances (
                    substance_id, formula, smiles, molar_mass_kg_mol, xlogp,
                    net_charge_ph7, pka, osmotic_factor, solubility_mol_m3,
                    confidence, source_id
                ) VALUES (?, ?, NULL, ?, NULL, ?, NULL, 1.0, NULL, 'curated_model', ?)
                """,
                (sid, formula, mw_kg_mol, met["charge"], SOURCE_ID),
            )
            mass_note = "massa molar dihitung dari rumus" if mw_kg_mol is not None else "massa molar belum tersedia"
            for lang in ("en", "id"):
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('substance', ?, ?, ?, ?)
                    """,
                    (sid, lang, met["name"], f"BiGG {met['base_id']} ({mass_note})"),
                )
            added_substances += 1

        # 4. Reaksi, protein katalis/transporter, & partisipan
        known_genes = {g["locus_tag"] for g in model["genes"]}
        gene_primary_protein: dict[str, str] = {}
        imported_rxns = 0
        skipped_pseudo = 0
        skipped_open = 0

        for rxn in model["reactions"]:
            rxn_id = rxn["id"]
            if rxn_id.upper().startswith(("EX_", "BIOMASS_")):
                skipped_pseudo += 1
                continue

            grouped: dict[tuple[str, str, str], float] = {}
            missing_met = False
            for met_raw_id, coeff in rxn["metabolites"].items():
                if coeff == 0.0:
                    continue
                mapped = raw_met_to_sid.get(met_raw_id)
                if mapped is None:
                    missing_met = True
                    break
                sid, comp_id = mapped
                role = "substrate" if coeff < 0.0 else "product"
                key = (sid, comp_id, role)
                grouped[key] = grouped.get(key, 0.0) + abs(coeff)

            if missing_met:
                skipped_open += 1
                continue

            has_sub = any(role == "substrate" for _, _, role in grouped)
            has_prod = any(role == "product" for _, _, role in grouped)
            if not (has_sub and has_prod):
                skipped_open += 1
                continue

            distinct_comps = {comp_id for _, comp_id, _ in grouped}
            protein_role = "transporter" if len(distinct_comps) > 1 else "enzyme"
            protein_id = f"bigg_ecoli_core_cat:{rxn_id}"
            ec_number = extract_annotation_value(rxn["annotation"], "ec-code")

            conn.execute(
                """
                INSERT OR REPLACE INTO proteins
                    (protein_id, ec_number, protein_role, molecular_weight_kda, source_id)
                VALUES (?, ?, ?, NULL, ?)
                """,
                (protein_id, ec_number, protein_role, SOURCE_ID),
            )
            conn.execute(
                """
                INSERT OR REPLACE INTO organism_proteins
                    (organism_id, protein_id, compartment_id, baseline_copy_count)
                VALUES (?, ?, 'cytoplasm', NULL)
                """,
                (ORGANISM_ID, protein_id),
            )
            for lang in ("en", "id"):
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('protein', ?, ?, ?, ?)
                    """,
                    (
                        protein_id,
                        lang,
                        f"{rxn['name']} ({protein_role})",
                        f"Katalis/transporter kanonik reaksi BiGG {rxn_id}",
                    ),
                )

            for token in GENE_TOKEN_PATTERN.findall(rxn["gene_reaction_rule"]):
                if token in known_genes and token not in gene_primary_protein:
                    gene_primary_protein[token] = protein_id

            conn.execute(
                """
                INSERT OR REPLACE INTO reactions (
                    reaction_id, catalyst_protein_id, is_reversible,
                    delta_g0_j_mol, km_mol_m3, kcat_s_inv,
                    opt_temp_k, opt_ph, confidence, source_id
                ) VALUES (?, ?, ?, NULL, NULL, NULL, 310.15, 7.0, 'curated_model', ?)
                """,
                (f"bigg:{rxn_id}", protein_id, rxn["is_reversible"], SOURCE_ID),
            )
            for lang in ("en", "id"):
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('reaction', ?, ?, ?, ?)
                    """,
                    (f"bigg:{rxn_id}", lang, rxn["name"], f"Reaksi stoikiometri BiGG {rxn_id}"),
                )

            conn.execute(
                "DELETE FROM reaction_participants WHERE reaction_id = ?",
                (f"bigg:{rxn_id}",),
            )
            for (sid, comp_id, role), coeff in grouped.items():
                conn.execute(
                    """
                    INSERT INTO reaction_participants
                        (reaction_id, substance_id, compartment_id, role, stoich_coeff)
                    VALUES (?, ?, ?, ?, ?)
                    """,
                    (f"bigg:{rxn_id}", sid, comp_id, role, coeff),
                )

            imported_rxns += 1

        # 5. Gen (locus_tag)
        for gene in model["genes"]:
            locus = gene["locus_tag"]
            gene_id = f"{ORGANISM_ID}:{locus}"
            conn.execute(
                """
                INSERT OR REPLACE INTO genes (
                    gene_id, organism_id, locus_tag, replicon_type,
                    operon_id, protein_id, baseline_expression, is_essential, source_id
                ) VALUES (?, ?, ?, 'chromosome', NULL, ?, 1.0, 0, ?)
                """,
                (gene_id, ORGANISM_ID, locus, gene_primary_protein.get(locus), SOURCE_ID),
            )
            for lang in ("en", "id"):
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('gene', ?, ?, ?, ?)
                    """,
                    (gene_id, lang, gene["name"], f"Gen E. coli MG1655 ({locus})"),
                )

        fk_errors = conn.execute("PRAGMA foreign_key_check;").fetchall()
        if fk_errors:
            conn.rollback()
            raise RuntimeError(f"Pelanggaran foreign key terdeteksi: {fk_errors}")

        conn.commit()
        print("\n=== Ringkasan Impor e_coli_core ===")
        print(f"Organisme               : {ORGANISM_ID} (E. coli K-12 MG1655)")
        print(f"Metabolit -> PubChem    : {matched_count} entri terhubung ke InChIKey yang ada")
        print(f"Senyawa baru ditambah   : {added_substances}")
        print(f"Reaksi diimpor          : {imported_rxns}")
        print(f"Reaksi pseudo dilewati  : {skipped_pseudo} (EX_* / BIOMASS_*)")
        print(f"Reaksi terbuka dilewati : {skipped_open}")
        print(f"Gen diimpor             : {len(model['genes'])}")
        print("Catatan: kolom km_mol_m3, kcat_s_inv, dan delta_g0_j_mol bernilai NULL karena BiGG bersifat stoikiometri (FBA).")
    finally:
        conn.close()


def main() -> int:
    parser = argparse.ArgumentParser(description="Impor model e_coli_core ke SQLite Cytokern.")
    parser.add_argument("--file", type=Path, default=None, help="Path manual ke e_coli_core.json atau .xml")
    parser.add_argument("--refresh", action="store_true", help="Unduh ulang walau file cache sudah ada")
    args = parser.parse_args()

    try:
        model_path = obtain_model_file(args.file, args.refresh)
        if model_path.suffix.lower() == ".xml":
            model = parse_sbml_xml(model_path)
        else:
            model = parse_bigg_json(model_path)
        import_model(model)
        return 0
    except Exception as exc:
        print(f"[ERR] {exc}")
        return 1


if __name__ == "__main__":
    sys.exit(main())