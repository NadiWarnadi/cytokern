# SPDX-License-Identifier: Apache-2.0
"""Tarik 24 senyawa seed dari PubChem PUG-REST, normalisasi ke SI, lalu simpan ke SQLite."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import sqlite3
import sys
import time
from urllib.parse import quote

import requests

BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
ROOT = Path(__file__).resolve().parent.parent
SCHEMA_PATH = ROOT / "data" / "schema.sql"
DB_PATH = ROOT / "data" / "cytokern.db"
CACHE_PATH = ROOT / "etl" / "raw" / "pubchem_substances.json"

# (query_pubchem, nama_en, nama_id, peran_singkat)
SUBSTANCES: list[tuple[str, str, str, str]] = [
    # Pelarut, gas, & ion (8)
    ("water", "Water", "Air", "Pelarut utama dan dasar osmolaritas"),
    ("oxygen", "Oxygen", "Oksigen", "Aseptor elektron respirasi aerob"),
    ("carbon dioxide", "Carbon dioxide", "Karbon dioksida", "Produk respirasi dan pengatur pH"),
    ("hydron", "Hydrogen ion", "Ion hidrogen", "Penentu pH lokal"),
    ("sodium ion", "Sodium ion", "Ion natrium", "Ion osmotik dan gradien membran"),
    ("potassium ion", "Potassium ion", "Ion kalium", "Ion intraseluler utama"),
    ("chloride", "Chloride ion", "Ion klorida", "Anion osmotik utama"),
    ("ammonium", "Ammonium ion", "Ion amonium", "Sumber nitrogen terlarut"),
    # Sumber karbon & energi (4)
    ("D-glucose", "D-Glucose", "D-Glukosa", "Substrat utama glikolisis"),
    ("pyruvic acid", "Pyruvic acid", "Asam piruvat", "Antara kunci glikolisis dan respirasi"),
    ("acetyl-CoA", "Acetyl-CoA", "Asetil-KoA", "Penghubung metabolisme ke siklus asam sitrat"),
    ("phosphate", "Inorganic phosphate", "Fosfat anorganik", "Kofaktor fosforilasi ATP"),
    # Kofaktor energi & redoks (5)
    ("adenosine triphosphate", "ATP", "ATP", "Pembawa energi utama sel"),
    ("adenosine diphosphate", "ADP", "ADP", "Hasil hidrolisis ATP"),
    ("adenosine monophosphate", "AMP", "AMP", "Penanda status energi rendah"),
    ("NAD+", "NAD+", "NAD+", "Kofaktor redoks bentuk teroksidasi"),
    ("NADH", "NADH", "NADH", "Kofaktor redoks bentuk tereduksi"),
    # Produk limbah & fermentasi (4)
    ("L-lactic acid", "L-Lactic acid", "Asam laktat", "Produk fermentasi asam laktat"),
    ("ethanol", "Ethanol", "Etanol", "Produk fermentasi alkohol"),
    ("acetic acid", "Acetic acid", "Asam asetat", "Asam organik limbah metabolisme"),
    ("acetaldehyde", "Acetaldehyde", "Asetaldehida", "Zat antara toksik fermentasi etanol"),
    # Stresor / senyawa uji (3)
    ("ampicillin", "Ampicillin", "Ampisilin", "Antibiotik beta-laktam target dinding peptidoglikan"),
    ("chloramphenicol", "Chloramphenicol", "Kloramfenikol", "Inhibitor sintesis protein"),
    ("sodium chloride", "Sodium chloride", "Natrium klorida", "Garam uji tekanan osmotik"),
]

PROPERTIES = ",".join([
    "MolecularFormula",
    "MolecularWeight",
    "SMILES",
    "ConnectivitySMILES",
    "InChIKey",
    "XLogP",
    "Charge",
])


def respect_throttle(response: requests.Response) -> None:
    """Kurangi kecepatan bila PubChem memberi sinyal beban tinggi."""
    control = response.headers.get("X-Throttling-Control", "")
    if "Red" in control:
        time.sleep(2.0)
    elif "Yellow" in control:
        time.sleep(0.6)
    else:
        time.sleep(0.25)


def fetch_from_pubchem() -> dict:
    session = requests.Session()
    session.headers.update({"User-Agent": "cytokern-etl/0.1 (https://github.com/NadiWarnadi/cytokern)"})

    query_to_cid: dict[str, int | None] = {}
    for query, *_ in SUBSTANCES:
        url = f"{BASE_URL}/compound/name/{quote(query, safe='')}/cids/JSON"
        resp = session.get(url, timeout=30)
        if resp.status_code == 404:
            print(f"[WARN] Tidak ditemukan di PubChem: {query}")
            query_to_cid[query] = None
        else:
            resp.raise_for_status()
            cids = resp.json().get("IdentifierList", {}).get("CID", [])
            query_to_cid[query] = int(cids[0]) if cids else None
        respect_throttle(resp)

    valid_cids = sorted({cid for cid in query_to_cid.values() if cid is not None})
    cid_to_props: dict[str, dict] = {}
    if valid_cids:
        cid_csv = ",".join(str(cid) for cid in valid_cids)
        url = f"{BASE_URL}/compound/cid/{cid_csv}/property/{PROPERTIES}/JSON"
        resp = session.get(url, timeout=30)
        resp.raise_for_status()
        for row in resp.json().get("PropertyTable", {}).get("Properties", []):
            cid_to_props[str(row["CID"])] = row
        respect_throttle(resp)

    payload = {
        "retrieved_at": datetime.now(timezone.utc).isoformat(),
        "query_to_cid": query_to_cid,
        "properties_by_cid": cid_to_props,
    }
    CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
    CACHE_PATH.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return payload


def load_payload(refresh: bool) -> dict:
    if CACHE_PATH.exists() and not refresh:
        print(f"[CACHE] Membaca {CACHE_PATH.relative_to(ROOT)}")
        return json.loads(CACHE_PATH.read_text(encoding="utf-8"))
    print("[FETCH] Mengunduh data dari PubChem PUG-REST...")
    return fetch_from_pubchem()


def write_to_sqlite(payload: dict) -> tuple[int, list[str]]:
    DB_PATH.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(DB_PATH, timeout=30.0)
    try:
        conn.execute("PRAGMA journal_mode = WAL;")
        conn.execute("PRAGMA foreign_keys = ON;")
        conn.execute("PRAGMA busy_timeout = 30000;")
        conn.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))

        conn.execute(
            """
            INSERT OR REPLACE INTO data_sources
                (source_id, name, url, license_note, retrieved_at)
            VALUES (?, ?, ?, ?, ?)
            """,
            (
                "pubchem",
                "PubChem (PUG-REST API)",
                "https://pubchem.ncbi.nlm.nih.gov/",
                "NCBI / NLM public chemical data; cite PubChem CID records and verify downstream terms before redistribution.",
                payload["retrieved_at"],
            ),
        )

        query_to_cid: dict[str, int | None] = payload["query_to_cid"]
        props_by_cid: dict[str, dict] = payload["properties_by_cid"]
        inserted = 0
        unresolved: list[str] = []

        for query, name_en, name_id, role_note in SUBSTANCES:
            cid = query_to_cid.get(query)
            prop = props_by_cid.get(str(cid)) if cid is not None else None
            if not prop or not prop.get("InChIKey"):
                unresolved.append(query)
                continue

            inchikey = prop["InChIKey"]
            mw_raw = prop.get("MolecularWeight")
            molar_mass_kg_mol = float(mw_raw) * 1e-3 if mw_raw is not None else None
            smiles = prop.get("SMILES") or prop.get("ConnectivitySMILES")
            xlogp = float(prop["XLogP"]) if prop.get("XLogP") is not None else None
            charge = int(prop.get("Charge", 0))

            conn.execute(
                """
                INSERT OR REPLACE INTO substances (
                    substance_id, formula, smiles, molar_mass_kg_mol, xlogp,
                    net_charge_ph7, pka, osmotic_factor, solubility_mol_m3,
                    confidence, source_id
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (
                    inchikey,
                    prop.get("MolecularFormula"),
                    smiles,
                    molar_mass_kg_mol,
                    xlogp,
                    charge,   # formal charge PubChem; koreksi pH 7 dilakukan di tahap ChEBI/kurasi
                    None,     # pKa belum tersedia di endpoint /property/ PUG-REST
                    1.0,      # default sebelum faktor disosiasi elektrolit dikurasi
                    None,     # kelarutan belum tersedia di endpoint /property/ PUG-REST
                    "curated_model",
                    "pubchem",
                ),
            )

            for lang, display_name in (("en", name_en), ("id", name_id)):
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('substance', ?, ?, ?, ?)
                    """,
                    (inchikey, lang, display_name, f"{role_note} (PubChem CID {cid})"),
                )

            print(
                f"[OK] {query:<24} | CID {cid:<9} | {prop.get('MolecularFormula', '-'):<14} | "
                f"{molar_mass_kg_mol:.5f} kg/mol | XLogP={xlogp} | q={charge:+d}"
            )
            inserted += 1

        conn.commit()
        return inserted, unresolved
    finally:
        conn.close()


def main() -> None:
    refresh = "--refresh" in sys.argv[1:]
    payload = load_payload(refresh=refresh)
    inserted, unresolved = write_to_sqlite(payload)
    print(f"\nSelesai: {inserted}/{len(SUBSTANCES)} senyawa tersimpan ke {DB_PATH.relative_to(ROOT)}")
    if unresolved:
        print("Belum teresolusi (cek nama query):", ", ".join(unresolved))
    print("Catatan: kolom pka, solubility_mol_m3, dan net_charge_ph7 fisiologis akan dilengkapi dari ChEBI/kurasi tahap berikutnya.")


if __name__ == "__main__":
    main()