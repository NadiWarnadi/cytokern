# SPDX-License-Identifier: Apache-2.0
"""Tambahkan senyawa, obat, vitamin, atau ion/unsur ke data/cytokern.db dari PubChem PUG-REST."""

from __future__ import annotations

import argparse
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
CACHE_PATH = ROOT / "etl" / "raw" / "pubchem_custom_cache.json"

PROPERTIES = ",".join([
    "Title",
    "MolecularFormula",
    "MolecularWeight",
    "SMILES",
    "ConnectivitySMILES",
    "InChIKey",
    "XLogP",
    "Charge",
])

# Daftar preset memakai nama (bukan CID hardcoded) agar selalu diverifikasi langsung ke PubChem.
PRESETS: dict[str, list[str]] = {
    "elements": [
        "calcium ion",
        "magnesium ion",
        "iron(2+)",
        "iron(3+)",
        "zinc(2+)",
        "copper(2+)",
        "manganese(2+)",
        "cobalt(2+)",
        "sulfate",
        "bicarbonate",
        "nitrate",
        "iodide",
        "fluoride",
        "molybdate",
        "selenite",
        "boric acid",
    ],
    "lab_compounds": [
        "caffeine",
        "acetaminophen",
        "aspirin",
        "ibuprofen",
        "penicillin G",
        "amoxicillin",
        "tetracycline",
        "rifampicin",
        "ascorbic acid",
        "urea",
        "hydrogen peroxide",
        "sodium cyanide",
        "glucose-6-phosphate",
    ],
}


def respect_throttle(response: requests.Response) -> None:
    """Kurangi kecepatan bila PubChem memberi sinyal beban tinggi."""
    control = response.headers.get("X-Throttling-Control", "")
    if "Red" in control:
        time.sleep(2.0)
    elif "Yellow" in control:
        time.sleep(0.6)
    else:
        time.sleep(0.25)


def load_cache() -> dict:
    if CACHE_PATH.exists():
        data = json.loads(CACHE_PATH.read_text(encoding="utf-8"))
        if "by_query" in data and "by_cid" in data:
            return data
    return {"by_query": {}, "by_cid": {}}


def save_cache(cache: dict) -> None:
    CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
    CACHE_PATH.write_text(
        json.dumps(cache, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )


def resolve_cids(
    session: requests.Session,
    queries: list[str],
    explicit_cids: list[int],
    cache: dict,
    refresh: bool,
) -> tuple[list[tuple[str, int]], list[str]]:
    resolved: list[tuple[str, int]] = []
    unresolved: list[str] = []

    for query in queries:
        key = query.strip().lower()
        if not key:
            continue
        cached = cache["by_query"].get(key)
        if cached is not None and not refresh:
            resolved.append((query.strip(), int(cached["cid"])))
            continue

        url = f"{BASE_URL}/compound/name/{quote(query.strip(), safe='')}/cids/JSON"
        resp = session.get(url, timeout=30)
        if resp.status_code == 404:
            print(f"[WARN] Tidak ditemukan di PubChem: {query}")
            unresolved.append(query)
        else:
            resp.raise_for_status()
            cids = resp.json().get("IdentifierList", {}).get("CID", [])
            if not cids:
                print(f"[WARN] Tidak ada CID untuk: {query}")
                unresolved.append(query)
            else:
                cid = int(cids[0])
                cache["by_query"][key] = {
                    "cid": cid,
                    "retrieved_at": datetime.now(timezone.utc).isoformat(),
                }
                resolved.append((query.strip(), cid))
        respect_throttle(resp)

    for cid in explicit_cids:
        resolved.append((f"CID {cid}", int(cid)))

    return resolved, unresolved


def fetch_properties(
    session: requests.Session,
    cids: list[int],
    cache: dict,
    refresh: bool,
) -> dict[str, dict]:
    needed = sorted({cid for cid in cids if refresh or str(cid) not in cache["by_cid"]})
    chunk_size = 50
    for i in range(0, len(needed), chunk_size):
        chunk = needed[i : i + chunk_size]
        cid_csv = ",".join(str(c) for c in chunk)
        url = f"{BASE_URL}/compound/cid/{cid_csv}/property/{PROPERTIES}/JSON"
        resp = session.get(url, timeout=30)
        if resp.status_code == 404:
            print(f"[WARN] Properti tidak ditemukan untuk batch CID: {cid_csv}")
        else:
            resp.raise_for_status()
            for row in resp.json().get("PropertyTable", {}).get("Properties", []):
                cache["by_cid"][str(row["CID"])] = row
        respect_throttle(resp)
    return cache["by_cid"]


def upsert_substances(
    resolved: list[tuple[str, int]],
    props_by_cid: dict[str, dict],
    force: bool,
) -> tuple[int, int, list[str]]:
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
            INSERT OR IGNORE INTO data_sources
                (source_id, name, url, license_note, retrieved_at)
            VALUES (?, ?, ?, ?, ?)
            """,
            (
                "pubchem",
                "PubChem (PUG-REST API)",
                "https://pubchem.ncbi.nlm.nih.gov/",
                "NCBI / NLM public chemical data; cite PubChem CID records and verify downstream terms before redistribution.",
                now,
            ),
        )

        inserted = 0
        skipped = 0
        failed: list[str] = []
        seen_cids: set[int] = set()

        for label, cid in resolved:
            if cid in seen_cids:
                continue
            seen_cids.add(cid)

            prop = props_by_cid.get(str(cid))
            inchikey = prop.get("InChIKey") if prop else None
            if not prop or not inchikey:
                print(f"[WARN] Properti/InChIKey tidak lengkap untuk {label} (CID {cid})")
                failed.append(label)
                continue

            exists = conn.execute(
                "SELECT 1 FROM substances WHERE substance_id = ?",
                (inchikey,),
            ).fetchone()
            display_name = prop.get("Title") or label

            if exists and not force:
                print(f"[SKIP] {display_name:<26} | CID {cid:<9} | sudah ada di DB ({inchikey})")
                skipped += 1
                continue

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
                    charge,
                    None,
                    1.0,
                    None,
                    "estimated",
                    "pubchem",
                ),
            )

            desc_en = (
                f"Added on-demand from PubChem (PubChem CID {cid}); "
                "charge is raw formal charge pending physiological pH curation"
            )
            desc_id = (
                f"Ditambahkan on-demand dari PubChem (PubChem CID {cid}); "
                "muatan memakai muatan formal awal, belum dikurasi pH fisiologis"
            )
            for lang, desc in (("en", desc_en), ("id", desc_id)):
                conn.execute(
                    """
                    INSERT OR REPLACE INTO translations
                        (entity_type, entity_id, lang, display_name, description)
                    VALUES ('substance', ?, ?, ?, ?)
                    """,
                    (inchikey, lang, display_name, desc),
                )

            mass_str = f"{molar_mass_kg_mol:.5f} kg/mol" if molar_mass_kg_mol is not None else "N/A"
            tag = "UPD " if exists else "ADD "
            print(
                f"[{tag}] {display_name:<26} | CID {cid:<9} | "
                f"{str(prop.get('MolecularFormula') or '-'):<14} | {mass_str} | "
                f"XLogP={xlogp} | q={charge:+d}"
            )
            inserted += 1

        fk_errors = conn.execute("PRAGMA foreign_key_check;").fetchall()
        if fk_errors:
            conn.rollback()
            raise RuntimeError(f"Pelanggaran foreign key terdeteksi: {fk_errors}")

        conn.commit()
        return inserted, skipped, failed
    finally:
        conn.close()


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="replace")

    parser = argparse.ArgumentParser(
        description="Tambah zat kimia/obat/ion dari PubChem ke data/cytokern.db."
    )
    parser.add_argument(
        "names",
        nargs="*",
        help="Nama senyawa dalam Bahasa Inggris (mis. caffeine aspirin 'calcium ion')",
    )
    parser.add_argument(
        "--cid",
        type=int,
        nargs="+",
        default=[],
        help="PubChem CID langsung (mis. --cid 2519 2244)",
    )
    parser.add_argument(
        "--preset",
        choices=sorted(PRESETS.keys()),
        action="append",
        default=[],
        help="Muat daftar preset standar (elements, lab_compounds)",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Timpa baris yang sudah ada di SQLite (hati-hati: dapat mereset hasil kurasi pH/osmotik)",
    )
    parser.add_argument(
        "--refresh",
        action="store_true",
        help="Abaikan cache lokal etl/raw/pubchem_custom_cache.json dan unduh ulang",
    )
    args = parser.parse_args()

    queries: list[str] = []
    for preset_name in args.preset:
        queries.extend(PRESETS[preset_name])
    queries.extend(args.names)

    if not queries and not args.cid:
        parser.error("Berikan minimal satu nama senyawa, --cid, atau --preset.")

    cache = load_cache()
    session = requests.Session()
    session.headers.update(
        {"User-Agent": "cytokern-etl/0.1 (https://github.com/NadiWarnadi/cytokern)"}
    )

    try:
        resolved, unresolved = resolve_cids(
            session=session,
            queries=queries,
            explicit_cids=args.cid,
            cache=cache,
            refresh=args.refresh,
        )
        props_by_cid = fetch_properties(
            session=session,
            cids=[cid for _, cid in resolved],
            cache=cache,
            refresh=args.refresh,
        )
        save_cache(cache)

        inserted, skipped, failed = upsert_substances(
            resolved=resolved,
            props_by_cid=props_by_cid,
            force=args.force,
        )
    except Exception as exc:
        print(f"[ERR] {exc}")
        return 1

    print(
        f"\nSelesai: {inserted} ditambah/diperbarui, {skipped} dilewati (sudah ada), "
        f"{len(unresolved) + len(failed)} gagal -> {DB_PATH.relative_to(ROOT)}"
    )
    if unresolved or failed:
        print("Perlu dicek ulang:", ", ".join(unresolved + failed))
    print(
        "Catatan: zat baru bersifat pasif (difusi, permeabilitas, osmosis) hingga "
        "ditautkan ke tabel `interactions` atau `reactions`."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())