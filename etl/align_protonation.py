# SPDX-License-Identifier: Apache-2.0
"""Selaraskan rumus/massa protonasi fisiologis dari e_coli_core.json & kurasi obat asam lemah."""

from __future__ import annotations

import json
from pathlib import Path
import re
import sqlite3
import sys

ROOT = Path(__file__).resolve().parent.parent
DB_PATH = ROOT / "data" / "cytokern.db"
MODEL_PATH = ROOT / "etl" / "raw" / "e_coli_core.json"

CID_PATTERN = re.compile(r"PubChem CID (\d+)")
FORMULA_TOKEN_PATTERN = re.compile(r"([A-Z][a-z]?)(\d*)")
ALIGN_MARKER = "Protonasi BiGG"
DRUG_MARKER = "Kurasi obat pH"

# Sama dengan pemetaan di etl/import_ecoli_core.py (lac__D tetap terpisah dari L-laktat).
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

# Kurasi muatan fisiologis pH 7.0-7.4 untuk obat asam lemah (dicocokkan via display_name lowercase).
DRUG_PH_CURATION: list[tuple[set[str], int, float, str]] = [
    ({"aspirin", "acetylsalicylic acid"}, -1, 3.5, "asam lemah pKa ~3.5; dominan anion pada pH 7.0-7.4"),
    ({"ibuprofen"}, -1, 4.5, "asam lemah pKa ~4.3-4.8; dominan anion pada pH 7.0-7.4"),
]


def split_bigg_met_id(raw_id: str) -> str:
    met_id = raw_id[2:] if raw_id.startswith("M_") else raw_id
    if "_" in met_id:
        base, comp = met_id.rsplit("_", 1)
        if base and comp:
            return base
    return met_id


def molar_mass_from_formula(formula: str | None) -> float | None:
    if not formula:
        return None
    cleaned = formula.strip()
    if not cleaned:
        return None
    tokens = FORMULA_TOKEN_PATTERN.findall(cleaned)
    if "".join(f"{el}{cnt}" for el, cnt in tokens) != cleaned:
        return None
    total_g_mol = 0.0
    for element, count_str in tokens:
        mass = ATOMIC_MASS_G_MOL.get(element)
        if mass is None:
            return None
        total_g_mol += mass * (int(count_str) if count_str else 1)
    return total_g_mol * 1e-3 if total_g_mol > 0.0 else None


def append_idempotent_note(
    conn: sqlite3.Connection,
    substance_id: str,
    marker: str,
    note: str,
) -> None:
    tag = f" | {marker}: {note}"
    for lang in ("id", "en"):
        row = conn.execute(
            """
            SELECT description FROM translations
            WHERE entity_type = 'substance' AND entity_id = ? AND lang = ?
            """,
            (substance_id, lang),
        ).fetchone()
        if row is None:
            continue
        base_desc = (row[0] or "").split(f" | {marker}:", 1)[0]
        conn.execute(
            """
            UPDATE translations
            SET description = ?
            WHERE entity_type = 'substance' AND entity_id = ? AND lang = ?
            """,
            (base_desc + tag, substance_id, lang),
        )


def main() -> int:
    if not DB_PATH.exists():
        print(f"[ERR] Database tidak ditemukan: {DB_PATH}")
        return 1
    if not MODEL_PATH.exists():
        print(f"[ERR] Cache model tidak ditemukan: {MODEL_PATH}. Jalankan etl/import_ecoli_core.py dulu.")
        return 1

    model = json.loads(MODEL_PATH.read_text(encoding="utf-8"))
    cid_specs: dict[int, tuple[str, int, str]] = {}
    inconsistent_cids: set[int] = set()

    for met in model.get("metabolites", []):
        base_id = split_bigg_met_id(met["id"])
        cid = BIGG_TO_PUBCHEM_CID.get(base_id)
        if cid is None:
            continue
        formula = (met.get("formula") or "").strip()
        charge = int(met.get("charge", 0))
        if not formula:
            continue
        if cid in cid_specs and cid_specs[cid][:2] != (formula, charge):
            inconsistent_cids.add(cid)
            print(f"[WARN] Formula/muatan BiGG tidak konsisten untuk CID {cid} ({base_id})")
            continue
        cid_specs[cid] = (formula, charge, base_id)

    for bad_cid in inconsistent_cids:
        cid_specs.pop(bad_cid, None)

    conn = sqlite3.connect(DB_PATH, timeout=30.0)
    try:
        conn.execute("PRAGMA journal_mode = WAL;")
        conn.execute("PRAGMA foreign_keys = ON;")
        conn.execute("PRAGMA busy_timeout = 30000;")

        rows = conn.execute(
            """
            SELECT s.substance_id,
                   COALESCE(t_id.display_name, t_en.display_name, s.substance_id),
                   t_en.description,
                   s.formula,
                   s.molar_mass_kg_mol,
                   s.net_charge_ph7
            FROM substances s
            JOIN translations t_en
              ON t_en.entity_type = 'substance'
             AND t_en.entity_id = s.substance_id
             AND t_en.lang = 'en'
            LEFT JOIN translations t_id
              ON t_id.entity_type = 'substance'
             AND t_id.entity_id = s.substance_id
             AND t_id.lang = 'id'
            ORDER BY s.substance_id ASC
            """
        ).fetchall()

        aligned = 0
        for sid, name, desc_en, old_formula, old_mw, old_q in rows:
            match = CID_PATTERN.search(desc_en or "")
            if not match:
                continue
            cid = int(match.group(1))
            spec = cid_specs.get(cid)
            if spec is None:
                continue
            new_formula, new_q, bigg_base = spec
            new_mw = molar_mass_from_formula(new_formula)
            if new_mw is None:
                print(f"[WARN] Tidak bisa hitung massa dari rumus BiGG '{new_formula}' ({bigg_base})")
                continue

            changed = (
                old_formula != new_formula
                or old_mw is None
                or abs(old_mw - new_mw) > 1e-6
                or old_q != new_q
            )
            if changed:
                conn.execute(
                    """
                    UPDATE substances
                    SET formula = ?,
                        molar_mass_kg_mol = ?,
                        net_charge_ph7 = ?,
                        confidence = 'curated_model'
                    WHERE substance_id = ?
                    """,
                    (new_formula, new_mw, new_q, sid),
                )
                old_mw_g = f"{old_mw * 1000.0:.4f}" if old_mw is not None else "N/A"
                append_idempotent_note(
                    conn,
                    sid,
                    ALIGN_MARKER,
                    f"{bigg_base} ({new_formula}, {new_mw * 1000.0:.4f} g/mol, q={new_q:+d}); "
                    f"PubChem awal {old_formula} ({old_mw_g} g/mol)",
                )
                print(
                    f"[UPD] {str(name):<22} | {str(old_formula):<18} -> {new_formula:<18} | "
                    f"q: {old_q:+d}->{new_q:+d} | M: {old_mw_g}->{new_mw * 1000.0:.4f} g/mol"
                )
                aligned += 1
            else:
                print(f"[OK ] {str(name):<22} | {new_formula:<18} | q={new_q:+d}")

        drug_updated = 0
        for names, target_q, target_pka, note in DRUG_PH_CURATION:
            placeholders = ",".join("?" for _ in names)
            found = conn.execute(
                f"""
                SELECT DISTINCT s.substance_id, COALESCE(t.display_name, s.substance_id), s.net_charge_ph7, s.pka
                FROM substances s
                JOIN translations t
                  ON t.entity_type = 'substance' AND t.entity_id = s.substance_id
                WHERE LOWER(t.display_name) IN ({placeholders})
                """,
                tuple(names),
            ).fetchall()
            for sid, label, old_q, old_pka in found:
                if (old_q, old_pka) != (target_q, target_pka):
                    conn.execute(
                        """
                        UPDATE substances
                        SET net_charge_ph7 = ?,
                            pka = ?,
                            confidence = 'curated_model'
                        WHERE substance_id = ?
                        """,
                        (target_q, target_pka, sid),
                    )
                    append_idempotent_note(conn, sid, DRUG_MARKER, note)
                    print(
                        f"[DRG] {str(label):<22} | q: {old_q:+d}->{target_q:+d} | "
                        f"pKa: {old_pka}->{target_pka}"
                    )
                    drug_updated += 1

        fk_errors = conn.execute("PRAGMA foreign_key_check;").fetchall()
        if fk_errors:
            conn.rollback()
            print(f"[ERR] Pelanggaran foreign key: {fk_errors}")
            return 1

        conn.commit()
        print(
            f"\nSelesai: {aligned} senyawa diselaraskan ke protonasi BiGG, "
            f"{drug_updated} obat dikurasi pH fisiologis -> {DB_PATH.relative_to(ROOT)}"
        )
        return 0
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())