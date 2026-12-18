# SPDX-License-Identifier: Apache-2.0
"""Kurasi sifat fisiologis pH 7.0-7.4 (muatan, pKa, faktor osmotik) pada 24 senyawa awal."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import re
import sqlite3
import sys

ROOT = Path(__file__).resolve().parent.parent
DB_PATH = ROOT / "data" / "cytokern.db"
CID_PATTERN = re.compile(r"PubChem CID (\d+)")
CURATION_MARKER = "Kurasi pH fisiologis"

# Mapping: pubchem_cid -> (net_charge_ph7, pka_primer, osmotic_factor, confidence, catatan)
# Sumber referensi umum: konstanta disosiasi asam-basa standar & keadaan protonasi pada pH 7.0-7.4.
PHYSIOLOGICAL_CURATION: dict[int, tuple[int, float | None, float, str, str]] = {
    962: (0, None, 1.0, "curated_model", "pelarut netral"),
    977: (0, None, 1.0, "curated_model", "gas nonpolar kecil; permeabilitas membran riil tinggi"),
    280: (0, 6.35, 1.0, "curated_model", "pKa1 efektif CO2/H2CO3 -> HCO3-; permeabilitas membran tinggi"),
    1038: (1, None, 1.0, "curated_model", "proton bebas; difusi riil cepat (mekanisme Grotthuss)"),
    923: (1, None, 1.0, "curated_model", "kation monovalen; tertahan membran lipid tanpa kanal"),
    813: (1, None, 1.0, "curated_model", "kation monovalen; tertahan membran lipid tanpa kanal"),
    312: (-1, None, 1.0, "curated_model", "anion monovalen; tertahan membran lipid tanpa kanal"),
    223: (1, 9.25, 1.0, "curated_model", "dominan NH4+ pada pH 7.0-7.4"),
    5793: (0, None, 1.0, "curated_model", "gula netral pada pH fisiologis"),
    1060: (-1, 2.49, 1.0, "curated_model", "dominan anion piruvat pada pH 7.0-7.4"),
    444493: (-4, None, 1.0, "curated_model", "poliprotik; muatan bersih umum -4 pada pH 7"),
    1061: (-2, 7.21, 1.0, "curated_model", "campuran H2PO4-/HPO4^2- (pKa2=7.21); dominan -2 pada pH 7.4"),
    5957: (-4, 6.50, 1.0, "curated_model", "dominan ATP^4- pada pH 7.0-7.4"),
    6022: (-3, 6.40, 1.0, "curated_model", "dominan ADP^3- pada pH 7.0-7.4"),
    6083: (-2, 6.20, 1.0, "curated_model", "dominan AMP^2- pada pH 7.0-7.4"),
    5892: (-1, None, 1.0, "curated_model", "fosfat -2 + cincin piridinium +1 = -1"),
    439153: (-2, None, 1.0, "curated_model", "fosfat -2 + cincin dihidropiridin netral = -2"),
    107689: (-1, 3.86, 1.0, "curated_model", "dominan anion L-laktat pada pH 7.0-7.4"),
    702: (0, None, 1.0, "curated_model", "alkohol netral"),
    176: (-1, 4.76, 1.0, "curated_model", "dominan anion asetat pada pH 7.0-7.4"),
    177: (0, None, 1.0, "curated_model", "aldehida netral"),
    6249: (0, 7.24, 1.0, "curated_model", "zwitterion mendekati netral pada pH 7; pKa gugus amina ~7.24"),
    5959: (0, None, 1.0, "curated_model", "netral pada pH fisiologis"),
    5234: (0, None, 1.9, "estimated", "van 't Hoff efektif larutan NaCl encer fisiologis (~1.86-2.0)"),
}


def main() -> int:
    if not DB_PATH.exists():
        print(
            f"[ERR] Database tidak ditemukan: {DB_PATH}. "
            "Jalankan `python etl/fetch_substances.py` terlebih dahulu."
        )
        return 1

    conn = sqlite3.connect(DB_PATH, timeout=30.0)
    try:
        conn.execute("PRAGMA journal_mode = WAL;")
        conn.execute("PRAGMA foreign_keys = ON;")
        conn.execute("PRAGMA busy_timeout = 30000;")

        now = datetime.now(timezone.utc).isoformat()
        conn.execute(
            """
            INSERT OR REPLACE INTO data_sources
                (source_id, name, url, license_note, retrieved_at)
            VALUES (?, ?, ?, ?, ?)
            """,
            (
                "cytokern_phys_curation",
                "Cytokern Physiological Protonation & Osmotic Curation (pH 7.0-7.4)",
                "https://github.com/NadiWarnadi/cytokern",
                "Curated textbook protonation/pKa/van 't Hoff baseline values; intended to be enriched with ChEBI/empirical API passes.",
                now,
            ),
        )

        rows = conn.execute(
            """
            SELECT s.substance_id,
                   t_id.display_name,
                   t_en.description,
                   s.net_charge_ph7,
                   s.pka,
                   s.osmotic_factor
            FROM substances s
            JOIN translations t_en
              ON t_en.entity_type = 'substance'
             AND t_en.entity_id = s.substance_id
             AND t_en.lang = 'en'
            LEFT JOIN translations t_id
              ON t_id.entity_type = 'substance'
             AND t_id.entity_id = s.substance_id
             AND t_id.lang = 'id'
            ORDER BY t_id.display_name ASC, s.substance_id ASC
            """
        ).fetchall()

        updated = 0
        for substance_id, name_id, desc_en, old_q, old_pka, old_osm in rows:
            match = CID_PATTERN.search(desc_en or "")
            if not match:
                continue
            cid = int(match.group(1))
            spec = PHYSIOLOGICAL_CURATION.get(cid)
            if spec is None:
                continue

            new_q, new_pka, new_osm, confidence, note = spec
            conn.execute(
                """
                UPDATE substances
                SET net_charge_ph7 = ?,
                    pka = ?,
                    osmotic_factor = ?,
                    confidence = ?
                WHERE substance_id = ?
                """,
                (new_q, new_pka, new_osm, confidence, substance_id),
            )

            # Tambahkan catatan kurasi idempoten di deskripsi Bahasa Indonesia & Inggris
            tag = f" | {CURATION_MARKER}: {note}"
            for lang in ("id", "en"):
                cur_row = conn.execute(
                    """
                    SELECT description FROM translations
                    WHERE entity_type = 'substance' AND entity_id = ? AND lang = ?
                    """,
                    (substance_id, lang),
                ).fetchone()
                if cur_row is None:
                    continue
                base_desc = (cur_row[0] or "").split(f" | {CURATION_MARKER}:", 1)[0]
                conn.execute(
                    """
                    UPDATE translations
                    SET description = ?
                    WHERE entity_type = 'substance' AND entity_id = ? AND lang = ?
                    """,
                    (base_desc + tag, substance_id, lang),
                )

            if (old_q, old_pka, old_osm) != (new_q, new_pka, new_osm):
                print(
                    f"[UPD] {str(name_id or substance_id):<22} | CID {cid:<7} | "
                    f"q: {old_q:+d}->{new_q:+d} | pKa: {old_pka}->{new_pka} | "
                    f"osm: {old_osm}->{new_osm}"
                )
            else:
                print(
                    f"[OK ] {str(name_id or substance_id):<22} | CID {cid:<7} | "
                    f"q={new_q:+d} | pKa={new_pka} | osm={new_osm}"
                )
            updated += 1

        fk_errors = conn.execute("PRAGMA foreign_key_check;").fetchall()
        if fk_errors:
            conn.rollback()
            print(f"[ERR] Pelanggaran foreign key terdeteksi: {fk_errors}")
            return 1

        conn.commit()
        print(f"\nSelesai: {updated} senyawa terkurasi di {DB_PATH.relative_to(ROOT)}")
        return 0
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())