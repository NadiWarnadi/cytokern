# Pipeline ETL — Cytokern

Folder ini berisi skrip Python untuk menarik data ilmiah terbuka (API resmi dan file SBML), menyatukan ID kanonik, mengonversi satuan ke SI internal, lalu menyimpannya ke database lokal `data/cytokern.db`.

Seluruh aturan skema, ID, dan satuan mengikuti [`docs/data_contract.md`](../docs/data_contract.md).

## Persiapan Lingkungan

### Linux
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r etl/requirements.txt
```

### Windows (PowerShell / CMD)
```powershell
py -m venv .venv
.venv\Scripts\activate
pip install -r etl/requirements.txt
```

## Aturan Wajib Skrip ETL

1. **Hormati *rate limit* penyedia API** dan simpan respons mentah di `etl/raw/` (otomatis di-ignore oleh Git) agar tidak mengunduh ulang.
2. **Gunakan `pathlib.Path`** agar path selalu aman di Linux maupun Windows.
3. **Wajib catat `source_id` dan `confidence`** (`empirical`, `curated_model`, `estimated`, atau `missing`) pada setiap data yang dimasukkan.
4. **Dilarang mengunggah *dump* massal pihak ketiga** yang berlisensi terbatas (lihat [`DATA_NOTICE.md`](../DATA_NOTICE.md)).
5. **Mode SQLite:** Gunakan `WAL`, `foreign_keys = ON`, dan `busy_timeout = 30000` selama proses tulis; jalankan checkpoint penuh (`PRAGMA wal_checkpoint(TRUNCATE);`) atau `VACUUM INTO` sebelum membagikan file snapshot.