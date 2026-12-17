# Cytokern

**Mesin simulasi biologi sistem berbasis data nyata (*data-driven*) yang ditulis dalam Rust — dengan 3 mode kerja: Workbench, Sandbox, dan Virtual Lab.**

Cytokern tidak meng-*hardcode* perilaku per spesies atau per senyawa obat. Mesin Rust hanya menjalankan hukum fisika dan biokimia universal, sementara seluruh sifat zat kimia, protein, virus, bakteri, hingga sel eukariot dimuat dari database lokal SQLite hasil normalisasi sumber ilmiah terbuka (SBML, PubChem, ChEBI, UniProt, Reactome, BioNumbers).

> **Status Proyek:** Tahap perencanaan & spesifikasi kontrak arsitektur (`v0.0-rfc`). Belum ada biner rilis.

---

## Tiga Mode di Atas Satu Engine

| Mode | Tujuan | Antarmuka | Pengguna Utama |
|---|---|---|---|
| **Workbench** | Eksperimen presisi tinggi, validasi numerik terhadap model SBML, ekspor data CSV/JSON | CLI *headless* (`cytokern_cli`) & panel analisis | Mahasiswa bioinformatika, peneliti, kontributor numerik |
| **Sandbox** | Eksplorasi visual *real-time* dengan percepatan waktu (*time-warp*), *heatmap* difusi, dan inspeksi 4 tingkatan | Aplikasi visual (`cytokern_app`) | Penggemar sains, developer simulasi/Rust, pelajar |
| **Virtual Lab** | Skenario praktikum & tantangan investigasi tanpa alur klik kaku (*unscripted*) | File konfigurasi eksternal (`.toml`) di `scenarios/` | Dosen, mahasiswa sains, kontributor edukasi |

---

## Empat Tingkatan Inspeksi (Satu *State* yang Sama)

1. **Ekosistem (Makro):** Cawan petri/bioreaktor, koloni sel, gradien difusi zat (nutrisi, O₂, pH, obat, limbah).
2. **Seluler (Morfologi):** Komposisi dinding sel, membran luar, flagela, organel utama, status osmosis, dan fluks membran.
3. **Genom (DNA & Regulasi):** Replikon (kromosom, plasmid, payload virus), operon aktif, ekspresi protein, serta mutasi/intervensi gen.
4. **Molekuler (Detail Reaksi):** Jaringan metabolisme dinamis, laju enzim, inhibisi target obat, rasio ATP/ADP, dan grafik fisikokimia lokal.

---

## Dukungan Platform

| Platform | Target Utama | Status Rencana |
|---|---|---|
| **Linux (x86_64 / aarch64)** | *First-class* (native app + headless CLI) | Didukung penuh sejak `v0.1` |
| **Windows (x86_64)** | *First-class* (native app + headless CLI) | Didukung penuh sejak `v0.1` |
| **macOS** | *Best-effort* (native melalui abstraksi `wgpu`) | Pasca-`v0.2` |
| **Browser (WASM)** | Build opsional untuk demo ringan tanpa instalasi | Target `v0.2` |

---

## Arsitektur Singkat

```text
API Ilmiah & File SBML (PubChem / ChEBI / UniProt / BiGG / BioModels)
        │
        ▼
  etl/ (Skrip Python — normalisasi ID universal, satuan SI, fallback & atribusi)
        │
        ▼
  Database Lokal SQLite (data/cytokern.db — mode baca cepat, bebas panggilan API)
        │
        ▼
  crates/cytokern_core (Rust murni — indeks integer rapat, operator splitting)
        ├── crates/cytokern_cli  (Headless runner: Linux server / CI / Workbench)
        └── crates/cytokern_app  (Visualisasi 4 tingkatan: Sandbox & Virtual Lab)
```

Cytokern **tidak pernah memanggil API jaringan di dalam loop simulasi**.

---

## Persiapan Lingkungan Target (Linux & Windows)

### Linux (Debian / Ubuntu)
- Rust toolchain (`rustup`, stable)
- Compiler C dasar untuk kompilasi `rusqlite` mode `bundled`: `build-essential`, `pkg-config`
- Dependensi grafis hanya dibutuhkan saat menjalankan `cytokern_app` (untuk CLI *headless* tidak perlu X11/Wayland): driver Vulkan/OpenGL via Mesa
- Python 3.11+ untuk skrip ETL di folder `etl/`

### Windows
- Rust toolchain (`rustup`, MSVC target) dengan Build Tools for Visual Studio (C++ workload)
- Python 3.11+ untuk skrip ETL

### Alur Perintah Target (Setelah `v0.1` Tersedia)

```bash
# 1. Buat database lokal dari dataset seed / ETL
python3 etl/build_seed.py

# 2. Jalankan uji validasi numerik tanpa UI (ideal di Linux server & CI)
cargo run --release -p cytokern_cli -- run \
  --db data/cytokern.db \
  --scenario scenarios/selective_antibiotic_test.toml \
  --export out/run_metrics.csv

# 3. Jalankan aplikasi visual (native Linux / Windows)
cargo run --release -p cytokern_app -- --db data/cytokern.db
```

---

## Roadmap

- [ ] **v0.0 — Spesifikasi & Kontrak:** Finalisasi `vision_and_architecture.md`, `data_contract.md`, `schema.sql`, dan format skenario `.toml`.
- [ ] **v0.1 — Fondasi Data & Engine Headless:** Pipeline ETL untuk 1 organisme model (*Escherichia coli*) + 20–30 senyawa kunci, *core loop* difusi + reaksi di `cytokern_core`, CLI validasi angka di Linux & Windows.
- [ ] **v0.2 — Visualisasi Awal (Sandbox Dasar):** Render 2D Tingkatan 1 (cawan petri + *heatmap* zat) dan panel inspeksi angka Tingkatan 4 + kontrol *time-warp* dan alat lab dasar.
- [ ] **v0.3 — Kedalaman Biologis & Mode Lab:** Zoom Tingkatan 2 (morfologi & osmosis) + Tingkatan 3 (gen/operon/plasmid), pemuatan skenario `.toml` lengkap, serta perluasan katalog virus/bakteri/eukariot.
- [ ] **v0.4 — Ekspansi Ekosistem:** Build WASM opsional dengan aset lokal (tanpa ketergantungan CDN), *plugin* impor SBML langsung, dan skenario edukasi dari komunitas.

---

## Lisensi & Data

- **Kode sumber:** Berlisensi di bawah **Apache-2.0** (lihat file [`LICENSE`](LICENSE)).
- **Dokumentasi & skenario asli:** **CC-BY-4.0**.
- **Data pihak ketiga:** Repositori ini tidak menyimpan *dump* massal database ilmiah berlisensi ketat. Lihat [`DATA_NOTICE.md`](DATA_NOTICE.md) untuk aturan atribusi dan penggunaan data.