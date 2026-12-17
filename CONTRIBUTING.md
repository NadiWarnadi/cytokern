# Panduan Kontribusi — Cytokern

Terima kasih sudah tertarik ikut membangun Cytokern. Arsitektur *data-driven* kami memungkinkan kontributor masuk sesuai keahlian tanpa harus menguasai seluruh codebase sekaligus.

## Jalur Kontribusi

| Jalur | Folder Utama | Keahlian |
|---|---|---|
| **Engine & Numerik** | `crates/cytokern_core`, `crates/cytokern_cli` | Rust, metode numerik (ODE/FBA/PDE), optimasi memori |
| **Pipeline Data & ETL** | `etl/`, `data/schema.sql` | Python, SQLite, bioinformatika (SBML, REST API) |
| **Validasi Biologis** | `docs/`, unit test skenario | Biologi sel, mikrobiologi, biokimia |
| **Visualisasi & UX** | `crates/cytokern_app` | `wgpu`/shader, UI desktop/WASM, desain mikroskop |
| **Konten Virtual Lab** | `scenarios/` | Desain eksperimen & praktikum (cukup tulis `.toml`) |

## Persiapan Dev Lokal

Pastikan repo di-clone dengan line ending `LF` (otomatis dijaga oleh `.gitattributes`).

- **Linux:** Instal Rust (`rustup`), `build-essential`, `pkg-config`, dan Python 3.11+. Uji cepat tanpa layar dengan `cargo test -p cytokern_core -p cytokern_cli`.
- **Windows:** Instal Rust (`rustup` MSVC), Visual Studio Build Tools (C++), dan Python 3.11+. Uji perintah `cargo test` yang sama.

## Aturan Wajib Sebelum Mengajukan PR

1. **Jangan hardcode spesies atau zat** di dalam `crates/cytokern_core`.
2. **Wajib lintas platform:** Hindari API khusus OS di *core*, gunakan `PathBuf`/`pathlib`, dan jaga nama file huruf kecil `snake_case`.
3. **Setiap angka dari literatur wajib membawa `source_id` dan `confidence`.**
4. **Dilarang commit file database massal** hasil tarik API pihak ketiga tanpa mengecek lisensi distribusinya (baca `DATA_NOTICE.md`).
5. Jalankan `cargo fmt --check`, `cargo clippy --all-targets`, dan pastikan `cargo test` hijau di Linux (CI) sebelum *merge*.