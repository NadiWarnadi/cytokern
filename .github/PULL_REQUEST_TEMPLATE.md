## Ringkasan Perubahan
- Jelaskan singkat apa yang diubah dan mengapa.

## Area yang Tersentuh
- [ ] `crates/cytokern_core` / `cytokern_cli` / `cytokern_io` (Engine & Headless)
- [ ] `crates/cytokern_app` (Visualisasi / UI)
- [ ] `etl/` atau `data/schema.sql` (Data Pipeline)
- [ ] `scenarios/` (Skenario Virtual Lab)
- [ ] `docs/` (Dokumentasi & Spesifikasi)

## Checklist Wajib
- [ ] Tidak ada *hardcode* perilaku per spesies atau per zat di `cytokern_core`.
- [ ] Aman lintas platform Linux dan Windows (`PathBuf`/`pathlib`, nama file `snake_case`, line ending `LF`).
- [ ] Data ilmiah baru menyertakan `source_id` dan `confidence` (tidak ada dump data berlisensi terbatas).
- [ ] Pengujian terkait sudah lulus (atau dicatat jika belum berlaku).