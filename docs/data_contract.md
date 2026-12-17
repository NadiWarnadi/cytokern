# Kontrak Data & Normalisasi — Cytokern

Dokumen ini menjadi "perjanjian" antara tim ETL (`etl/`) dan tim engine (`crates/cytokern_core`). Perubahan kolom pada `data/schema.sql` wajib menaikkan `schema_version` pada tabel `meta`.

## 1. Jembatan ID Universal

Setiap record dari API eksternal dipetakan ke satu kunci kanonik agar entitas yang sama dari sumber berbeda tidak pernah terduplikasi:

| Entitas | Kunci Kanonik Utama | Sumber Primer |
|---|---|---|
| Senyawa / zat kimia | **InChIKey** (atau fallback `chebi:<id>` untuk ion/makromolekul kompleks) | PubChem (PUG-REST), ChEBI |
| Organisme / virus | **NCBI TaxID** | NCBI Taxonomy |
| Protein / enzim / transporter / reseptor | **UniProt Accession** (dikelompokkan dengan **EC Number** untuk katalis) | UniProt, BRENDA, Reactome |
| Reaksi metabolisme | **Reaction Canonical Key** (berbasis hash stoikiometri / ID BiGG/BioModels/Reactome) | BiGG Models, BioModels, Reactome |

## 2. Standar Satuan SI Internal

Seluruh skrip ETL wajib mengonversi satuan sebelum menulis ke SQLite. `cytokern_core` mengasumsikan seluruh angka sudah berada pada satuan berikut:

| Besaran | Satuan Wajib di SQLite | Catatan Konversi Umum |
|---|---|---|
| Massa molar | `kg/mol` | Konversi dari PubChem: `g/mol × 1e-3` |
| Konsentrasi | `mol/m³` *(setara dengan `mM`)* | `1 M = 1000 mol/m³`; `1 µM = 1e-3 mol/m³` |
| Volume sel | `fL` *(femtoliter, setara `µm³`)* | `1 L = 1e15 fL` |
| Suhu | `K` (Kelvin) | `°C + 273.15` |
| Waktu / konstanta $k_{\text{cat}}$ | `s` dan `s⁻¹` | Konversi `min⁻¹ ÷ 60` |
| Konstanta afinitas $K_m$ | `mol/m³` (`mM`) | Konversi sesuai satuan asal literatur |
| Energi bebas ($\Delta G^\circ$) | `J/mol` | `kJ/mol × 1000`; `kcal/mol × 4184` |

*(Pemilihan `mol/m³` disengaja karena bernilai numerik sama dengan `mM` yang lazim dalam biologi seluler sehingga mudah dibaca manusia sekaligus tetap konsisten secara dimensi terhadap `m³`.)*

## 3. Provenance & Status Kepercayaan Data

Setiap parameter ilmiah yang berpotensi kosong di API wajib disertai metadata sumber dan status kepercayaan agar UI dapat menampilkan transparansi secara jujur:
- `empirical` — diukur langsung dari literatur eksperimental (mis. BRENDA, BioNumbers).
- `curated_model` — diambil dari rekonstruksi model SBML terkurasi (mis. BiGG, BioModels).
- `estimated` — diisi oleh aturan *fallback* (mis. median kelas EC atau estimasi fisikokimia).
- `missing` — tidak tersedia; engine mengabaikan parameter ini atau beralih ke mode FBA/stoikiometri.

## 4. Aturan SQLite (ETL vs Runtime Rust)

- **Fase ETL (penulisan):** Aktifkan `PRAGMA journal_mode = WAL;`, `PRAGMA foreign_keys = ON;`, dan `PRAGMA busy_timeout = 30000;` agar aman dari *lock* singkat serta proses tulis beruntun.
- **Fase Rilis / Read-Only Snapshot:** Sebelum database dibagikan atau dibuka sebagai snapshot *immutable* (terutama di CI atau WASM), jalankan checkpoint penuh (`PRAGMA wal_checkpoint(TRUNCATE);`) atau kemas ke file baru via `VACUUM INTO 'data/cytokern_snapshot.db';` agar tidak meninggalkan file pendamping `-wal`/`-shm` yang terpisah.
- **Lokalisasi UI:** Nama & deskripsi teknis yang ditampilkan ke pengguna disimpan terpisah di tabel `translations` (`lang = 'id'`, `'en'`) agar engine inti tetap netral bahasa.