# Visi dan Arsitektur — Cytokern

## 1. Visi Inti

Menjembatani celah antara tiga dunia yang selama ini terpisah:
- **Game evolusi/sel** yang seru tetapi memakai biokimia fiktif,
- **Simulator edukasi** yang rapi tetapi kaku dan berbasis skrip klik,
- **Perangkat lunak riset** yang akurat tetapi sulit dijelajahi secara visual dan interaktif.

Cytokern dibangun sebagai **satu engine simulasi biologi sistem *data-driven* di Rust** yang melayani mode *Workbench*, *Sandbox*, dan *Virtual Lab* melalui satu sumber kebenaran data (*single source of truth*).

---

## 2. Non-Goals (Batas Tegas Proyek)

Untuk mencegah pembengkakan cakupan, Cytokern **secara eksplisit BUKAN**:
1. **Simulator dinamika molekuler atomistik (*Molecular Dynamics*):** Tidak menghitung posisi atau gaya tiap atom, ikatan kovalen 3D, maupun pelipatan protein *de novo*.
2. **Aplikasi berbasis panggilan API langsung:** Loop simulasi tidak pernah menunggu respons jaringan atau HTTP dari API pihak ketiga.
3. **Engine penuh kondisi `if spesies == "..."`:** Tidak ada logika khusus per nama bakteri, virus, tumbuhan, atau obat di dalam `cytokern_core`.
4. **Pengganti alat uji klinis/laboratorium basah:** Hasil simulasi digunakan untuk edukasi, eksplorasi sistem, dan prototipe pemikiran — bukan dasar keputusan medis atau biosafety nyata.

---

## 3. Aturan *Tie-Breaker* (Menjaga 3 Mode Tetap Selaras)

Saat tujuan akurasi riset, performa visual, dan pengalaman lab saling tarik-menarik, tiga aturan berikut berlaku mutlak:

### 3.1 Simulation Profile (Akurasi vs Skala)
Engine mendukung dua profil eksekusi di kode yang sama:
- **`precision` (Workbench):** Populasi/kompartemen terbatas, toleransi numerik ketat, seluruh fluks reaksi dicatat untuk audit dan perbandingan terhadap literatur/SBML.
- **`scaled` (Sandbox & Lab):** Ribuan entitas dihitung dengan *Level-of-Detail (LoD)*. Hanya sel yang sedang diinspeksi atau sampel klaster representatif yang dievaluasi penuh tiap langkah; sel lain di latar belakang memakai aproksimasi kelompok yang langsung diekspansi ke simulasi penuh ketika dipilih pengguna.

### 3.2 Pemisahan *Sim Time* dan *Real Time*
Konstanta kinetika enzim ($k_{\text{cat}}$), laju tumbuh, dan difusi **tidak boleh dipalsukan** demi mempercepat gameplay. Keterlambatan biologis nyata diatasi dengan kontrol percepatan waktu (`time_scale` dari `1×` hingga `10_000×`), *step-by-step*, dan *pause*.

### 3.3 Skenario Bersifat Eksternal
`cytokern_core` tidak mengetahui konsep "misi menang/kalah" atau "nilai praktikum". Mode *Virtual Lab* sepenuhnya didefinisikan melalui file eksternal `.toml` yang memasok kondisi awal serta predikat evaluasi terhadap *snapshot state* simulasi.

---

## 4. Desain Engine *Data-Driven*

Seluruh entitas biologis dan zat kimia dipetakan dari string ID menjadi indeks integer rapat (`u32`) saat pemuatan database lokal agar *hot loop* Rust murni beroperasi pada array kontinu (`Vec<f64>`).

```rust
pub type SubstanceId = u32;
pub type ProteinId = u32;    // enzim, transporter membran, maupun reseptor permukaan
pub type ReactionId = u32;
pub type GeneId = u32;

pub enum WallClass {
    None,
    PeptidoglycanThick,      // mis. mayoritas Gram-positif
    PeptidoglycanThin,       // umumnya disertai outer_membrane (Gram-negatif)
    Cellulose,               // sel tumbuhan / sebagian alga
    Chitin,                  // fungi
    Pseudopeptidoglycan,     // sebagian Archaea
}
```

Aturan perilaku muncul dari interaksi properti fisik dan pencocokan ID:
- **Difusi & Permeabilitas:** Dihitung dari massa molar, polaritas ($\log P$), muatan listrik, gradien konsentrasi, dan keberadaan protein *transporter* milik entitas.
- **Katalisis Reaksi:** Sebuah reaksi hanya aktif di dalam kompartemen entitas apabila ID `catalyst_protein` tersedia dengan jumlah lebih besar dari nol pada entitas tersebut (dikoreksi terhadap suhu, pH lokal, dan konsentrasi inhibitor).
- **Kerentanan Obat & Serangan Virus:** Ditentukan oleh kecocokan ID pada tabel `interactions` (misalnya ligan menghambat enzim dinding sel atau protein kapsid virus berikatan dengan reseptor inang), plus hambatan fisik membran luar / dinding sel.
- **Mekanika Fisika & Lisis:** Tekanan osmotik internal dibandingkan dengan ketahanan struktural `wall_class` dan ketebalan dinding; pelampauan ambang memicu lisis.

---

## 5. Arsitektur 4 Tingkatan (Satu *State*, Empat Lensa)

Keempat tingkatan tidak memiliki engine terpisah. UI hanya membaca *state view* sesuai tingkat zoom pengguna:
- **Tingkatan 1 — Ekosistem:** Grid spasial 2D (*Finite Volume*) berisi konsentrasi zat medium, pH, O₂, cahaya, suhu, serta posisi koloni/entitas.
- **Tingkatan 2 — Seluler:** Pembacaan parameter struktural entitas terpilih (dinding, membran luar, flagela, organel berdasarkan daftar kompartemen, tekanan osmotik, laju keluar-masuk zat).
- **Tingkatan 3 — Genom:** Pembacaan tabel `genes` dan *runtime* ekspresi (`mRNA` / `protein_count`), replikon (kromosom/plasmid/materi genetik virus), status *knockout/overexpression*, dan jejak mutasi.
- **Tingkatan 4 — Molekuler:** Pembacaan *snapshot* fluks tiap reaksi ($v$), rasio kejenuhan substrat, titik inhibisi aktif, dan status neraca energi (ATP/ADP/NADH).

---

## 6. Strategi Numerik (Menghindari Ledakan `NaN`)

Biologi sel memiliki fenomena *stiff system* (reaksi protonasi berlangsung jauh lebih cepat daripada pembelahan sel). Integrator *Euler* eksplisit dilarang untuk reaksi intraseluler.
1. **Operator Splitting:** Setiap langkah waktu makro ($\Delta t$) dipisahkan menjadi sub-tahap independen:
   - Sub-tahap A: Difusi & transport medium eksternal (grid 2D stabil).
   - Sub-tahap B: Transport lintas membran & kesetimbangan osmotik/pH.
   - Sub-tahap C: Jaringan reaksi biokimia internal (kinetika Michaelis-Menten / solver *stiff* implisit adaptif).
   - Sub-tahap D: Pembaharuan ekspresi gen, pembelahan sel, lisis, dan pergerakan agen fisik (*spatial hashing* $O(n)$).
2. **Mode Hibrida Kinetika / FBA:** Ketika parameter $K_m$ dan $k_{\text{cat}}$ tidak tersedia pada database, sistem dapat menurunkan subsistem metabolisme tersebut ke estimasi berbasis fluks/stoikiometri (*Flux Balance Analysis* melalui *linear programming*, misalnya solver *open-source* HiGHS) dan menandai hasilnya di UI sebagai hasil *estimated/FBA*.
3. **Batas Kuantitas Kecil (Stokastik):** Untuk salinan DNA atau protein pengatur dengan jumlah sangat sedikit, gunakan pembaruan probabilistik diskret (Gillespie / *tau-leaping*) alih-alih konsentrasi kontinu.

---

## 7. Standar Lintas Platform (Linux & Windows *First-Class*)

Untuk memastikan build dan eksekusi konsisten di Linux, Windows, dan target masa depan (macOS/WASM):

1. **Pemisahan Ketat Dependensi OS:** `cytokern_core` dilarang memanggil API khusus Windows maupun Linux. Fitur paralelisme CPU (`rayon`) dibungkus di balik Cargo *feature flag* `parallel` agar build `wasm32` tetap dapat dikompilasi tanpa thread OS.
2. **Akses SQLite Mandiri:** `cytokern_io` menggunakan `rusqlite` dengan fitur `bundled` sehingga tidak bergantung pada versi `libsqlite3` sistem di tiap distro Linux (Debian, Fedora, Arch) maupun Windows.
3. **Path, Nama File, dan Line Ending:**
   - Wajib menggunakan `std::path::PathBuf` (Rust) dan `pathlib.Path` (Python); dilarang keras menulis pemisah `\` atau `/`.
   - Seluruh file repositori wajib huruf kecil `snake_case` demi *filesystem* Linux.
   - Baris baru dikunci ke `LF` via `.gitattributes`.
   - Penyimpanan data pengguna dan cache mengikuti standar OS (XDG Base Directory di Linux seperti `~/.local/share/cytokern`, dan `%APPDATA%` di Windows) menggunakan crate abstraksi direktori lintas platform.
4. **Backend Grafis Portabel:** Lapisan `cytokern_app` berdiri di atas abstraksi rendering lintas platform (`wgpu` — Vulkan/OpenGL di Linux, DirectX 12/Vulkan di Windows, Metal di macOS, WebGPU/WebGL2 di browser).
5. **Mode *Headless* Penuh:** `cytokern_cli` harus selalu dapat dikompilasi dan diuji pada Linux server / kontainer CI tanpa X11, Wayland, maupun GPU.
6. **Determinisme & Aset Lokal:** Gunakan *seeded PRNG* yang sama lintas arsitektur agar hasil simulasi skenario identik di Linux dan Windows. Untuk target web/WASM di masa depan, seluruh aset frontend (CSS/JS/font) dibundel lokal tanpa ketergantungan wajib ke CDN eksternal.