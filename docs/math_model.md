# Model Matematika Inti — Cytokern

Dokumen ini mendefinisikan persamaan universal yang dijalankan oleh `crates/cytokern_core`. Seluruh parameter fisik diolah menggunakan satuan internal sesuai [`data_contract.md`](data_contract.md): massa molar (`kg/mol`), konsentrasi (`mol/m³` atau `mM`), volume sel (`fL` = `µm³` = `1e-18 m³`), suhu (`K`), waktu (`s`), energi (`J/mol`), dan tekanan (`Pa`).

## 0. Konstanta Fisika Baku (SI)

- Konstanta gas ideal: $R = 8.314462618\ \text{J}\cdot\text{mol}^{-1}\cdot\text{K}^{-1}$
- Konstanta Boltzmann: $k_B = 1.380649 \times 10^{-23}\ \text{J}\cdot\text{K}^{-1}$
- Bilangan Avogadro: $N_A = 6.02214076 \times 10^{23}\ \text{mol}^{-1}$

---

## 1. Sub-tahap A — Difusi Spasial 2D (Grid *Finite Volume*)

Setiap zat $i$ pada medium luar mengikuti hukum Fick kedua dengan suku sumber/serapan $S_i$ dari seluruh entitas pada sel grid terkait:

$$\frac{\partial C_i}{\partial t} = D_i \left(\frac{\partial^2 C_i}{\partial x^2} + \frac{\partial^2 C_i}{\partial y^2}\right) + S_i(x,y,t)$$

### Estimasi Koefisien Difusi ($D_i$) Jika Data Empiris Kosong
Gunakan relasi Stokes–Einstein (ditandai `confidence = 'estimated'`):

$$D_i = \frac{k_B T}{6\pi \eta r_h}, \qquad r_h \approx \left(\frac{3 M_i}{4\pi \rho N_A}\right)^{1/3}$$

- $M_i$: `molar_mass_kg_mol` (`kg/mol`)
- $\eta$: viskositas dinamis medium cair (`Pa·s`, misalnya air pada suhu fisiologis)
- $\rho$: massa jenis efektif molekul (`kg/m³`, parameter kalibrasi)
- $D_i$ otomatis keluar dalam satuan SI **`m²/s`**

### Batas Numerik & Kekekalan Massa
- Jarak antar sel grid $\Delta x = \Delta y$ wajib dikonversi dari `µm` ke `m` (`1 µm = 1e-6 m`).
- Untuk skema eksplisit standar, wajib memenuhi syarat kestabilan bilangan Fourier 2D:

$$\text{Fo} = \frac{D_i \Delta t_{\text{diff}}}{\Delta x^2} \le \frac{1}{4}$$

- Jika $\text{Fo} > 0.25$, engine wajib melakukan *sub-stepping* otomatis atau memakai skema implisit (ADI / Crank–Nicolson).
- Kondisi batas dinding cawan tertutup memakai *zero-flux* (Neumann) sehingga massa total zat tetap kekal kecuali ada aliran bioreaktor (*chemostat*) atau reaksi.

---

## 2. Sub-tahap B — Membran, Osmosis, dan pH

### 2.1 Difusi Pasif Lintas Membran
Fluks molar zat $i$ menembus membran berluas permukaan $A$ (`m²`) antara kompartemen luar dan dalam:

$$J_{\text{passive}, i} = P_i \cdot A \cdot (C_{i,\text{out}} - C_{i,\text{in}}) \quad [\text{mol/s}]$$

Perubahan konsentrasi intraseluler menjadi $\Delta C_{i,\text{in}} / \Delta t = J_{\text{passive}, i} / V_{\text{in}}$ dengan $V_{\text{in}} = \text{cell\_volume\_fl} \times 10^{-18}\ \text{m}^3$.

- Apabila permeabilitas empiris $P_i$ (`m/s`) tidak tersedia, ETL atau *core* menghitung pendekatan awal dari `xlogp`, `net_charge_ph7`, `molar_mass_kg_mol`, serta faktor hambatan `has_outer_membrane` (parameter model yang wajib ditandai `estimated`).
- **Transport terfasilitasi / aktif** tidak ditulis dengan kode khusus, melainkan memakai baris reaksi lintas kompartemen (`extracellular`/`periplasm` ke `cytoplasm`) dengan `protein_role = 'transporter'`.

### 2.2 Tekanan Osmotik (van 't Hoff)
Karena $C_i$ sudah dalam `mol/m³` dan $R$ dalam `J/(mol·K)`, hasil persamaan langsung keluar dalam satuan **Pascal (`Pa`)** tanpa faktor konversi tambahan:

$$\Pi = R T \sum_i \phi_i C_i, \qquad \Delta \Pi = \Pi_{\text{in}} - \Pi_{\text{out}}$$

- $\phi_i$: `osmotic_factor` dari tabel `substances`.
- Jika $\Delta \Pi$ melampaui ambang kekuatan mekanis $\sigma_{\text{burst}}(\text{wall\_class}, \text{wall\_thickness\_nm})$, entitas mengalami **lisis**.
- Jika $\Delta \Pi < 0$, entitas kehilangan air dan volumenya menyusut (krenasi / plasmolisis).

### 2.3 Perhitungan pH Lokal
Karena konsentrasi ion $\text{H}^+$ disimpan dalam `mol/m³` (`mM`), **konversi ke Molar (`mol/L`) wajib dilakukan** saat menghitung pH:

$$\text{pH} = -\log_{10}\!\left(\frac{C_{\text{H}^+}}{1000}\right)$$

Untuk zat asam/basa lemah yang memiliki nilai `pka`, rasio bentuk terionisasi dan tak terionisasi dihitung lewat pendekatan Henderson–Hasselbalch (yang juga dapat memengaruhi fraksi netral penembus membran).

---

## 3. Sub-tahap C — Kinetika Enzim & Mode FBA

### 3.1 Laju Reaksi Enzimatik Universal
Untuk reaksi katalitik dengan konsentrasi enzim $[E] = N_E / (N_A V_{\text{comp}})$ (`mol/m³`) dan $k_{\text{cat}}$ (`s⁻¹`), laju dasar memakai faktorisasi Michaelis–Menten multi-substrat:

$$v = k_{\text{cat}} \cdot [E] \cdot f_T(T) \cdot f_{\text{pH}}(\text{pH}) \cdot f_{\text{reg}} \cdot f_{\text{thermo}} \cdot \prod_{s \in \text{substrates}} \frac{[S_s]}{K_{m,s,\text{app}} + [S_s]}$$

*(Keterangan: pada skema `v1`, `km_mol_m3` berlaku sebagai konstanta afinitas primer; bila multi-substrat membutuhkan $K_m$ terpisah per substrat, kolom dapat dipindahkan ke `reaction_participants` pada `schema_version = 2`.)*

### 3.2 Efek Interaksi Obat / Modulator (Dari Tabel `interactions`)
Engine menerapkan faktor inhibisi/aktivasi murni berdasarkan kecocokan `target_protein_id` dan `actor_id`:
- **Inhibisi kompetitif:** $K_{m,\text{app}} = K_m \left(1 + \sum \frac{[I]}{K_i}\right)$
- **Inhibisi non-kompetitif:** kalikan $f_{\text{reg}}$ dengan $\prod \frac{1}{1 + [I]/K_i}$
- **Aktivasi:** kalikan $f_{\text{reg}}$ dengan $\left(1 + \alpha \frac{[A]}{K_d + [A]}\right)$ (dibatasi agar tetap stabil)

### 3.3 Koreksi Suhu & pH
- **pH ($f_{\text{pH}}$):** kurva lonceng berpusat pada `opt_ph` reaksi (atau fallback ke `opt_ph` organisme):

$$f_{\text{pH}}(\text{pH}) = \exp\!\left(-\frac{(\text{pH} - \text{pH}_{\text{opt}})^2}{2 \sigma_{\text{pH}}^2}\right)$$

- **Suhu ($f_T$):** kenaikan laju Arrhenius hingga `opt_temp_k`, diikuti peluruhan cepat akibat denaturasi termal menuju `max_temp_k` (menjadi `0` di luar `[min_temp_k, max_temp_k]`).

### 3.4 Batas Termodinamika (Untuk Reaksi Reversibel)
Jika `is_reversible = 1` dan `delta_g0_j_mol` tersedia, arah spontan dicek lewat energi bebas Gibbs:

$$\Delta G = \Delta G^\circ + R T \ln Q$$

dengan $Q$ sebagai kuosien reaksi konsentrasi produk terhadap substrat (`mol/L` jika mengacu pada kondisi standar 1 M).

### 3.5 Fallback *Flux Balance Analysis* (FBA)
Apabila parameter kinetika `km_mol_m3` atau `kcat_s_inv` kosong (`missing`), subsistem diselesaikan sebagai optimasi linear (misalnya melalui solver HiGHS):

$$\max \mathbf{c}^\top \mathbf{v} \quad \text{dengan syarat} \quad \mathbf{S}\mathbf{v} = \mathbf{0}, \quad v_{\min,j} \le v_j \le v_{\max,j}$$

Seluruh laju hasil FBA wajib diberi tanda status `estimated` pada inspeksi Tingkatan 4.

### 3.6 Aturan Integrator Numerik
- **Dilarang memakai metode Euler eksplisit** untuk Sub-tahap C karena sifat *stiff* reaksi biokimia.
- Gunakan solver adaptif implisit (mis. Backward Euler beriterasi Newton atau Rosenbrock) serta selalu catat selisih kekekalan atom/massa pada pengujian unit `precision`.

---

## 4. Sub-tahap D — Ekspresi Gen, Virus, & Gerak Agen

1. **Regulasi Gen & Stokastik:** Laju sintesis protein dipengaruhi oleh `baseline_expression`, status *knockout/overexpression*, dan rasio energi ($\text{ATP}/(\text{ATP}+\text{ADP})$). Untuk jumlah salinan molekul sangat kecil (mis. gen/plasmid atau protein regulator), gunakan pembaruan probabilistik diskret (Gillespie / *tau-leaping*).
2. **Infeksi Virus:** Saat agen `virus` bertabrakan dengan sel, probabilitas penempelan bergantung pada kecocokan ID pada tabel `interactions` (`interaction_type = 'receptor_binding'`) dan kejenuhan $[R]/(K_d + [R])$. Setelah penetrasi, `genome_payload` virus dimasukkan ke kompartemen inang dan dieksekusi oleh mesin reaksi generik milik sel inang.
3. **Gerak & Kemotaksis:** Pergerakan agen memadukan gerak Brown acak (*seeded PRNG*), gaya tolak *soft-body* lewat *spatial hashing* ($O(n)$), dan komponen drift gradien $\nabla C$ apabila organisme memiliki `has_flagella = 1`.

---

## 5. Lima Pengujian Numerik & Biologis Wajib (`v0.1`)

1. **Kekekalan massa difusi:** Dalam grid tertutup tanpa reaksi, total mol setiap zat bertahan konstan (galat numerik kurang dari $10^{-9}$) selama ribuan langkah.
2. **Tekanan osmotik:** Sel tanpa dinding pada medium hipotonik mengalami pembengkakan hingga lisis, sedangkan pada medium hipertonik menyusut.
3. **Sensitivitas suhu & pH:** Laju reaksi mencapai puncak di sekitar `opt_temp_k` / `opt_ph` dan turun tajam menuju nol di luar batas denaturasi.
4. **Selektivitas inhibisi:** Senyawa inhibitor yang menarget enzim dinding peptidoglikan menghambat pertumbuhan bakteri berdinding peptidoglikan yang bisa ditembus zat tersebut, sementara sel eukariot tanpa enzim target tetap normal.
5. **Determinisme lintas OS:** Menjalankan skenario yang sama dengan `seed` identik di Linux dan Windows menghasilkan keluaran CSV yang cocok dalam batas presisi *floating-point*.