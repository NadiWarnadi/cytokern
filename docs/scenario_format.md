# Format Skenario Virtual Lab (`.toml`)

Seluruh tantangan praktikum dan eksperimen *unscripted* di mode **Virtual Lab** ditulis sebagai file `.toml` di folder `scenarios/`. Engine Rust membaca file ini tanpa perlu kompilasi ulang.

## Contoh Nyata: `scenarios/selective_antibiotic_test.toml`

```toml
schema_version = 1
id = "selective_antibiotic_test"
title = "Uji Terapi Selektif: Dinding Peptidoglikan"
author = "cytokern-core-team"
profile = "scaled"          # 'precision' atau 'scaled'
seed = 42

[environment]
domain_width_um = 500.0
domain_height_um = 500.0
grid_resolution = 128
temperature_k = 310.15      # 37 °C
initial_ph = 7.4
light_intensity_wm2 = 0.0
sim_duration_s = 28800.0    # 8 jam simulasi

[[environment.initial_substances]]
id = "chebi:17234"          # Glukosa (fallback ID contoh)
concentration_mol_m3 = 10.0

[[environment.initial_substances]]
id = "chebi:15379"          # Oksigen terlarut
concentration_mol_m3 = 0.25

[[entities]]
organism_id = "tax:1280"    # Contoh bakteri Gram-positif (Staphylococcus aureus)
count = 40
spawn_region = "random_center"

[[entities]]
organism_id = "tax:9606_host_model" # Contoh model sel eukariot inang
count = 15
spawn_region = "spread"

[tools]
allowed = ["pipette", "gram_stain", "ph_probe", "oxygen_probe", "substance_injector", "time_warp"]
max_substance_doses = 3

[[objectives]]
id = "clear_target"
description = "Turunkan populasi sel target hingga kurang dari 5% populasi awal."
metric = "population_ratio"
organism_id = "tax:1280"
operator = "lt"
threshold = 0.05

[[objectives]]
id = "preserve_host"
description = "Pertahankan viabilitas sel inang di atas 85%."
metric = "population_ratio"
organism_id = "tax:9606_host_model"
operator = "gt"
threshold = 0.85
```