# Derived Data Provenance (`PC-012791`)

All tables in `data/` are compact derived CSV/JSON files extracted directly from
open-access primary literature (arXiv LaTeX sources) and CC-BY-4.0 public
repositories. **No copyrighted third-party `.tex` files, PDFs, or arXiv
source tarballs are redistributed in this repository.**

| File | Rows | Primary Source | License / Redistribution |
|---|---:|---|---|
| `oconnor_ott_2011_initial.csv` | 49 | O'Connor & Ott (2011), ApJ 730, 70 (`arXiv:1010.5550`), Table 1 | Numerical table facts transcribed from OA preprint |
| `oconnor_ott_2011_nonrot.csv` | 45 | O'Connor & Ott (2011), `arXiv:1010.5550`, Table 2 (180 GR1D runs) | Numerical table facts transcribed from OA preprint |
| `oconnor_ott_2011_rotating.csv` | 56 | O'Connor & Ott (2011), `arXiv:1010.5550`, Table 4 (rotating GR1D runs) | Numerical table facts transcribed from OA preprint |
| `ertl_2016_calibration.csv` | 5 | Ertl et al. (2016), ApJ 818, 124 (`arXiv:1503.07522`), Tables 1 & 2 | Numerical table facts transcribed from OA preprint |
| `schneider_2020_progenitors.csv` | 6 | da Silva Schneider et al. (2020), ApJ 894, 4 (`arXiv:2001.10434`), Table 1 | Numerical table facts transcribed from OA preprint |
| `maltsev_2025_3d_catalog.csv` | 29 | Maltsev et al. (2025), `arXiv:2503.23856v3`, Tables A.1 & A.2 | Numerical table facts transcribed from OA preprint |
| `maltsev_2025_mco_recipes.csv` | 18 | Maltsev et al. (2025), `arXiv:2503.23856v3`, Tables 3–6 | Numerical table facts transcribed from OA preprint |
| `burrows_fornax_3d_catalog.csv` | 27 | Burrows, Wang & Vartanyan (2025), `arXiv:2412.07831v2`, Table 1; Karim, Burrows & Vartanyan (2026), `arXiv:2608.18198v2`, Table 1 | Numerical table facts transcribed from OA preprints |
| `eos_cross_study_benchmarks.csv` | 39 | Cross-study compilation from `arXiv:1010.5550`, `2001.10434`, `2602.09025v2`, `2605.01405`, `2608.05582v1` | Numerical table/prose facts cited individually by row |
| `patton_sukhbold_2020_grid.csv` | 3,496 | Patton & Sukhbold (2020), MNRAS 499, 2803; Zenodo `10.5281/zenodo.3839747` | **CC-BY-4.0** (merged `(M_CO, X_C)` grid) |

Exact SHA-256 digests of the local source archives used during curation are
recorded in `data/provenance.json`.
