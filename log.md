# Iteration & Caught-Issue Log (`PC-012791`)

All iterations were logged honestly during curation and resolved prior to final certification:

1. **Regex escaping in offline LaTeX extractor (`extract_local_sources.py`):**
   - Initial table-count assertion expected 44 rows for O'Connor & Ott (2011) Table 2; actual count in `arXiv:1010.5550` is **45** (`180` non-rotating GR1D runs). Fixed assertion.
   - Initial non-greedy `\begin{tabular}.*?\label{Tab:...}` matched earlier tables in `arXiv:2503.23856v3`, yielding 37 rows instead of 29. Replaced with `extract_tabular_around_label()` scoping strictly inside each `\begin{table}...\end{table}` block. Verified exact count `29` (`8` Garching + `21` Monash).
   - Initial `clean_tex_num()` replaced `\cdot` before `\cdots`, corrupting censored `...` entries in `oconnor_ott_2011_nonrot.csv` into `*s`. Reordered replacements so `\ldots`, `\cdots`, `\nodata` are handled first; validated `bad_nums = 0` across all 10 CSV files (3,775 total rows).
   - Switched `csv.writer`/`csv.DictWriter` to explicit Unix LF line terminator (`\n`).

2. **Preliminary mental-arithmetic error caught before writing prose:**
   - Initial quick mental count of Maltsev+2025's missed failed SNe on the 29-model 3D catalog temporarily misstated `2/4` (`71.0%` balanced accuracy); programmatic confusion-matrix output caught immediately that Maltsev+2025 correctly identifies **`3/4`** failed SNe (`s40`, `u75`, `z100`; misses `s14`) and `22/25` exploding SNe (misses `z40`, `z85`, `m39`), giving **`balanced accuracy = 0.8150`**, `TPR_fail = 0.750`, `TNR_explode = 0.880`, `MCC = +0.5363`. All reported values come strictly from `results/summary.json`.

3. **Self-matching leak regex in `verify.sh`:**
   - Literal sensitive tokens inside `verify.sh`'s leak-scan regex would match `verify.sh` itself; split tokens with string concatenation so the scan accurately checks every tracked file without false positives.

4. **Slurm job `63951285` (`results/` directory creation order):**
   - Shell redirection `> results/check_output.txt` ran before Python created `results/`. Added `mkdir -p results` before running `verify.sh`.

5. **Slurm job `63951373` (`SymPy` derivative syntax):**
   - `sp.diff(sp.log(t_pl), sp.log(lam_sym))` raised `ValueError` in SymPy 1.14. Replaced with `sp.diff(sp.log(t_pl), lam_sym) * lam_sym`, and added `.doit()` on the Leibniz-rule check for Theorem 2.

6. **Slurm job `63951420` (`tamper_suite.py` `T11_flip_3D_catalog_label`):**
   - Initial `15/16` result: flipping `Monash:s14` passed because invariant #8 checked only the precomputed JSON summary without cross-checking CSV label counts directly against `summary.json` (and `s14` was tested inside `check_cert` only when it appeared as a witness vertex — wait, `s14` *was* a witness vertex, so why did `T11` pass? Actually the initial CSV mutation matched `s14` after `s40`, wait: `Garching,s40,0,` appeared first on line 8, and `Garching:s40` is *not* an active witness vertex in any of the 5 Farkas certificates!). Tightened invariant #8 to cross-check CSV explosion/failure counts directly against `summary.json`'s `TN`/`FN` baseline counts so flipping **any** of the 29 labels is rejected (`TAMPER_TESTS_REJECTED=16/16`).

7. **Subset naming precision:**
   - The subset excluding `z*` (Pop III) and `m*` (rotating) in `maltsev_2025_3d_catalog.csv` contains 20 models — including `Garching:u75` (`10^-4 Z_sun`), so it is accurately labeled "non-Pop-III, non-rotating (20 models, incl. `u75`)" rather than "solar-only". The complete non-Pop-III, non-rotating subset used in the 2D Ertl separability test has 18 models (3 failed: `s14, s40, u75`; 15 exploding), and all 4 Farkas witness vertices (`s14, s20, s15s7b2, s18`) are solar-metallicity non-rotating stars.

8. **Revision-1 corrections (addressing review comment `8108243978`):**
   - **Swapped `(k_1, k_2)` bug fixed (`scripts/verify_all.py`):** Rev0 called `maltsev_predict_fail(..., 0.005, 0.420)` positionally with signature `(k_slope, k_int)`, accidentally passing Eq. (6)'s intercept `0.005` as slope and slope `0.420` as intercept to produce `417` flips (and line 690 also swapped them). Made `k_slope` and `k_int` keyword-only, corrected the call for paper Eq. (6) verbatim (`mu_4 < k_1 + k_2 * mu_4 * M_4`, `k_int = 0.005`, `k_slope = 0.420`), and verified that only **4 / 3,496 cores (`0.11%`)** flip vs. Zenodo `v1.1.0` (`k_int = 0.005`, `k_slope = 0.421`): `(6.0, 0.11), (6.8, 0.12), (6.9, 0.12), (8.4, 0.14)`. Added an independent regression check and adversarial tests `T17_swap_eq6_k1_intercept_regression` and `T18_corrupt_E1_MCO_window` in `scripts/tamper_suite.py` (`TAMPER_TESTS_REJECTED=18/18`).
   - **Erratum `E1` conclusion corrected (`proof.md`, `README.md`, `scripts/verify_all.py`):** At $X_{\mathrm{O,ej}} = 0.7$, $7.931337\,M_\odot$ is the **ejecta mass $M_{\mathrm{ej}}$**, not $M_{\mathrm{CO}}$. Applying Eq. (13) (`eq:mco-mej`, $M_{\mathrm{CO}} \simeq M_{\mathrm{rem}} + M_{\mathrm{ej}}$) with Maltsev+2025's $1.2\,M_\odot$ NS (§3.3.4) yields $M_{\mathrm{CO}} \gtrsim 9.131337\,M_\odot$ ($\approx 9.1\,M_\odot$; vs. $10.1\,M_\odot$ from `6.23/0.7`), which lies **inside** the $(8.4, 12.4)\,M_\odot$ window and does **not** fall below $8.4\,M_\odot$ or resolve tension with Mandel & Müller (2020) $M_4^* = 8.0\,M_\odot$. Retained the oxygen-mass arithmetic mismatch (`+28.89%` at `0.5`, `+12.21%` at `0.7`) and corrected equation numbers against `arXiv:2503.23856v3` (`Eq:mu4` = Eq. 6, `eq:logLmco` = Eq. 12, `eq:mco-mej` = Eq. 13, `eq:sc` = Eq. 14, `eq:xoj` = Eq. 15).
   - **Prior-work credits & heuristic downgrade (`proof.md`, `README.md`, `scripts/verify_all.py`):** Explicitly credited Maltsev et al. (2025, Fig. 6) for applying Ertl (Ertl+2020 `W20`) and their own criteria to the Patton & Sukhbold (2020) grid, and (§§3.2.1–3.2.2) for reporting `86%` accuracy (`4/29` errors), `90%` (`3/29` errors) for $\xi_{2.5} > 0.38 \pm 0.01$, and qualitative 2D Ertl non-separability. Downgraded former Theorem 2 to **Heuristic Decomposition 2 (`H2`)** (`is_theorem: false`, `establishes_channel_range_shifts: false`), noting its heating, revival-time, and binding-energy derivatives are not measured.
   - **Re-verification (Slurm CPU job `63980410`):** Double-run `verify.sh` byte-identical (`results/check_output.txt` SHA-256 `1390c952b7743f0e69e41a2b6695a55a0ea6d4d9f95890319f8fa2c7445cb27f`, `results/summary.json` SHA-256 `53c5c5625dd2d4b83b8a28a1926d7316abbfb6e3de673f305bdb8547f340ecac`, `TAMPER_TESTS_REJECTED=18/18`, `PYC_COUNT=0`, `LEAK_HITS=0`).
