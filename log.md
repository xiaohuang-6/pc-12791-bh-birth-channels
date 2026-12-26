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
