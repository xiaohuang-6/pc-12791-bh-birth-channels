# PC-12791: Stellar Black-Hole Birth Channels — Algebraic Theorem, OO11 Refinements, Separability Proofs, EOS Comparisons & Literature Errata

Public, fully reproducible direct-physics contribution to **Physics Commons problem `PC-012791` (`PC-12791`)**:
*Which progenitors follow each stellar black-hole birth channel?* (`astrophysics`, `partially_resolved`).

> **Scope note:** Strictly classified as a **partial result**. This repository performs **no new 3D radiation-hydrodynamics simulations** and does not audit any synthetic toy script. It advances the open physics core directly using open-access primary literature (2011–2026), the CC-BY-4.0 Patton & Sukhbold (2020) KEPLER progenitor grid (3,496 models), exact symbolic/rational proofs (`SymPy`, `fractions.Fraction`), outward-rounded 120-bit interval arithmetic (`python-flint` Arb), and exact small-sample statistics.

## Key Results

1. **OO11 Eq. (13) Refinement, Heuristic EOS Decomposition & Algebraic Theorem (`SymPy` + 120-bit Arb):**
   - **R1 (reproduction & extension of O'Connor & Ott 2011 Eq. 13; formerly T1):** O'Connor & Ott (2011, `arXiv:1010.5550`, Eqs. 12–13) already derived `t_ff = 0.241 * xi_2.5^(-3/2) s`. What we add are the extra Arb digits (`A_ff(2.5 Msun) = [0.241039973468 +/- 1.18e-13] s`, IAU 2015 `GM_sun`), four other mass coordinates (`1.00, 1.75, 2.00, 3.00 Msun`), symbolic equality with the mean-density form, and the elasticity `d ln t_BH / d ln lambda = -b` paired with 6 progenitors shared by `arXiv:2001.10434` (pre-SN) and `arXiv:1010.5550` (core bounce): `lambda = xi_2.5^bounce / xi_2.5^pre` rises strictly monotonically from `1.000` (`s50WH07`) to `1.303754` (`+30.38%`, `u75WHW02`), shifting power-law collapse-time predictions by up to `-35.3%` (`b = 1.643`).
   - **H2 (Heuristic Leibniz-rule decomposition, formerly T2):** Schematically organizes two opposing EOS effects seen in published simulations — stiffening / lowering `m*` delays GR collapse (`s40WH07`: `t_BH(DD2)/t_BH(SFHo) = 1.775862`, `s40S16`: `TM1e/TM1m = 1.609375`), yet weakens neutrino heating (`s9.0` 3D: `E_DD2/E_SFHo = 0.650407`) and flips 3D `s18.5` from an exploding NS (`SFHo`, `1.854 Msun`) to a **failed explosion (`DD2`)** (`arXiv:2602.09025v2`). Because the heating, revival-time, and binding-energy derivatives are not measured, H2 is a **heuristic decomposition**, not a theorem establishing how channel progenitor ranges shift.
   - **T3 (Algebraic hyperbola equivalence):** Maltsev et al. (2025)'s "reversed Ertl" condition `mu_4 < k_1 + k_2 * mu_4 * M_4` (Eq. 6; `k_1 = 0.005` intercept, `k_2 = 0.420` slope, vs. `k_slope = 0.421, k_int = 0.005` in Zenodo `v1.1.0`) is algebraically identical for `mu_4 > 0` to `M_4 > 1000/421 - 5/(421 * mu_4)` (asymptote `2.3752969 Msun`, vs `50/21 = 2.3809524 Msun` for `0.420`).

2. **Exact Zero-Float Farkas Inseparability Certificates (`fractions.Fraction`):**
   - Across the 28/27 complete 3D Garching+Monash CCSN models (`arXiv:2503.23856v3`), **failed vs. exploding outcomes are provably linearly inseparable** in 2D `(mu_4 M_4, mu_4)` — even when restricted to solar-metallicity non-rotating stars (`Monash:s14` lies exactly inside the triangle of `Garching:s20`, `Monash:s15s7b2`, and `Monash:s18` with exact rational weights `12/41, 22/41, 7/41`) — and remain linearly inseparable in 2D `(xi_2.5, s_c)`, 2D `(mu_4 M_4, M_CO)`, 3D `(xi_2.5, mu_4 M_4, mu_4)`, **and the full 5D pre-SN space `(M_CO, xi_2.5, s_c, mu_4 M_4, mu_4)`** (sharpening Maltsev et al.'s qualitative 2D observation into exact rational proofs).
   - Maltsev et al. (2025, §§3.2.1–3.2.2) already reported `86%` accuracy (`4/29` errors) for their scheme and `90%` (`3/29` errors) for `xi_2.5 > 0.38 +/- 0.01`; new here are the exact confusion-matrix metrics (`Maltsev+25`: `25/29 = 86.21%`, `bal = 0.8150`, `MCC = +0.5363`, McNemar `p = 1.0` vs. always-explode; `xi_2.5 > 0.380`: `26/29 = 89.66%`, `bal = 0.8350`, `MCC = +0.6116`; CP95 CIs, 1D AUROCs), plus Ertl+2016 `w18.0`/`n20.0` evaluated at pre-SN (`16/29`, `17/29`).
   - Across the 27 3D FORNAX models (`arXiv:2412.07831v2` + `2608.18198v2`), **Channel 4 ("silent") BH formers (`12.25`, `14`) have exact AUROC `< 0.5`** (`xi_1.75`: `31/84 = 0.3690`; `xi_2.5`: `7/20 = 0.3500`), proving why any monotone compactness cutoff misses Channel 4.

3. **Re-Analysis of O'Connor & Ott (2011) (180 non-rot + 56 rot GR1D runs) & Patton & Sukhbold (2020) (3,496 KEPLER cores):**
   - Certified 120-bit Arb power-law fits across `LS180`, `LS220`, `LS375`, `HShen` with LOFO-CV (`6.6%–10.2%` median rel. error), 3.5 s boundary shifting from `0.132` (`LS180`) to `0.365` (`LS375`), explicit Table 2 `LS375`-vs-`HShen` pairings (`t_LS375 < t_HShen` for `s80LC06A` & `s120LC06A`; `M_g,LS375 < M_g,HShen` for `u75WHW02`; building on OO11 lines 1163–1174's explanation of GR thermal destabilization in `LS375`), and exact Table 4 percentages/slopes quantifying the opposite `LS375` rotation trend already reported in O'Connor & Ott (2011, §5.2, printed `LS357`): `u40WHW02` `-16.26%` (slope `-0.05937 s/j`) vs `+16.98%` to `+39.89%`.
   - Maltsev et al. (2025, Fig. 6) already applied Ertl (using Ertl+2020 `W20`) and their own criteria to the PS20 grid; quantifying all 3,496 real KEPLER cores (`M_CO in [2.5, 10.0] Msun`, `X_C in [0.05, 0.50]`) across all 5 Ertl+2016 calibrations shows failed-SN fractions spanning `4.8x` (`13.6%` Maltsev+2025 mid-`s_c` vs `65.1%` Ertl `w18.0`; Cohen's `kappa = 0.155628`), `806/3496` (`23.1%`) `s_c`-sensitive cores, and **`4/3496` (`0.11%`)** flips between paper Eq. (6) verbatim (`k_1=0.005` intercept, `k_2=0.420` slope) and Zenodo `v1.1.0` (`k_slope=0.421, k_int=0.005`).

4. **9 Verified Primary-Literature Errata & Discrepancies (`E1–E9`):** Including a `+28.9%` / `+12.2%` oxygen-mass inversion discrepancy in `arXiv:2503.23856v3` Eq. (14) (`eq:sc`), giving ejecta mass `M_ej = 7.931 Msun` (vs. `8.9 Msun`) and — upon adding the paper's `1.2 Msun` NS remnant via Eq. (13) (`M_CO = M_rem + M_ej`) — `M_CO ~= 9.131 Msun`, which remains **inside** the `(8.4, 12.4) Msun` window (does not fall below `8.4` or resolve tension with Mandel & Müller 2020 `M_4* = 8.0 Msun`); asymmetric error-bar error for `N6946-BH1` (Eq. 12); `12.3` vs `12.4 Msun` Table 4 vs global-claim mismatch; `k_1/k_2` symbol-label swap & `0.420` vs `0.421` Zenodo mismatch (Eq. 6); `3987` vs `3897` typo; and `arXiv:2605.01405` caption inconsistencies.

## Reproducibility

```bash
./verify.sh
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `python-flint`. Runs `scripts/verify_all.py`, checks all 19 adversarial tamper tests via `scripts/tamper_suite.py` (including regression checks on Eq. (6)'s `k_1 = 0.005` intercept, E1's `M_CO ~= 9.131 Msun` window check, and R1's OO11 Eq. (13) attribution guard), verifies `PYC_COUNT=0` and `LEAK_HITS=0`, and produces deterministic stdout matching `results/check_output.txt`.

## Contents

- `proof.md` — Complete mathematical proofs, tables, certified numbers, errata register, and honest limitations.
- `scripts/verify_all.py` — Self-contained verification engine (SymPy, 120-bit Arb, exact `Fraction` Farkas certificates).
- `scripts/tamper_suite.py` — 19 adversarial tamper tests (`TAMPER_TESTS_REJECTED=19/19`).
- `scripts/extract_local_sources.py` — Offline extraction script used during curation (not invoked by `verify.sh`).
- `data/` — Derived CSV tables + `provenance.json` (no copyrighted `.tex`/tarballs redistributed).
- `results/summary.json`, `results/check_output.txt` — Certified machine-readable output & deterministic verification log.
- `manifest.json` — SHA-256 checksums of repository files.
- `trace/events.jsonl` — Structured research and verification trace.
- `log.md` — Transparent log of iterations and caught bugs fixed prior to certification.

## License

- Code (`scripts/`, `verify.sh`): Apache-2.0
- Prose, documentation, and derived data summaries: CC BY 4.0 (including `data/patton_sukhbold_2020_grid.csv`, derived from Zenodo `10.5281/zenodo.3839747`, CC BY 4.0).
