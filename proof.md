# Algebraic Theorem, OO11 Refinements, Separability Proofs, EOS Comparisons, and Primary-Literature Errata for Stellar Black-Hole Birth Channels (PC-012791)

**Status:** Partial result (direct-physics track; no new 3D radiation-hydrodynamics simulations).
**Author:** Xiao Huang (Duke University, ORCID `0000-0002-8680-7029`).
**Verification command:** `./verify.sh` (deterministic single-thread CPU; `SymPy`, 120-bit `python-flint` Arb, exact `fractions.Fraction` dual certificates, and 19/19 adversarial tamper rejections).

---

## 1. Scope and Physics Context

Physics Commons problem `PC-012791` asks: *Which birth masses and structures at the onset of collapse lead to each stellar black-hole (BH) birth channel seen in simulations — stalled-shock ("silent") failed supernovae (Channel 4), aborted explosions (Channel 3), simultaneous explosion + infall BH supernovae / BHSNe (Channel 1), and delayed late-time fallback onto a neutron star (Channel 2) — and how do infall and the hot nuclear equation of state (EOS) shift those progenitor ranges?*

Rather than constructing an unvalidated semi-analytic digitization model, we establish one exact algebraic theorem (`T3`), one high-precision reproduction and extension of O'Connor & Ott (2011) Eq. (13) (`R1`, formerly labeled Theorem 1), one heuristic Leibniz-rule decomposition (`H2`, formerly labeled Theorem 2), zero-float linear-separability proofs, calibrated statistical benchmarks, and primary-literature audits directly on **machine-readable open-access primary data (2011–2026)**:

1. **O'Connor & Ott (2011)** (`arXiv:1010.5550`, Tables 1, 2, 4): 49 progenitors, **180 non-rotating GR1D runs** ($45 \times 4$ EOSs: `LS180`, `LS220`, `LS375`, `HShen`), and **56 rotating GR1D runs**.
2. **Ertl et al. (2016)** (`arXiv:1503.07522`, Tables 1 & 2): 5 calibrated neutrino-engine separation curves $y_{\mathrm{sep}}(x) = k_1 x + k_2$ with $x = M_4 \mu_4$, $y = \mu_4$.
3. **da Silva Schneider et al. (2020)** (`arXiv:2001.10434`, Table 1 & §4): 6 pre-SN progenitors, 49-EOS Skyrme variations (`s_M`, `s_P`), and multi-EOS `s40WH07` benchmarks.
4. **Patton & Sukhbold (2020)** (Zenodo `10.5281/zenodo.3839747`, CC BY 4.0): complete **$76 \times 46 = 3{,}496$-model** KEPLER bare CO-core grid spanning $M_{\mathrm{CO}} \in [2.5, 10.0]\,M_\odot$ and $X_C \in [0.05, 0.50]$ with exact $(M_4, \mu_4, M_{\mathrm{Fe}}, \xi_{2.5})$.
5. **Burrows, Wang & Vartanyan (2025)** (`arXiv:2412.07831v2`, Table 1) merged with **Karim, Burrows & Vartanyan (2026)** (`arXiv:2608.18198v2`, Table 1): **27 long-term 3D FORNAX(+FLASH) simulations** (21 NS, 2 Channel 1, 1 Channel 2, 1 Channel 3, 2 Channel 4).
6. **Maltsev et al. (2025)** (`arXiv:2503.23856v3`, Tables 3–6, A.1, A.2 + Zenodo `10.5281/zenodo.15350140`): **29 3D Garching+Monash simulations** (25 exploding, 4 failed) and exact `explod_crit` logic.
7. **2026 EOS & 2D/3D benchmarks:** **Rusakov, Burrows, Wang & Vartanyan (2026)** (`arXiv:2602.09025v2`: 3D `SFHo` vs. `DD2` at $9$ and $18.5\,M_\odot$), **Eggenberger Andersen et al. (2026)** (`arXiv:2605.01405`: 23 2D SFHo models, 18 BHSNe, paired 2D/3D `m39` with `SRO 0.95`), and **Sumiyoshi, Togashi & Furusawa (2026)** (`arXiv:2608.05582v1`: RMF `TM1m` vs. `TM1e` at $40\,M_\odot$).

---

## 2. OO11 Eq. (13) Reproduction/Extension, Heuristic EOS Decomposition, and Algebraic Theorem (`SymPy` and 120-bit Arb)

### R1 (formerly Theorem 1) — High-Precision Reproduction & Extension of O'Connor & Ott (2011) Eq. (13) and Pre-SN vs. Bounce Compactness Distortion

> **Prior-work credit:** O'Connor & Ott (2011, `arXiv:1010.5550`, Eqs. 12–13) already derived the Newtonian shell free-fall scaling $t_{\mathrm{ff}}^{2.5\,M_\odot} = 0.241\,(\xi_{2.5})^{-3/2}\,\mathrm{s}$. This is **not** a new theorem. What we **add** here are: (i) a 120-bit Arb enclosure with extra significant digits under IAU 2015 $GM_\odot$, (ii) evaluation at four additional mass coordinates ($1.00, 1.75, 2.00, 3.00\,M_\odot$), (iii) a symbolic `SymPy` equality check against the mean-density free-fall form $\sqrt{3\pi/(32 G \bar{\rho})}$, and (iv) the differential elasticity $-b$ paired with the 6-model pre-SN (`arXiv:2001.10434`) vs. bounce (`arXiv:1010.5550`) compactness distortion table.

For compactness $\xi_M = (M / M_\odot) / (R(M)/1000\,\mathrm{km})$, the Newtonian free-fall time from rest of a spherical mass shell enclosing mass $M$ satisfies (symbolically verified identically to $\sqrt{3\pi/(32 G \bar{\rho})}$):
$$t_{\mathrm{ff}}(M) = \frac{\pi}{2}\sqrt{\frac{R^3}{2 G M}} = A_{\mathrm{ff}}(M)\,\xi_M^{-3/2}, \qquad A_{\mathrm{ff}}(M) = \frac{\pi}{2}\sqrt{\frac{R_0^3}{2 G M_\odot}}\,\frac{M}{M_\odot},$$
with $R_0 = 10^6\,\mathrm{m}$ and IAU 2015 nominal $G M_\odot = 1.3271244 \times 10^{20}\,\mathrm{m^3\,s^{-2}}$. Certified 120-bit Arb values:

| $M\ [M_\odot]$ | $A_{\mathrm{ff}}(M)\ [\mathrm{s}]$ (Arb enclosure) |
|---:|---|
| 1.00 | `[0.0964159893872 +/- 4.69e-14]` |
| 1.75 | `[0.168727981428 +/- 4.83e-13]` |
| 2.00 | `[0.192831978774 +/- 3.07e-13]` |
| **2.50** | **`[0.241039973468 +/- 1.18e-13]`** |
| 3.00 | `[0.289247968161 +/- 4.60e-13]` |

If bounce contraction shifts compactness by $\xi_M^{\mathrm{bounce}} = \lambda\,\xi_M^{\mathrm{pre}}$ ($\lambda = R_{\mathrm{pre}}/R_{\mathrm{bounce}} > 1$), any power-law BH-formation relation $t_{\mathrm{BH}} = A\,\xi_M^{-b}$ obeys the exact differential elasticity:
$$\frac{\partial \ln t_{\mathrm{BH}}}{\partial \ln \lambda} = -b.$$

Mixing pre-SN and core-bounce compactness values is therefore **not a negligible offset**. Across the 6 progenitors shared verbatim between `arXiv:2001.10434` (pre-SN, $t = t_0$) and `arXiv:1010.5550` (core bounce), $\lambda$ rises strictly monotonically with compactness (Spearman $\rho = 1.000$):

| Model | $\xi_{2.5}^{\mathrm{pre}}$ | $\xi_{2.5}^{\mathrm{bounce}}$ | $\lambda$ | Shift (%) | $\Delta \ln t$ ($b=1.643$) | $t^{\mathrm{bounce}}/t^{\mathrm{pre}}$ ($b=1.643$) |
|---|---:|---:|---:|---:|---:|---:|
| `s50WH07` | 0.221 | 0.221 | 1.000000 | +0.00% | 0.000000 | 1.0000 |
| `s25WH07` | 0.330 | 0.334 | 1.012121 | +1.21% | $-0.019795$ | 0.9804 |
| `z25WHW02` | 0.389 | 0.404 | 1.038560 | +3.86% | $-0.062164$ | 0.9397 |
| `s40WH07` | 0.544 | 0.599 | 1.101103 | +10.11% | $-0.158241$ | 0.8536 |
| `u40WHW02` | 0.638 | 0.719 | 1.126959 | +12.70% | $-0.196376$ | 0.8217 |
| `u75WHW02` | 0.879 | 1.146 | 1.303754 | **+30.38%** | $-0.435802$ | **0.6467** |

### Heuristic Decomposition 2 (formerly Theorem 2) — Leibniz-Rule Ansatz for Competing EOS Terms

> **Scope note:** This is a **heuristic Leibniz-rule decomposition**, *not* a proved theorem on how channel progenitor ranges shift. `SymPy` certifies only the calculus identity below; the neutrino-heating derivative $\int \partial_\theta \dot{Q}_{\mathrm{net}}\,dt$, revival-time shift $\partial_\theta t_{\mathrm{rev}}$, and binding-energy shift $\partial_\theta E_{\mathrm{bind}}$ are **not measured** in the cited simulations, so the decomposition organizes opposing empirical observations conceptually and does **not** establish the magnitude or boundaries of channel shifts across progenitor mass.

Let a progenitor at fixed pre-SN structure evolve under an EOS parameter $\theta$ (where increasing $\theta$ stiffens the nuclear/thermal EOS and lowers $m^*/m_n$, e.g., `SFHo` $\to$ `DD2` or `TM1m` $\to$ `TM1e`). Schematically, if the asymptotic net explosion energy at BH formation (or before infall truncation) is written as
$$E_{\mathrm{net}}(\theta) = \int_{t_{\mathrm{rev}}(\theta)}^{t_{\mathrm{BH}}(\theta)} \dot{Q}_{\mathrm{net}}(t; \theta)\,dt - E_{\mathrm{bind}}(\theta),$$
then by the Leibniz integral rule (identity checked symbolically in `SymPy`),
$$\frac{d E_{\mathrm{net}}}{d\theta} = \underbrace{\dot{Q}_{\mathrm{net}}(t_{\mathrm{BH}})\,\frac{\partial t_{\mathrm{BH}}}{\partial\theta}}_{\text{PNS survival window}} \underbrace{- \dot{Q}_{\mathrm{net}}(t_{\mathrm{rev}})\,\frac{\partial t_{\mathrm{rev}}}{\partial\theta}}_{\text{revival delay}} + \underbrace{\int_{t_{\mathrm{rev}}}^{t_{\mathrm{BH}}} \frac{\partial \dot{Q}_{\mathrm{net}}}{\partial\theta}\,dt}_{\text{heating variation}} - \frac{\partial E_{\mathrm{bind}}}{\partial\theta}.$$

**Empirical motivation (two opposing published EOS effects):**
1. **Low/intermediate-compactness examples (`s9.0`, `s18.5`; `arXiv:2602.09025v2`):** A stiffer, lower-$m^*$ EOS gives a more extended PNS, softer neutrino spectra, and weaker heating in 3D: for `s9.0` (`SFHo` $\to$ `DD2`), $E_{\mathrm{expl}}$ drops from $0.123$ to $0.080\,\mathrm{B}$ ($E_{\mathrm{DD2}}/E_{\mathrm{SFHo}} = 0.650407$, while $(\rho_{c,\mathrm{SFHo}}/\rho_{c,\mathrm{DD2}})^2 = (5.474/4.485)^2 = 1.489652$ vs. $E_{\mathrm{SFHo}}/E_{\mathrm{DD2}} = 1.537500$), and for **`s18.5` ($\xi_{2.5} = 0.31$), `SFHo` explodes to a $1.854\,M_\odot$ NS whereas `DD2` fails to explode**.
2. **High-compactness failed-SN examples (`s40`):** Lengthened PNS survival before GR collapse is directly measured: `s40WH07` `t_BH(DD2)/t_BH(SFHo) = 1.775862` (`arXiv:2001.10434`), `s40S16` `t_BH(TM1e)/t_BH(TM1m) = 1.609375` (`arXiv:2608.05582v1`), and `s40WW95` `t_BH(TM1e)/t_BH(TM1m) = 1.378049`.

**Qualitative takeaway for `PC-012791`:** This heuristic suggests that varying only $M_{\max}(s)$ (ignoring unmeasured changes in $\dot{Q}_{\mathrm{net}}$, $t_{\mathrm{rev}}$, and $E_{\mathrm{bind}}$) misses the sign of the 3D `s18.5` `SFHo` $\to$ `DD2` outcome change, without proving where channel progenitor ranges lie. Note also that the 2D $\to$ 3D dimensionality gap on `m39` (`SRO 0.95`, `arXiv:2605.01405`) is comparable in size to EOS shifts: $t_{\mathrm{BH}}^{\mathrm{3D}}/t_{\mathrm{BH}}^{\mathrm{2D,1x}} = 1.0/0.62 = 1.612903$ (and 2D $2\times$ resolution shifts $t_{\mathrm{BH}}$ by $0.50/0.62 = 0.806452$).

### Theorem 3 — Exact Hyperbola Equivalence of Maltsev et al. (2025)'s "Reversed Ertl" Line

Maltsev et al. (2025) (`arXiv:2503.23856v3`, Eq. (6), `Eq:mu4`) flag overlap-region progenitors as failed SNe when $\mu_4 < k_1 + k_2\,\mu_4 M_4$ with $(k_1, k_2) = (0.005, 0.420)$, i.e., intercept $k_{\mathrm{int}} = 0.005$ and slope $k_{\mathrm{slope}} = 0.420$ (whereas Zenodo `v1.1.0` keeps Ertl+2016's naming `k1=0.421` slope, `k2=0.005` intercept). Algebraically (`SymPy` verified identically), $\mu_4(1 - k_{\mathrm{slope}} M_4) < k_{\mathrm{int}}$, so for all $\mu_4 > 0$:
$$M_4 > \frac{1}{k_{\mathrm{slope}}} - \frac{k_{\mathrm{int}}}{k_{\mathrm{slope}}\,\mu_4}.$$
- **Zenodo `v1.1.0` (`k_slope = 421/1000`, `k_int = 5/1000`):** $M_4 > \frac{1000}{421} - \frac{5}{421\,\mu_4}$ (asymptote $\frac{1000}{421} \approx 2.3752969\,M_\odot$).
- **Paper rounded (`k_slope = 420/1000`, `k_int = 5/1000`):** $M_4 > \frac{50}{21} - \frac{1}{84\,\mu_4}$ (asymptote $\frac{50}{21} \approx 2.3809524\,M_\odot$, offset $+0.0056555\,M_\odot$).

Across $\mu_4 \in [0.10, 0.35]$, the Zenodo threshold varies only between $2.25653\,M_\odot$ and $2.34136\,M_\odot$ — showing mathematically that the "reversed" line acts nearly as a **constant Si/O-shell mass threshold $M_4 \approx 2.3\,M_\odot$**, which explains why its orientation opposes Ertl et al. (2016)'s $L_\nu$-vs.-$\dot{M}$ ram-pressure line.

---

## 3. O'Connor & Ott (2011) `45 × 4` Non-Rotating and `56` Rotating GR1D Matrix

All fits use 120-bit Arb normal equations on $\ln t_{\mathrm{BH}} = \ln A - b \ln \xi_{2.5}^{\mathrm{bounce}}$, with leave-one-family-out cross-validation (LOFO-CV) across `WW95`, `WHW02`, `LC06A`, `LC06B`, and `WH07`:

| EOS | Collapsed / Censored ($3.5\,\mathrm{s}$) | $A$ [s] ($\pm$ SE) | $b$ ($\pm$ SE) | $R^2_{\log\text{-}\log}$ | LOFO Med. Err. | $\xi_{2.5}^{\mathrm{crit}}(3.5\,\mathrm{s})$ (param.) | Nonparam. Bracket | $M_{g,\max}\ [M_\odot]$ |
|---|---:|---|---|---|---|---|---|---|
| `LS180` | 43 / 2 | `0.22219` (0.01125) | `1.36027` (0.04259) | 0.96136 | 9.12% | `0.13176` | `[0.127, 0.143]` | 1.934–2.449 |
| `LS220` | 37 / 8 | `0.27526` (0.01101) | `1.50275` (0.03777) | 0.97837 | 8.01% | `0.18413` | `[0.185, 0.204]` | 2.104–2.498 |
| `HShen` | 24 / 21 | `0.58315` (0.02356) | `1.46204` (0.05351) | 0.97138 | 6.60% | `0.29354` | `[0.288, 0.322]` | 2.444–2.791 |
| `LS375` | 17 / 28 | `0.60306` (0.04544) | `1.74646` (0.13441) | 0.91841 | 10.21% | `0.36535` | `[0.369, 0.383]` | 2.650–2.775 |

**Table 2 cross-EOS `LS375`-vs.-`HShen` comparisons (quantifying `arXiv:1010.5550` Table 2):**
O'Connor & Ott (2011, lines 1163–1174) already identified and explained the destabilizing GR thermal mass-energy effect in the very stiff `LS375` EOS relative to its cold counterpart. Adding explicit cross-EOS `LS375`-vs.-`HShen` pairings from their Table 2:
- Across 17 models collapsing under both `LS375` and `HShen`, $t_{\mathrm{BH}}(\mathrm{LS375})/t_{\mathrm{BH}}(\mathrm{HShen})$ falls sharply with compactness (Spearman $\rho = -0.889706$, $p = 1.75 \times 10^{-6}$), dropping below unity in 2 models: `s80LC06A` ($\xi_{2.5}=0.628$: $1.075$ vs. $1.083\,\mathrm{s}$, ratio $0.992613$) and `s120LC06A` ($\xi_{2.5}=0.905$: $0.661$ vs. $0.728\,\mathrm{s}$, ratio $0.907967$).
- Gravitational mass at collapse satisfies $M_{g,\max}(\mathrm{LS375}) < M_{g,\max}(\mathrm{HShen})$ in **`u75WHW02`** ($\xi_{2.5}=1.146$): $2.775$ vs. $2.791\,M_\odot$ ($\Delta = -0.016\,M_\odot$).
- Similarly, across 37 paired `LS220`/`LS180` collapses, $t_{\mathrm{BH}}(\mathrm{LS220})/t_{\mathrm{BH}}(\mathrm{LS180})$ compresses monotonically with $\xi_{2.5}$ (Spearman $\rho = -0.935562$, $p = 2.15 \times 10^{-17}$).

**Quantifying the opposite `LS375` rotation trend reported by O'Connor & Ott (2011, §5.2):**
O'Connor & Ott (2011, `arXiv:1010.5550`, §5.2, lines 1758–1762, where `LS375` is printed as `LS357`; see erratum `E8`) **already reported** that rotating `LS375` models form BHs faster with increasing $j_{16,\infty}$ — opposite to `LS180`, `LS220`, and `HShen`. What we **add** from their Table 4 are the exact percentage changes, linear slopes $dt_{\mathrm{BH}}/dj_{16,\infty}$, and strict-monotonicity checks (`u40WHW02`, $j_{16,\infty} = 0.5\text{--}3.0$):
- `LS180`: $+39.89\%$ (strictly increasing, slope $+0.05629\,\mathrm{s}/j$)
- `LS220`: $+20.66\%$ (strictly increasing, slope $+0.03554\,\mathrm{s}/j$)
- `HShen`: $+16.98\%$ (strictly increasing, slope $+0.05794\,\mathrm{s}/j$)
- **`LS375`**: **$-16.26\%$** (strictly *decreasing* across all 6 spins: $0.941 \to 0.788\,\mathrm{s}$, slope $-0.05937\,\mathrm{s}/j$; same negative sign in `u50WHW02`: $-3.71\%$, and `u60WHW02`: $-3.46\%$).

*Caveat:* `LS180` and `LS375` are excluded by modern nuclear/NICER constraints, and these GR1D runs enforce 1D spherical symmetry (no shock revival / convection). They serve as controlled upper-bracket EOS diagnostics complementing modern `SFHo`/`DD2`/`TM1e`/`TM1m` comparisons (Table in `data/eos_cross_study_benchmarks.csv`).

---

## 4. Patton & Sukhbold (2020) 3,496-Core KEPLER Landscape

**Prior work credit:** Maltsev et al. (2025, `arXiv:2503.23856v3`, Fig. 6 / `fig:ps20-s2123`) already applied both Ertl et al. (using the updated Ertl+2020 `W20` calibration) and their own `explod_crit` criteria to the Patton & Sukhbold (2020) grid, visually contrasting the two landscapes. What is **new** here is the exact quantitative tabulation on all $76 \times 46 = 3{,}496$ KEPLER cores (`data/patton_sukhbold_2020_grid.csv`, CC BY 4.0) across all five Ertl+2016 Table 2 calibrations (`w15.0`, `w18.0`, `w20.0`, `s19.8`, `n20.0`) and three $\xi_{2.5}$ cuts, exact $s_c$-unknown interval bounds (without imputing absent $s_c$), fallback-eligible counts, pairwise Cohen's $\kappa$, non-monotonic $X_C$-row counts, and the `0.420`-vs.-`0.421` parameter audit:

| Criterion | Failed Count | Failed Frac. | Missing-RSG `[6.0, 7.8]` ($n=874$) | Non-Mono. $X_C$ Rows ($\ge 2$ transitions / 46) |
|---|---:|---:|---:|---:|
| `Ertl w20.0` | 2,526 | 0.7225 | 667 (0.7632) | 41 |
| `Ertl w15.0` | 2,315 | 0.6622 | 623 (0.7128) | 43 |
| `Ertl w18.0` | 2,277 | 0.6513 | 608 (0.6957) | 43 |
| `Ertl s19.8` | 2,032 | 0.5812 | 537 (0.6144) | 43 |
| `Ertl n20.0` | 2,031 | 0.5810 | 544 (0.6224) | 43 |
| $\xi_{2.5} > 0.30$ | 1,228 | 0.3513 | 368 (0.4211) | 31 |
| $\xi_{2.5} > 0.38$ | 890 | 0.2546 | 265 (0.3032) | 27 |
| $\xi_{2.5} > 0.45$ | 609 | 0.1742 | 184 (0.2105) | 26 |
| `Maltsev+25` ($s_c = 1.05$) | 476 | 0.1362 | 175 (0.2002) | 20 |

**Exact $s_c$-unknown interval bounds for Maltsev+2025 (`explod_crit`):**
- `always_fail` across all $s_c$: **198** (`5.66%`); `always_explode` across all $s_c$: **2,492** (`71.28%`); **`s_c`-sensitive: 806 (`23.05%`)**; high-$s_c$ ($s_c = 1.25$) fail fraction: **28.72%**.
- **Fallback prerequisites** (`xi_2.5 >= 0.04`, above diagonal or `> 0.4`, `M_4/M_CO <= 0.6`): 1,437 cores total; **961 / 3,020 (`31.82%`)** of the `s_c = 1.05` exploding subset qualify as fallback-eligible.
- **Disagreement:** `Ertl w18.0` vs. `Maltsev+25 (mid s_c)` disagree on **1,801 / 3,496 cores** (Cohen's $\kappa = 0.155628$); a **$4.78\times$ spread** in predicted failed-SN fraction separates these two widely used prescriptions on the exact same pre-SN cores.
- **Parameter-convention sensitivity (`E4`):** 627 cores lie in $\mu_4 M_4 \in (0.247, 0.421)$. Inserting paper Eq. (6)'s printed `(k_1, k_2) = (0.005, 0.420)` verbatim into $\mu_4 < k_1 + k_2\,\mu_4 M_4$ (intercept `0.005`, slope `0.420`) flips only **4 / 3,496 cores (`0.11%`)** relative to Zenodo `v1.1.0` (`k1=0.421` slope, `k2=0.005` intercept): `(M_CO, X_C) = (6.0, 0.11), (6.8, 0.12), (6.9, 0.12), (8.4, 0.14)` (all fail under `0.421` and explode under `0.420`). Leaving the inequality **unreversed** (`mu_4 > 0.005 + 0.420*mu_4*M_4`) instead of reversed flips **3,482 / 3,496** raw line classifications (`3,228 / 3,496` against the full Zenodo rule). *(In rev0, `scripts/verify_all.py` had accidentally passed `0.005` as slope and `0.420` as intercept, spuriously yielding `417`; fixed via keyword-only arguments and regression-tested in `scripts/tamper_suite.py`.)*

*Epoch caveat:* Ertl et al. (2016) calibrated $(k_1, k_2)$ at central density $\rho_c = 5 \times 10^{10}\,\mathrm{g\,cm^{-3}}$ rather than at pre-SN infall onset; as quantified in `R1`, core contraction shifts these diagnostics monotonically with compactness, so the Ertl numbers on the PS20 pre-SN grid measure direct application of the criterion at $t = t_0$ (as commonly done in rapid BPS, e.g., `arXiv:2503.23856v3`).

---

## 5. Exact Zero-Float Farkas Inseparability Certificates and 3D Benchmarks

### 5.1 Garching + Monash 3D Catalog (`arXiv:2503.23856v3`, 29 Models: 25 Exploding, 4 Failed)

**Prior work credit:** Maltsev et al. (2025, §§3.2.1–3.2.2) already evaluated these 29 3D models and reported **86% accuracy (4/29 errors)** for their scheme, **90% accuracy (3/29 errors)** for a compactness threshold $\xi_{2.5}^{\mathrm{crit}} \simeq 0.38 \pm 0.01$, and qualitatively noted that no single standard Ertl+2016 line separates them. What is **new** below are the exact confusion-matrix metrics (balanced accuracy, Clopper–Pearson 95% CIs, MCC, McNemar $p$-values vs. the always-explode baseline, exact 1D AUROCs on $n=27$), the non-Pop-III/non-rotating subset check, and the **exact zero-float $\mathbb{Q}$-rational Farkas convex-hull intersection certificates** proving linear inseparability in 2D, 3D, and full 5D:

| Classifier | Correct / 29 | Acc. [CP95%] | Bal. Acc. | $\mathrm{TPR}_{\mathrm{fail}}$ [CP95%] | $\mathrm{TNR}_{\mathrm{exp}}$ | MCC | McNemar $p$ vs. maj. |
|---|---:|---|---:|---|---:|---:|---:|
| Always explode (majority) | 25/29 | 0.8621 [0.683, 0.961] | 0.5000 | 0.000 [0.000, 0.602] | 1.000 | 0.0000 | — |
| `xi_2.5 > 0.380` | **26/29** | **0.8966** [0.726, 0.978] | **0.8350** | 0.750 [0.194, 0.994] | 0.920 | **+0.6116** | 1.000 |
| `Maltsev+25` (`0.421` & `0.420`) | 25/29 | 0.8621 [0.683, 0.961] | 0.8150 | 0.750 [0.194, 0.994] | 0.880 | +0.5363 | 1.000 |
| `xi_2.5 > 0.300` / `0.350` | 25/29 | 0.8621 [0.683, 0.961] | 0.8150 | 0.750 [0.194, 0.994] | 0.880 | +0.5363 | 1.000 |
| `xi_2.5 > 0.450` | 25/29 | 0.8621 [0.683, 0.961] | 0.7100 | 0.500 [0.068, 0.932] | 0.920 | +0.4200 | 1.000 |
| `MM20 M_CO > 7` / `8`, `F12 rapid` | 24/29 | 0.8276 [0.642, 0.942] | 0.7950 | 0.750 [0.194, 0.994] | 0.840 | +0.4754 | 1.000 |
| `Ertl n20.0` / `s19.8` | 17/29 | 0.5862 [0.389, 0.765] | 0.7600 | 1.000 [0.398, 1.000] | 0.520 | +0.3606 | 0.0768 |
| `Ertl w18.0` | 16/29 | 0.5517 [0.357, 0.736] | 0.7400 | 1.000 [0.398, 1.000] | 0.480 | +0.3361 | 0.0490 |
| `Ertl w15.0` / `w20.0` | 15/29 | 0.5172 [0.325, 0.706] | 0.7200 | 1.000 [0.398, 1.000] | 0.440 | +0.3127 | 0.0309 |

- Maltsev+2025's 4 misses are `z40`, `z85`, `m39` (false-positive failures) and `s14` (missed failure); `y20` and `z100` trigger the conflict branch. Excluding Pop III (`z*`) and rotating (`m*`) models ($n=20$, 3 failed incl. `u75`), Maltsev+2025 and the single-parameter cut `xi_2.5 > 0.450` produce **identical** scores: `19/20` (`bal = 0.8333`, `MCC = +0.7935`, McNemar $p = 0.50$ vs. majority `17/20`).
- **Exact 1D AUROCs ($n=27$ complete models, 4 failed vs. 23 exploding):** `mu_4 M_4`: `20/23 = 0.8696` ($p=0.0222$); `xi_2.5`: `39/46 = 0.8478` ($p=0.0275$); `mu_4`: `39/46 = 0.8478` ($p=0.0315$); `M_CO`: `77/92 = 0.8370` ($p=0.0373$); `s_c`: `35/46 = 0.7609` ($p=0.1082$).

**Exact $\mathbb{Q}$-rational Farkas convex-hull intersection certificates (`separable = False` verified with zero floats in `fractions.Fraction`):**
1. **2D Ertl plane $(\mu_4 M_4, \mu_4)$, 18 non-Pop-III non-rotating models (3 failed `s14, s40, u75`; 15 exploding; note all 4 witness stars below are solar-metallicity non-rotating):**
   $$\left(\frac{47}{200},\frac{147}{1000}\right)_{\text{Monash:s14}} = \frac{12}{41}\left(\frac{201}{1000},\frac{11}{100}\right)_{\text{Garching:s20}} + \frac{22}{41}\left(\frac{27}{125},\frac{3}{20}\right)_{\text{Monash:s15s7b2}} + \frac{7}{41}\left(\frac{353}{1000},\frac{201}{1000}\right)_{\text{Monash:s18}}.$$
   No affine line in $(\mu_4 M_4, \mu_4)$ can separate even the restricted solar-metallicity non-rotating subset.
2. **2D Ertl plane (all 28):** `Monash:s14` lies in `conv({s15s7b2: 17903/33676, m15b2: 3578/8419, z40: 1461/33676})`.
3. **2D $(\xi_{2.5}, s_c)$ (all 27):** `Monash:s14` lies in `conv({z9.6: 1526255/8130084, s11.5: 1385075/2032521, z85: 1063529/8130084})`.
4. **2D $(\mu_4 M_4, M_{\mathrm{CO}})$ (all 28):** `conv({s14, z100}) ∩ conv({s9.0, z40}) ≠ ∅` (exact denominator `277400209`).
5. **3D $(\xi_{2.5}, \mu_4 M_4, \mu_4)$ (all 27):** `conv({s14: 4127/44120, z100: 39993/44120}) ∩ conv({s18: 26431/66180, z40: 1147/5515, m39: 5197/13236}) ≠ ∅`.
6. **Full 5D $(M_{\mathrm{CO}}, \xi_{2.5}, s_c, \mu_4 M_4, \mu_4)$ (all 27):** `conv({u75, s14, z100}) ∩ conv({s20, s11.5, s15s7b2, z40}) ≠ ∅` (exact rational weights stored verbatim in `results/summary.json`).

### 5.2 FORNAX 3D Catalog (`arXiv:2412.07831v2` + `2608.18198v2`: 27 Models, 6 BH Formers)

- **All BHs vs. NS (`xi_1.75`, $n=27$):** exact AUROC = **`13/18 = 0.7222`** (MWU $p = 0.1085$); optimal 1D threshold $\xi_{1.75} = 0.845$ gives `23/27` (`bal = 0.7262`, `TPR = 0.500`, `MCC = +0.5294`).
- **All BHs vs. NS (`xi_2.5`, $n=21$):** exact AUROC = **`131/180 = 0.7278`** (MWU $p = 0.1191$); $\xi_{2.5} > 0.45$ yields `17/21` (`bal = 0.6667`, `TPR = 2/6 = 0.333`).
- **Channel 4 ("silent" failed SN: `12.25`, `14`) vs. NS:** exact AUROC = **`31/84 = 0.3690`** in $\xi_{1.75}$ ($n=23$, $p=0.5851$) and **`7/20 = 0.3500`** in $\xi_{2.5}$ ($n=17$, $p=0.5503$).
- **Exact overlap witness triples in $\xi_{1.75}$:**
  - `15.01` (NS, `0.29`) $<$ `12.25` (Ch4, `0.34`), `14` (Ch4, `0.48`) $<$ `13.63` (NS, `0.486`).
  - `17` (NS, `0.74`) $=$ `23` (Ch2, `0.74`); `19.56` (Ch1, `0.85`) $<$ `35` (NS, `0.855`).

Thus, **no single compactness threshold separates Channel 4 from NS explosions or cleanly isolates Channels 1 and 2**, and 3D samples for Channels 2 and 3 still have $n = 1$ each.

---

## 6. Verified Primary-Literature Errata and Discrepancy Register

| ID | Primary Source & Location | Verified Finding (Computed vs. Published) | Severity |
|---|---|---|---|
| **E1** | Maltsev+2025 (`arXiv:2503.23856v3`), Eq. (14) [`eq:sc`], Eq. (13) [`eq:mco-mej`], Eq. (15) [`eq:xoj`] & §3.3.5 (lines 790–801) | Printed $\log[\mathrm{OI/CaII}] = 0.9 \log M_{\mathrm{O,ej}} + 0.03$ gives $M_{\mathrm{O,ej}} = 3.328298\,M_\odot$ at $0.5$ (vs. $4.29$, $+28.89\%$) and $5.551936\,M_\odot$ at $0.7$ (vs. $6.23$, $+12.21\%$). At $X_{\mathrm{O,ej}} = 0.7$, $M_{\mathrm{ej}} = 5.551936/0.7 = \mathbf{7.931337\,M_\odot}$ (ejecta mass, vs. stated $8.9\,M_\odot$). Applying Eq. (13) ($M_{\mathrm{CO}} \simeq M_{\mathrm{rem}} + M_{\mathrm{ej}}$) with the paper's $1.2\,M_\odot$ NS (§3.3.4) yields **$M_{\mathrm{CO}} \gtrsim 9.131337\,M_\odot$** ($\approx 9.1\,M_\odot$; vs. $10.1\,M_\odot$ from $6.23/0.7$), which lies **inside** the $(8.4, 12.4)\,M_\odot$ window and does **not** fall below $8.4\,M_\odot$ or resolve tension with Mandel & Müller (2020) $M_4^* = 8.0\,M_\odot$. | Moderate numerical |
| **E2** | Maltsev+2025, Eq. (12) [`eq:logLmco`] & §3.3.1 (line 716) | For N6946-BH1 ($\log L/L_\odot = 5.40 \pm 0.09$), exact propagation yields $6.467338^{+1.148251}_{-0.975122}\,M_\odot$, not $6.5^{+0.92}_{-0.73}\,M_\odot$ (`SN2009hd` checks out exactly). | Moderate numerical |
| **E3** | Maltsev+2025, Table `Tab:mco-failed-succZ10` vs. lines 661, 837, 1089 | Global guaranteed-SN window claimed as $(8.4, 12.4)\,M_\odot$, whereas Table 4 lists Case C $Z = Z_\odot/10$ $M_{\mathrm{CO}}^{(3)} = 12.3\,M_\odot$. | Minor internal |
| **E4** | Maltsev+2025, Eq. (6) [`Eq:mu4`] (lines 274–278) vs. Zenodo `v1.1.0` (`15350140`) | Paper writes $\mu_4 < k_1 + k_2\,\mu_4 M_4$ with $(k_1, k_2) = (0.005, 0.420)$, i.e., intercept `0.005` and slope `0.420` (self-consistent; flips only `4/3496` PS20 cores vs. Zenodo's `0.421`), while swapping the `k_1`/`k_2` symbol labels relative to Ertl+2016 Eq. (5) and Zenodo `v1.1.0` (`k1=0.421` slope, `k2=0.005` intercept in `k2 + k1*mu4M4 - mu4 > 0`). | Minor convention |
| **E5** | Maltsev+2025, lines 186 vs. 299 & Table `Tab:garching` vs. Zenodo Cell 15 | Digit transposition `3987` vs. true sum $127+121+570+169+2910 = 3897$ ($2685/3897 = 68.90\%$ vs. $67.34\%$); `s12.28` $\xi_{2.5} = 0.0312$ in Table A.1 vs. $0.03167$ in Zenodo Cell 15 ($+1.51\%$). | Minor typo |
| **E6** | Eggenberger Andersen+2026 (`arXiv:2605.01405`), Abstract, §2, Figs. `central_density` & `mass_entropy` | $t_{\mathrm{BH}}$ span reported as $0.7\text{--}4.4\,\mathrm{s}$ (Abstract/Conclusions), $0.65\text{--}4.35\,\mathrm{s}$ (§2), and $0.7\text{--}4.1\,\mathrm{s}$ (Fig. caption). Fig. `mass_entropy` caption writes PNS "Gravitational mass" while overlaying TOV "maximum baryonic mass" $M^{\max}(s)$ (text §3.2 uses baryonic mass). | Moderate internal |
| **E7** | Burrows+2025 (`arXiv:2412.07831v2`) vs. Karim+2026 (`arXiv:2608.18198v2`) | Model `19.56` BH mass: $3.12\,M_\odot$ (Table 1 & §4.1), $\sim 3.07\,M_\odot$ (Fig. caption), $\sim 3.0\,M_\odot$ (`2608.18198`); model `23`: $\sim 4.9$ vs. $\sim 5.0\,M_\odot$; model `40` $\xi_{1.75}$: $0.87$ vs. $0.884$; 8 NS models decrease by $0.006\text{--}0.014\,M_\odot$ (edition/cooling updates). | Minor cross-edition |
| **E8** | O'Connor & Ott (2011) (`arXiv:1010.5550`), §5.2 (lines 1758–1762) | Prints `LS357` instead of `LS375` in the rotating-model discussion reporting the opposite `LS375` rotation trend. | Minor typo |
| **E9** | Ertl et al. (2016) (`arXiv:1503.07522`), Table 1 (lines 330–331) | Duplicate footnote label `j` for `M_fb` (mark `i`) and `t_{nu,90}`. All 5 Table 2 $M_4\mu_4$ products verify within $2.1 \times 10^{-4}$. | Minor typo |

---

## 7. Honest Limitations and What Remains Open

This is strictly a **partial result**. A complete solution to `PC-012791` requires:
- A controlled, multi-EOS, multi-progenitor **3D** neutrino radiation-hydrodynamics grid evolved to late fallback times (hours–days), spanning `SFHo`-like and stiffer nuclear EOSs (extending `arXiv:2602.09025v2`), binary-stripped, rotating, magnetized, and low-metallicity/Pop III stars, and 3D pre-collapse convective shell perturbations.
- Statistical sample sizes well beyond current $n_{\mathrm{fail}} = 4$ (Garching+Monash) and $n_{\mathrm{BH}} = 6$ (FORNAX, with $n=1$ each for Channels 2 and 3), plus resolution-converged PNS surfaces past $\sim 1\,\mathrm{s}$ (`arXiv:2605.01405` §4.2).
- Full inclusion of central entropy $s_c$, progenitor density jumps, envelope binding energy, and post-bounce neutrino-flavor conversion physics (`arXiv:2605.16504`).
- Note that all binary-classification evaluations on small 3D samples have wide Clopper–Pearson 95% confidence intervals (explicitly reported in `results/summary.json`), and optimal 1D thresholds (`xi_2.5 > 0.380`, `xi_1.75 > 0.845`) are in-sample diagnostics rather than out-of-sample validated decision boundaries.
