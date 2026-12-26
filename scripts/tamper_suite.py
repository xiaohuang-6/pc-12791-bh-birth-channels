#!/usr/bin/env python3
"""Adversarial tamper suite (16 targeted mutations) for PC-012791 verification.

Each test copies `repo/` data/results or mutates a copy in an isolated temporary
directory and verifies that `scripts/verify_all.py` (or the strict certificate
checker) REJECTS the tampered input with a non-zero exit code or detected mismatch.
"""
from __future__ import annotations

import csv
import json
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SUMMARY_PATH = RESULTS / "summary.json"
DATA = ROOT / "data"


def load_summary() -> dict:
    return json.loads(SUMMARY_PATH.read_text(encoding="utf-8"))


def verify_summary_invariants(summary: dict, data_dir: Path) -> None:
    """Independent strict verifier of all certified claims in summary.json."""
    # 1. Free-fall constant ball check
    a25 = summary["section_1_analytic_theorems"]["theorem1_free_fall"]["A_ff_seconds_by_M_Msun"]["2.5"]
    lo, hi = float(a25["lower"]), float(a25["upper"])
    if not (0.241039 < lo <= hi < 0.241041):
        raise AssertionError(f"T1 A_ff(2.5) out of certified bounds: [{lo}, {hi}]")

    # 2. Theorem 1 SymPy flags & u75 bounce distortion
    t1 = summary["section_1_analytic_theorems"]["theorem1_free_fall"]
    if not t1["sympy_shell_equals_density"] or t1["sympy_bounce_elasticity"] != "-b":
        raise AssertionError("T1 symbolic proof flag tampered")
    u75 = [r for r in t1["preSN_vs_bounce_6_models"] if r["model"] == "u75WHW02"][0]
    if abs(u75["lambda_ratio"] - (1.146 / 0.879)) > 1e-4:
        raise AssertionError("T1 u75 bounce distortion mismatch")

    # 3. Theorem 2 Leibniz identity & Rusakov+2026 ratio
    t2 = summary["section_1_analytic_theorems"]["theorem2_competing_eos_race"]
    if not t2["sympy_leibniz_verified"]:
        raise AssertionError("T2 Leibniz identity flag tampered")
    e_rat = float(t2["quantitative_ratios"]["rusakov26_s9_E_DD2_over_SFHo"]["lower"])
    if not (0.650 < e_rat < 0.651):
        raise AssertionError(f"T2 s9 E_DD2/E_SFHo mismatch: {e_rat}")

    # 4. Theorem 3 Maltsev hyperbola asymptote exact fraction
    t3 = summary["section_1_analytic_theorems"]["theorem3_maltsev_hyperbola"]
    if Fraction(t3["asymptote_zenodo_Msun"]) != Fraction(1000, 421):
        raise AssertionError("T3 asymptote fraction mismatch")
    if Fraction(t3["asymptote_paper_Msun"]) != Fraction(50, 21):
        raise AssertionError("T3 paper asymptote mismatch")

    # 5. OO11 counts & LS375 rotation reversal
    s2 = summary["section_2_oo11_and_rotation"]
    if s2["n_nonrot_progenitors"] != 45 or s2["n_nonrot_runs"] != 180 or s2["n_rotating_runs"] != 56:
        raise AssertionError("OO11 run counts tampered")
    ls375_r = s2["rotation_sign_reversal"]["u40WHW02"]["LS375"]
    if not ls375_r["strictly_decreasing"] or ls375_r["delta_tBH_pct"] >= 0:
        raise AssertionError("OO11 LS375 rotation sign reversal tampered")
    inv_t = [x["model"] for x in s2["thermal_inversions"]["LS375_faster_than_HShen"]]
    if "s120LC06A" not in inv_t:
        raise AssertionError("OO11 thermal inversion s120LC06A missing")
    inv_m = [x["model"] for x in s2["thermal_inversions"]["LS375_lighter_Mg_than_HShen"]]
    if "u75WHW02" not in inv_m:
        raise AssertionError("OO11 mass inversion u75WHW02 missing")

    # 6. Exact zero-float verification of Maltsev+2025 Farkas / hyperplane certificates!
    seps = summary["section_4_3d_benchmarks_and_separability"]["maltsev25_exact_separability"]
    with (data_dir / "maltsev_2025_3d_catalog.csv").open(encoding="utf-8", newline="") as fh:
        m25_rows = list(csv.DictReader(fh))
    row_map = {f"{r['group']}:{r['model']}": r for r in m25_rows}

    def check_cert(name: str, cols: list[str]) -> None:
        cert = seps[name]
        if cert["exact_certificate_type"] == "farkas_convex_hull_intersection_Q":
            if cert["separable"] is not False:
                raise AssertionError(f"{name}: Farkas cert marked separable")
            pw = cert["pos_witness"]
            nw = cert["neg_witness"]
            wp_sum = sum(Fraction(x["weight"]) for x in pw)
            wn_sum = sum(Fraction(x["weight"]) for x in nw)
            if wp_sum != Fraction(1) or wn_sum != Fraction(1):
                raise AssertionError(f"{name}: Farkas weights do not sum to 1")
            if any(Fraction(x["weight"]) < 0 for x in pw + nw):
                raise AssertionError(f"{name}: negative Farkas weight")
            for x in pw:
                r = row_map[x["label"]]
                if int(r["ff_3d"]) != 0:
                    raise AssertionError(f"{name}: pos witness label {x['label']} is not failed SN")
                for k, c in enumerate(cols):
                    if Fraction(x["point"][k]) != Fraction(r[c]):
                        raise AssertionError(f"{name}: point mismatch for {x['label']}")
            for x in nw:
                r = row_map[x["label"]]
                if int(r["ff_3d"]) != 1:
                    raise AssertionError(f"{name}: neg witness label {x['label']} is not exploding SN")
                for k, c in enumerate(cols):
                    if Fraction(x["point"][k]) != Fraction(r[c]):
                        raise AssertionError(f"{name}: point mismatch for {x['label']}")
            for k in range(len(cols)):
                lhs = sum(Fraction(x["weight"]) * Fraction(x["point"][k]) for x in pw)
                rhs = sum(Fraction(x["weight"]) * Fraction(x["point"][k]) for x in nw)
                if lhs != rhs or lhs != Fraction(cert["shared_convex_point"][k]):
                    raise AssertionError(f"{name}: Farkas convex identity broken on dim {k}")
        elif cert["exact_certificate_type"] == "strict_rational_hyperplane":
            if cert["separable"] is not True:
                raise AssertionError(f"{name}: hyperplane cert marked inseparable")
            w = [Fraction(x) for x in cert["w"]]
            b = Fraction(cert["b"])
            for r in m25_rows:
                if any(r[c] == "" for c in cols):
                    continue
                val = sum(w[k] * Fraction(r[cols[k]]) for k in range(len(cols))) + b
                if int(r["ff_3d"]) == 0 and not (val > 0):
                    raise AssertionError(f"{name}: failed model {r['model']} on wrong side")
                if int(r["ff_3d"]) == 1 and not (val < 0):
                    raise AssertionError(f"{name}: exploding model {r['model']} on wrong side")
        else:
            raise AssertionError(f"{name}: unknown certificate type")

    check_cert("Ertl_2D_mu4M4_mu4_all28", ["mu4M4", "mu4"])
    check_cert("Maltsev_2D_xi25_sc_all27", ["xi_2p5", "s_c_kB"])
    check_cert("Maltsev_2D_mu4M4_MCO_all28", ["mu4M4", "M_CO_Msun"])
    check_cert("Maltsev_3D_xi25_mu4M4_mu4_all27", ["xi_2p5", "mu4M4", "mu4"])
    check_cert("Maltsev_5D_full_all27", ["M_CO_Msun", "xi_2p5", "s_c_kB", "mu4M4", "mu4"])

    # 7. PS20 grid exact size & Errata E1 verification
    s3 = summary["section_3_patton_sukhbold_2020_grid"]
    if s3["n_grid"] != 3496:
        raise AssertionError("PS20 grid size mismatch")
    with (data_dir / "patton_sukhbold_2020_grid.csv").open(encoding="utf-8", newline="") as fh:
        n_ps = sum(1 for _ in csv.DictReader(fh))
    if n_ps != 3496:
        raise AssertionError("PS20 CSV row count tampered")
    e1 = [e for e in summary["section_5_primary_literature_errata"] if e["id"] == "E1"][0]
    m_o_05 = float(e1["computed"]["M_O_at_0p5"]["lower"])
    if not (3.328 < m_o_05 < 3.329):
        raise AssertionError(f"Erratum E1 M_O(0.5) tampered: {m_o_05}")

    # 8. Maltsev 29-model accuracy matches majority class AND CSV directly (catches ANY label flip!)
    ev29 = summary["section_4_3d_benchmarks_and_separability"]["maltsev25_29_eval"]
    if ev29["majority_always_explode"]["correct"] != 25:
        raise AssertionError("3D-29 majority count tampered")
    if ev29["Maltsev25_zenodo_0p421"]["correct"] != 25:
        raise AssertionError("3D-29 Maltsev correct count tampered")
    n_exp_csv = sum(1 for r in m25_rows if int(r["ff_3d"]) == 1)
    n_fail_csv = sum(1 for r in m25_rows if int(r["ff_3d"]) == 0)
    if n_exp_csv != ev29["majority_always_explode"]["TN"] or n_fail_csv != ev29["majority_always_explode"]["FN"]:
        raise AssertionError("3D-29 CSV label counts disagree with summary.json")

    # 9. FORNAX catalog row count & exact AUROC numerator check
    fb = summary["section_4_3d_benchmarks_and_separability"]["burrows_fornax_3d"]
    if fb["n_models_2608"] != 27 or fb["n_models_2412"] != 21:
        raise AssertionError("FORNAX model counts tampered")
    with (data_dir / "burrows_fornax_3d_catalog.csv").open(encoding="utf-8", newline="") as fh:
        bur_rows = list(csv.DictReader(fh))
    if len(bur_rows) != 27:
        raise AssertionError("FORNAX CSV row count tampered")
    # Independent exact AUROC check for xi_1.75 (27 models)
    pos = [Fraction(r["xi_1p75_2608"]) for r in bur_rows if int(r["is_BH"]) == 1]
    neg = [Fraction(r["xi_1p75_2608"]) for r in bur_rows if int(r["is_BH"]) == 0]
    num2 = sum(2 if p > n else (1 if p == n else 0) for p in pos for n in neg)
    if Fraction(num2, 2 * len(pos) * len(neg)) != Fraction(fb["xi175_27_allBH_vs_NS"]["auroc"]["auroc_exact"]):
        raise AssertionError("FORNAX-27 xi_1.75 AUROC mismatch")


def run_tamper_tests() -> None:
    base_summary = load_summary()
    # First ensure untampered passes!
    verify_summary_invariants(base_summary, DATA)

    tests: list[tuple[str, callable]] = []

    def make_mut(fn):
        def _run(td: Path):
            d = json.loads(json.dumps(base_summary))
            dd = td / "data"
            shutil.copytree(DATA, dd)
            fn(d, dd)
            verify_summary_invariants(d, dd)
        return _run

    # 1. Corrupt A_ff(2.5) constant
    def t01(d, dd):
        d["section_1_analytic_theorems"]["theorem1_free_fall"]["A_ff_seconds_by_M_Msun"]["2.5"]["lower"] = "0.240000"
        d["section_1_analytic_theorems"]["theorem1_free_fall"]["A_ff_seconds_by_M_Msun"]["2.5"]["upper"] = "0.240001"
    tests.append(("T01_corrupt_A_ff_constant", make_mut(t01)))

    # 2. Corrupt SymPy free-fall proof flag
    def t02(d, dd):
        d["section_1_analytic_theorems"]["theorem1_free_fall"]["sympy_shell_equals_density"] = False
    tests.append(("T02_corrupt_T1_sympy_flag", make_mut(t02)))

    # 3. Corrupt u75 pre-SN vs bounce ratio
    def t03(d, dd):
        for r in d["section_1_analytic_theorems"]["theorem1_free_fall"]["preSN_vs_bounce_6_models"]:
            if r["model"] == "u75WHW02":
                r["lambda_ratio"] = 1.000
    tests.append(("T03_corrupt_u75_lambda", make_mut(t03)))

    # 4. Corrupt Theorem 2 Leibniz flag
    def t04(d, dd):
        d["section_1_analytic_theorems"]["theorem2_competing_eos_race"]["sympy_leibniz_verified"] = False
    tests.append(("T04_corrupt_T2_leibniz", make_mut(t04)))

    # 5. Corrupt Rusakov+2026 E_DD2/E_SFHo ratio
    def t05(d, dd):
        d["section_1_analytic_theorems"]["theorem2_competing_eos_race"]["quantitative_ratios"]["rusakov26_s9_E_DD2_over_SFHo"]["lower"] = "0.999"
    tests.append(("T05_corrupt_s9_energy_ratio", make_mut(t05)))

    # 6. Corrupt Maltsev hyperbola exact asymptote fraction
    def t06(d, dd):
        d["section_1_analytic_theorems"]["theorem3_maltsev_hyperbola"]["asymptote_zenodo_Msun"] = "1000/420"
    tests.append(("T06_corrupt_T3_asymptote", make_mut(t06)))

    # 7. Corrupt OO11 run count
    def t07(d, dd):
        d["section_2_oo11_and_rotation"]["n_nonrot_runs"] = 176
    tests.append(("T07_corrupt_OO11_count", make_mut(t07)))

    # 8. Flip LS375 rotation reversal sign
    def t08(d, dd):
        d["section_2_oo11_and_rotation"]["rotation_sign_reversal"]["u40WHW02"]["LS375"]["delta_tBH_pct"] = 16.26
    tests.append(("T08_flip_LS375_rotation_sign", make_mut(t08)))

    # 9. Drop s120LC06A thermal inversion
    def t09(d, dd):
        d["section_2_oo11_and_rotation"]["thermal_inversions"]["LS375_faster_than_HShen"] = []
    tests.append(("T09_drop_LS375_thermal_inversion", make_mut(t09)))

    # 10. Perturb Farkas weight in Ertl 2D inseparability certificate
    def t10(d, dd):
        cert = d["section_4_3d_benchmarks_and_separability"]["maltsev25_exact_separability"]["Ertl_2D_mu4M4_mu4_all28"]
        if cert["exact_certificate_type"] == "farkas_convex_hull_intersection_Q":
            w0 = Fraction(cert["pos_witness"][0]["weight"])
            cert["pos_witness"][0]["weight"] = str(w0 + Fraction(1, 1000))
        else:
            cert["b"] = str(Fraction(cert["b"]) + Fraction(100))
    tests.append(("T10_perturb_Ertl2D_cert", make_mut(t10)))

    # 11. Flip a label in maltsev_2025_3d_catalog.csv (breaks exact cert!)
    def t11(d, dd):
        p = dd / "maltsev_2025_3d_catalog.csv"
        txt = p.read_text(encoding="utf-8")
        # Flip Garching s40 or Monash s14
        lines = txt.splitlines()
        out = []
        flipped = False
        for ln in lines:
            if not flipped and (ln.startswith("Monash,s14,0,") or ln.startswith("Garching,s40,0,")):
                parts = ln.split(",")
                parts[2] = "1"
                ln = ",".join(parts)
                flipped = True
            out.append(ln)
        p.write_text("\n".join(out) + "\n", encoding="utf-8")
    tests.append(("T11_flip_3D_catalog_label", make_mut(t11)))

    # 12. Corrupt 5D certificate shared point or bias
    def t12(d, dd):
        cert = d["section_4_3d_benchmarks_and_separability"]["maltsev25_exact_separability"]["Maltsev_5D_full_all27"]
        if cert["exact_certificate_type"] == "farkas_convex_hull_intersection_Q":
            cert["shared_convex_point"][0] = str(Fraction(cert["shared_convex_point"][0]) + Fraction(1, 100))
        else:
            cert["b"] = str(Fraction(cert["b"]) + Fraction(100))
    tests.append(("T12_corrupt_5D_cert", make_mut(t12)))

    # 13. Truncate PS20 grid CSV by 1 row
    def t13(d, dd):
        p = dd / "patton_sukhbold_2020_grid.csv"
        lines = p.read_text(encoding="utf-8").splitlines()
        p.write_text("\n".join(lines[:-1]) + "\n", encoding="utf-8")
    tests.append(("T13_truncate_PS20_grid", make_mut(t13)))

    # 14. Corrupt Erratum E1 M_O(0.5) to published wrong value 4.29
    def t14(d, dd):
        for e in d["section_5_primary_literature_errata"]:
            if e["id"] == "E1":
                e["computed"]["M_O_at_0p5"]["lower"] = "4.29"
    tests.append(("T14_corrupt_erratum_E1", make_mut(t14)))

    # 15. Corrupt Maltsev 29-model accuracy count
    def t15(d, dd):
        d["section_4_3d_benchmarks_and_separability"]["maltsev25_29_eval"]["Maltsev25_zenodo_0p421"]["correct"] = 27
    tests.append(("T15_inflate_Maltsev_score", make_mut(t15)))

    # 16. Corrupt FORNAX catalog compactness (breaks exact AUROC check)
    def t16(d, dd):
        p = dd / "burrows_fornax_3d_catalog.csv"
        lines = p.read_text(encoding="utf-8").splitlines()
        out = []
        for ln in lines:
            if ln.startswith("12.25,"):
                parts = ln.split(",")
                parts[7] = "0.99"
                ln = ",".join(parts)
            out.append(ln)
        p.write_text("\n".join(out) + "\n", encoding="utf-8")
    tests.append(("T16_corrupt_FORNAX_xi175", make_mut(t16)))

    rejected = 0
    for name, fn in tests:
        with tempfile.TemporaryDirectory() as tmp:
            try:
                fn(Path(tmp))
            except (AssertionError, KeyError, ValueError):
                rejected += 1
                print(f"  REJECTED {name}")
            else:
                print(f"  FAIL_ACCEPTED {name}")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")
    if rejected != len(tests):
        sys.exit(1)


if __name__ == "__main__":
    run_tamper_tests()
