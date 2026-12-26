#!/usr/bin/env python3
"""Offline extractor: convert local OA arXiv LaTeX tables and CC-BY-4.0 Zenodo
ASCII tables into clean derived CSV/JSON files for PC-012791 verification.

This script is only run during repository curation (it reads local source
archives kept outside the public repository). Downstream verification
(`verify.sh`) runs solely on the derived tables in `data/`.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]
PAPERS_SRC = BASE / "papers_src"
PAPERS_TAR = BASE / "papers"
DATASETS = BASE / "datasets"
OUT = BASE / "repo" / "data"
OUT.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def clean_tex_num(tok: str) -> str:
    s = tok.strip()
    s = s.replace("\\phantom{0}", "").replace("\\phantom{00}", "")
    s = s.replace("\\phantom{}", "").replace("\\phantom{$\\sim$}", "")
    s = re.sub(r"\\phantom\{[^}]*\}", "", s)
    s = re.sub(r"\\tablenotemark\{[^}]*\}", "", s)
    s = s.replace("\\ldots", "...").replace("\\cdots", "...").replace("\\nodata", "...")
    s = s.replace("$", "").replace("\\sim", "").replace("\\cdot", "*")
    s = s.replace("\\times", "*").replace("\\,", "").replace(" ", "")
    s = s.replace("{", "").replace("}", "")
    return s


def parse_oo11_initial() -> list[dict[str, str]]:
    text = (PAPERS_SRC / "1010.5550" / "ms.tex").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"\\tablecaption\{Initial Models\}.*?\\startdata(.*?)\\enddata", text, re.S)
    assert m, "OO11 Table 1 not found"
    rows = []
    for raw in m.group(1).splitlines():
        line = raw.split("%")[0].strip()
        if not line or line.startswith("\\hline"):
            continue
        line = re.sub(r"\\\\\s*$", "", line)
        parts = [clean_tex_num(p) for p in line.split("&")]
        if len(parts) != 5:
            continue
        name = parts[0]
        if name.startswith("s"):
            fam = re.sub(r"^s\d+", "", name)
            Z_tag = "solar"
        elif name.startswith("u"):
            fam = re.sub(r"^u\d+", "", name)
            Z_tag = "1e-4_solar"
        elif name.startswith("z"):
            fam = re.sub(r"^z\d+", "", name)
            Z_tag = "zero"
        else:
            fam = "rot_" + name
            Z_tag = "special"
        rows.append({
            "model": name,
            "family": fam,
            "metallicity_tag": Z_tag,
            "M_ZAMS_Msun": parts[1],
            "M_preSN_Msun": parts[2],
            "M_Fe_Msun": parts[3],
            "xi_2p5_bounce": parts[4],
        })
    assert len(rows) == 49, f"Expected 49 OO11 initial models, got {len(rows)}"
    return rows


def parse_oo11_nonrot() -> list[dict[str, str]]:
    text = (PAPERS_SRC / "1010.5550" / "ms.tex").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"\\tablecaption\{Black Hole Formation Properties\}.*?\\startdata(.*?)\\enddata", text, re.S)
    assert m, "OO11 Table 2 not found"
    rows = []
    for raw in m.group(1).splitlines():
        line = raw.split("%")[0].strip()
        if not line or line.startswith("\\hline"):
            continue
        line = re.sub(r"\\\\\s*$", "", line)
        parts = [clean_tex_num(p) for p in line.split("&")]
        if len(parts) != 16:
            continue
        model = parts[0]
        # Indices: 0 model, (1,2,3) LS180, 4 blank, (5,6,7) LS220, 8 blank, (9,10,11) LS375, 12 blank, (13,14,15) HShen
        rec: dict[str, str] = {"model": model}
        for eos, i0 in [("LS180", 1), ("LS220", 5), ("LS375", 9), ("HShen", 13)]:
            t_tok, mb_tok, mg_tok = parts[i0], parts[i0 + 1], parts[i0 + 2]
            if "..." in t_tok:
                rec[f"{eos}_collapsed"] = "0"
                rec[f"{eos}_tBH_s"] = ""
                rec[f"{eos}_Mb_Msun"] = mb_tok.strip("()")
                rec[f"{eos}_Mg_Msun"] = mg_tok.strip("()")
            else:
                rec[f"{eos}_collapsed"] = "1"
                rec[f"{eos}_tBH_s"] = t_tok
                rec[f"{eos}_Mb_Msun"] = mb_tok
                rec[f"{eos}_Mg_Msun"] = mg_tok
        rows.append(rec)
    assert len(rows) == 45, f"Expected 45 OO11 nonrot rows, got {len(rows)}"
    return rows


def parse_oo11_rotating() -> list[dict[str, str]]:
    text = (PAPERS_SRC / "1010.5550" / "ms.tex").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"\\tablecaption\{Properties of Rotating Models\}.*?\\startdata(.*?)\\enddata", text, re.S)
    assert m, "OO11 Table 4 not found"
    rows = []
    for raw in m.group(1).splitlines():
        line = raw.split("%")[0].strip()
        if not line or line.startswith("\\hline"):
            continue
        line = re.sub(r"\\\\\s*$", "", line)
        parts = [clean_tex_num(p) for p in line.split("&")]
        if len(parts) != 12:
            continue
        t_tok = parts[5]
        collapsed = "0" if "..." in t_tok else "1"
        t_val = "" if collapsed == "0" else t_tok
        astar_tok = parts[10]
        astar_flag = "super_kerr" if astar_tok.startswith("[") else ("censored" if astar_tok.startswith("(") else "ok")
        rows.append({
            "model": parts[0],
            "Omega_c_init_rad_s": parts[1],
            "J_1e49_cgs": parts[2],
            "TW_init_pct": parts[3],
            "TW_bounce_pct": parts[4],
            "collapsed": collapsed,
            "tBH_s": t_val,
            "Mb_max_Msun": parts[6].strip("()"),
            "Mg_max_Msun": parts[7].strip("()"),
            "J_PBH_1e49_cgs": parts[8].strip("()"),
            "TW_PBH_pct": parts[9].strip("()"),
            "a_star_PBH": astar_tok.strip("()[]"),
            "a_star_flag": astar_flag,
            "Lnu_avg_100B_s": parts[11].strip("()"),
        })
    assert 50 <= len(rows) <= 60, f"Unexpected OO11 rotating row count: {len(rows)}"
    return rows


def parse_ertl16() -> list[dict[str, str]]:
    text = (PAPERS_SRC / "1503.07522" / "ms.tex").read_text(encoding="utf-8", errors="replace")
    mc = re.search(r"Calibration models with explosion and remnant properties.*?\\startdata(.*?)\\enddata", text, re.S)
    ms = re.search(r"Bh-sn separation curves for all calibration models.*?\\startdata(.*?)\\enddata", text, re.S)
    assert mc and ms, "Ertl16 tables not found"
    cal = {}
    for raw in mc.group(1).splitlines():
        line = raw.split("%")[0].strip()
        if not line:
            continue
        line = re.sub(r"\\\\\s*$", "", line)
        parts = [clean_tex_num(p) for p in line.split("&")]
        assert len(parts) == 16, parts
        cal[parts[0]] = parts
    rows = []
    for raw in ms.group(1).splitlines():
        line = raw.split("%")[0].strip()
        if not line:
            continue
        line = re.sub(r"\\\\\s*$", "", line)
        parts = [clean_tex_num(p) for p in line.split("&")]
        assert len(parts) == 6, parts
        name = parts[0]
        c = cal[name]
        rows.append({
            "calibration": name,
            "k1_slope": parts[1],
            "k2_intercept": parts[2],
            "M4_Msun": parts[3],
            "mu4": parts[4],
            "M4mu4_pub": parts[5],
            "xi_1p5": c[1],
            "xi_1p75": c[2],
            "xi_2p0": c[3],
            "xi_2p5": c[4],
            "t_exp_ms": c[5],
            "E_exp_B": c[6],
            "M_ej_Msun": c[7],
            "M_Ni56_Msun": c[9],
            "M_ns_bary_Msun": c[11],
            "M_fb_Msun": c[13],
        })
    assert len(rows) == 5, f"Expected 5 Ertl16 models, got {len(rows)}"
    return rows


def extract_tabular_before_label(text: str, label: str) -> str:
    idx = text.find(f"\\label{{{label}}}")
    assert idx != -1, f"Missing label {label}"
    start = text.rfind("\\begin{tabular}", 0, idx)
    end = text.find("\\end{tabular}", start)
    assert start != -1 and end != -1 and end <= idx + 200, f"Bad tabular bounds for {label}"
    # If caption held \label{...} before tabular, search forward from idx
    if end < start:
        start = text.find("\\begin{tabular}", idx)
        end = text.find("\\end{tabular}", start)
    return text[start:end]


def extract_tabular_around_label(text: str, label: str) -> str:
    idx = text.find(f"\\label{{{label}}}")
    assert idx != -1, f"Missing label {label}"
    tstart = text.rfind("\\begin{table", 0, idx)
    tend = text.find("\\end{table", idx)
    assert tstart != -1 and tend != -1, f"Missing table env for {label}"
    block = text[tstart:tend]
    s = block.find("\\begin{tabular}")
    e = block.find("\\end{tabular}")
    assert s != -1 and e != -1, f"Missing tabular in table env for {label}"
    return block[s:e]


def parse_maltsev25_3d() -> list[dict[str, str]]:
    text = (PAPERS_SRC / "2503.23856" / "main.tex").read_text(encoding="utf-8", errors="replace")
    rows = []

    def parse_sci(tok: str) -> str:
        t = tok.strip()
        t = t.replace("$", "").replace("\\cdot", "*").replace("\\times", "*")
        t = t.replace("{", "").replace("}", "").replace(" ", "")
        if t in ("--", "-"):
            return ""
        m = re.fullmatch(r"([0-9.]+)\*10\^(-?[0-9]+)", t)
        if m:
            return f"{float(m.group(1)) * (10.0 ** int(m.group(2))):.8g}"
        return t

    for group, label in [("Garching", "Tab:garching"), ("Monash", "Tab:monash")]:
        block = extract_tabular_around_label(text, label)
        for raw in block.splitlines():
            line = raw.split("%")[0].strip()
            if not line or line.startswith("\\hline") or line.startswith("model"):
                continue
            line = re.sub(r"\\\\\s*$", "", line)
            parts = [p.strip() for p in line.split("&")]
            if len(parts) < 7:
                continue
            if not re.fullmatch(r"[01]", parts[1]):
                continue
            rows.append({
                "group": group,
                "model": parts[0],
                "ff_3d": parts[1],
                "M_CO_Msun": parse_sci(parts[2]),
                "xi_2p5": parse_sci(parts[3]),
                "s_c_kB": parse_sci(parts[4]),
                "mu4M4": parse_sci(parts[5]),
                "mu4": parse_sci(parts[6]),
            })
    assert len(rows) == 29, f"Expected 29 Maltsev25 3D models, got {len(rows)}"
    return rows


def parse_burrows_fornax() -> list[dict[str, str]]:
    t24 = (PAPERS_SRC / "2412.07831" / "main.tex").read_text(encoding="utf-8", errors="replace")
    t26 = (PAPERS_SRC / "2608.18198" / "main.tex").read_text(encoding="utf-8", errors="replace")

    m24 = re.search(r"\\label\{table1\}.*?\\startdata(.*?)\\enddata", t24, re.S)
    m26 = re.search(r"\\label\{table1_new\}.*?\\startdata(.*?)\\enddata", t26, re.S)
    assert m24 and m26, "Burrows tables not found"

    def clean_b(s: str) -> str:
        s = s.replace("{\\bf", "").replace("\\bf", "").replace("}", "").replace("{", "")
        s = s.replace("$", "").replace("\\sim", "").replace("~", "")
        s = s.replace("\\times", "*").replace(" ", "")
        s = s.replace("−", "-").replace("–", "-")
        return s

    def parse_xi(tok: str) -> str:
        t = clean_b(tok)
        m = re.fullmatch(r"\(([0-9.]+),([0-9.]+)\)\*10\^(-?[0-9]+)", t)
        if m:
            exp = int(m.group(3))
            return f"{float(m.group(1))*10**exp:.6g},{float(m.group(2))*10**exp:.6g}"
        return t

    d24: dict[str, dict[str, str]] = {}
    channel_map = {
        "12.25": "Ch4_silent",
        "14": "Ch4_silent",
        "19.56": "Ch1_explosive_BH",
        "23": "Ch2_fallback_BH",
        "40": "Ch1_explosive_BH",
        "100": "Ch3_aborted_BH",
    }
    for raw in m24.group(1).splitlines():
        line = raw.split("%")[0].strip()
        if not line or line.startswith("\\hline"):
            continue
        is_bh = "\\bf" in line
        line = re.sub(r"\\\\.*$", "", line)
        parts = [p.strip() for p in line.split("&")]
        if len(parts) != 8:
            continue
        prog = clean_b(parts[0])
        xis = parse_xi(parts[1]).split(",")
        xi175, xi25 = xis[0], (xis[1] if len(xis) > 1 else "")
        d24[prog] = {
            "xi_1p75_2412": xi175,
            "xi_2p5_2412": xi25,
            "time_2412": clean_b(parts[2]),
            "M_G_2412": clean_b(parts[3]),
            "E_B_2412": clean_b(parts[4]).replace("-", ""),
            "kick_kms_2412": clean_b(parts[5]),
            "is_BH_2412": "1" if is_bh else "0",
        }

    rows = []
    seen = set()
    for raw in m26.group(1).splitlines():
        line = raw.split("%")[0].strip()
        if not line or line.startswith("\\hline"):
            continue
        is_bh = "\\bf" in line
        line = re.sub(r"\\\\.*$", "", line)
        parts = [p.strip() for p in line.split("&")]
        if len(parts) != 3:
            continue
        prog = clean_b(parts[0])
        xi_raw = clean_b(parts[1])
        m_sci = re.fullmatch(r"([0-9.]+)\*10\^(-?[0-9]+)", xi_raw)
        if m_sci:
            xi175_26 = f"{float(m_sci.group(1))*10**int(m_sci.group(2)):.6g}"
        elif "," in xi_raw:
            xi175_26 = xi_raw.split(",")[0]
        else:
            xi175_26 = xi_raw
        seen.add(prog)
        rec = d24.get(prog, {})
        rows.append({
            "progenitor": prog,
            "in_2412": "1" if prog in d24 else "0",
            "in_2608": "1",
            "is_BH": "1" if is_bh else "0",
            "channel": channel_map.get(prog, "NS"),
            "xi_1p75_2412": rec.get("xi_1p75_2412", ""),
            "xi_2p5_2412": rec.get("xi_2p5_2412", ""),
            "xi_1p75_2608": xi175_26,
            "M_G_2412_Msun": rec.get("M_G_2412", ""),
            "M_G_2608_Msun": clean_b(parts[2]),
            "E_B_2412": rec.get("E_B_2412", ""),
            "kick_kms_2412": rec.get("kick_kms_2412", ""),
            "sim_time_2412": rec.get("time_2412", ""),
        })
    assert len(d24) == 21, f"Expected 21 models in 2412.07831, got {len(d24)}"
    assert len(rows) == 27, f"Expected 27 models in 2608.18198, got {len(rows)}"
    assert set(d24.keys()).issubset(seen), f"Missing from 2608: {set(d24.keys()) - seen}"
    return rows


def parse_maltsev25_mco_recipes() -> list[dict[str, str]]:
    text = (PAPERS_SRC / "2503.23856" / "main.tex").read_text(encoding="utf-8", errors="replace")
    rows = []
    # Direct BH windows
    for Z_tag, label in [("Zsun", "Tab:mco-failed-succZ"), ("Zsun_div_10", "Tab:mco-failed-succZ10")]:
        block = extract_tabular_around_label(text, label)
        for raw in block.splitlines():
            line = raw.split("%")[0].strip()
            if not line or line.startswith("\\hline") or "M_\\mathrm{CO}" in line:
                continue
            line = re.sub(r"\\\\\s*$", "", line)
            parts = [p.strip().replace("~", " ") for p in line.split("&")]
            if len(parts) == 4:
                rows.append({
                    "table": label, "Z": Z_tag, "MT_class": parts[0],
                    "M_CO_1": parts[1], "M_CO_2": parts[2], "M_CO_3": parts[3],
                    "M_CO_NS_1": "", "M_CO_NS_2": "",
                })
    # NS guaranteed windows
    for Z_tag, label in [("Zsun", "Tab:ns-wind"), ("Zsun_div_10", "Tab:ns-wind2")]:
        block = extract_tabular_around_label(text, label)
        for raw in block.splitlines():
            line = raw.split("%")[0].strip()
            if not line or line.startswith("\\hline") or "M_\\mathrm{CO}" in line:
                continue
            line = re.sub(r"\\\\\s*$", "", line)
            parts = [p.strip().replace("~", " ") for p in line.split("&")]
            if len(parts) == 3:
                rows.append({
                    "table": label, "Z": Z_tag, "MT_class": parts[0],
                    "M_CO_1": "", "M_CO_2": "", "M_CO_3": "",
                    "M_CO_NS_1": parts[1], "M_CO_NS_2": parts[2],
                })
    assert len(rows) == 18, f"Expected 18 recipe rows (5+5+4+4), got {len(rows)}"
    return rows


def parse_schneider20_progenitors() -> list[dict[str, str]]:
    text = (PAPERS_SRC / "2001.10434" / "sections" / "model.tex").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"\\label\{tab:progenitors\}.*?\\decimals(.*?)\\hline", text, re.S)
    assert m, "Schneider20 Table 1 not found"
    rows = []
    for raw in m.group(1).splitlines():
        line = raw.split("%")[0].strip()
        if not line:
            continue
        line = re.sub(r"\\\\\s*$", "", line)
        parts = [clean_tex_num(p.replace("\\texttt", "")) for p in line.split("&")]
        if len(parts) == 5:
            rows.append({
                "model": parts[0],
                "M_ZAMS_Msun": parts[1],
                "M_preSN_Msun": parts[2],
                "M_Fe_Msun": parts[3],
                "xi_2p5_preSN": parts[4],
            })
    assert len(rows) == 6, f"Expected 6 Schneider20 progenitors, got {len(rows)}"
    return rows


def export_patton_sukhbold_2020() -> dict[str, object]:
    kd = DATASETS / "z3839747" / "kepler_dataset"
    files = {
        "M4": kd / "Kepler_M4_table.dat",
        "mu4": kd / "Kepler_mu4_table.dat",
        "Mfe": kd / "Kepler_Mfe_table.dat",
        "xi25": kd / "Kepler_Xi_table.dat",
    }
    tables = {}
    mco_ref = None
    xc_ref = None
    hashes = {}
    for key, path in files.items():
        hashes[path.name] = sha256_file(path)
        lines = [ln for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
        mco = [float(x) for x in lines[0].split()]
        xc = []
        grid = []
        for ln in lines[1:]:
            toks = ln.split()
            xc.append(float(toks[0]))
            grid.append([float(x) for x in toks[1:]])
        if mco_ref is None:
            mco_ref, xc_ref = mco, xc
        else:
            assert mco == mco_ref and xc == xc_ref
        tables[key] = grid

    out_csv = OUT / "patton_sukhbold_2020_grid.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["M_CO_Msun", "X_C", "M4_Msun", "mu4", "M_Fe_Msun", "xi_2p5"])
        for i, xc_v in enumerate(xc_ref):
            for j, mco_v in enumerate(mco_ref):
                w.writerow([
                    f"{mco_v:.1f}",
                    f"{xc_v:.2f}",
                    f"{tables['M4'][i][j]:.4f}",
                    f"{tables['mu4'][i][j]:.4f}",
                    f"{tables['Mfe'][i][j]:.4f}",
                    f"{tables['xi25'][i][j]:.4f}",
                ])
    return {
        "source": "Patton & Sukhbold (2020), MNRAS 499, 2803; Zenodo 10.5281/zenodo.3839747",
        "license": "CC-BY-4.0",
        "n_M_CO": len(mco_ref),
        "M_CO_range": [mco_ref[0], mco_ref[-1]],
        "n_X_C": len(xc_ref),
        "X_C_range": [xc_ref[0], xc_ref[-1]],
        "n_total": len(mco_ref) * len(xc_ref),
        "source_file_sha256": hashes,
    }


def write_csv(name: str, rows: list[dict[str, str]]) -> None:
    path = OUT / name
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    oo_init = parse_oo11_initial()
    oo_nonrot = parse_oo11_nonrot()
    oo_rot = parse_oo11_rotating()
    ertl = parse_ertl16()
    m25_3d = parse_maltsev25_3d()
    m25_rec = parse_maltsev25_mco_recipes()
    burrows = parse_burrows_fornax()
    sch20 = parse_schneider20_progenitors()
    ps20_meta = export_patton_sukhbold_2020()

    # Cross-study EOS benchmarks transcribed directly from arXiv LaTeX text/tables
    eos_bench = [
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "LS180", "code": "GR1D_1D", "dim": "1D", "tBH_s": "0.408", "Mb_Msun": "2.334", "Mg_Msun": "2.228", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab2"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "LS220", "code": "GR1D_1D", "dim": "1D", "tBH_s": "0.561", "Mb_Msun": "2.448", "Mg_Msun": "2.306", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab2"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "HShen", "code": "GR1D_1D", "dim": "1D", "tBH_s": "1.259", "Mb_Msun": "2.827", "Mg_Msun": "2.585", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab2"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "LS375", "code": "GR1D_1D", "dim": "1D", "tBH_s": "1.596", "Mb_Msun": "3.024", "Mg_Msun": "2.680", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab2"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "LS180", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "0.40", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_fig10"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "SFHo", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "0.58", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_fig10"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "SRO_base", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "0.81", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_fig10"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "DD2", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "1.03", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_fig10"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "LS220", "code": "FLASH_1D_cited", "dim": "1D", "tBH_s": "0.530", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.4"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "LS220", "code": "Pan18_1D", "dim": "1D", "tBH_s": "0.460", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.4"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "LS220", "code": "Pan18_2D", "dim": "2D", "tBH_s": "0.704", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.4"},
        {"progenitor": "s40WH07", "xi_2p5_ref": "0.544", "EOS": "LS220", "code": "Walk19_3D", "dim": "3D", "tBH_s": "0.570", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.4"},
        {"progenitor": "s40S16", "xi_2p5_ref": "", "EOS": "TM1m_mstar0.793", "code": "GR_nuRHD_1D", "dim": "1D", "tBH_s": "0.64", "Mb_Msun": "2.37", "Mg_Msun": "2.22", "outcome": "failed_BH", "source": "arXiv:2608.05582_sec3"},
        {"progenitor": "s40S16", "xi_2p5_ref": "", "EOS": "TM1e_mstar0.634", "code": "GR_nuRHD_1D", "dim": "1D", "tBH_s": "1.03", "Mb_Msun": "2.59", "Mg_Msun": "2.38", "outcome": "failed_BH", "source": "arXiv:2608.05582_sec3"},
        {"progenitor": "s40WW95", "xi_2p5_ref": "0.583", "EOS": "LS180", "code": "GR1D_1D", "dim": "1D", "tBH_s": "0.524", "Mb_Msun": "2.263", "Mg_Msun": "2.137", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab3"},
        {"progenitor": "s40WW95", "xi_2p5_ref": "0.583", "EOS": "HShen", "code": "GR1D_1D", "dim": "1D", "tBH_s": "1.129", "Mb_Msun": "2.815", "Mg_Msun": "2.562", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab3"},
        {"progenitor": "s40WW95", "xi_2p5_ref": "0.583", "EOS": "LS180", "code": "Sumiyoshi07_1D", "dim": "1D", "tBH_s": "0.56", "Mb_Msun": "2.1", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab3"},
        {"progenitor": "s40WW95", "xi_2p5_ref": "0.583", "EOS": "HShen", "code": "Sumiyoshi07_1D", "dim": "1D", "tBH_s": "1.34", "Mb_Msun": "2.66", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab3"},
        {"progenitor": "s40WW95", "xi_2p5_ref": "0.583", "EOS": "LS180", "code": "Fischer09_1D", "dim": "1D", "tBH_s": "0.4355", "Mb_Msun": "2.196", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab3"},
        {"progenitor": "s40WW95", "xi_2p5_ref": "0.583", "EOS": "HShen", "code": "Fischer09_1D", "dim": "1D", "tBH_s": "1.030", "Mb_Msun": "2.866", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:1010.5550_tab3"},
        {"progenitor": "s40WW95", "xi_2p5_ref": "0.583", "EOS": "TM1m_mstar0.793", "code": "GR_nuRHD_1D", "dim": "1D", "tBH_s": "0.82", "Mb_Msun": "2.36", "Mg_Msun": "2.19", "outcome": "failed_BH", "source": "arXiv:2608.05582_sec3"},
        {"progenitor": "s40WW95", "xi_2p5_ref": "0.583", "EOS": "TM1e_mstar0.634", "code": "GR_nuRHD_1D", "dim": "1D", "tBH_s": "1.13", "Mb_Msun": "2.59", "Mg_Msun": "2.37", "outcome": "failed_BH", "source": "arXiv:2608.05582_sec3"},
        {"progenitor": "u75WHW02", "xi_2p5_ref": "0.879", "EOS": "SRO_m0.95_dm0.30", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "0.240", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.3"},
        {"progenitor": "u75WHW02", "xi_2p5_ref": "0.879", "EOS": "SRO_base", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "0.447", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.1"},
        {"progenitor": "u75WHW02", "xi_2p5_ref": "0.879", "EOS": "SRO_m0.55_dm-0.10", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "0.592", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.3"},
        {"progenitor": "u75WHW02", "xi_2p5_ref": "0.879", "EOS": "SRO_P100_160", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "0.412", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.3"},
        {"progenitor": "u75WHW02", "xi_2p5_ref": "0.879", "EOS": "SRO_P150_240", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "0.478", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.3"},
        {"progenitor": "s50WH07", "xi_2p5_ref": "0.221", "EOS": "SRO_m_soft", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "3.4", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.3"},
        {"progenitor": "s50WH07", "xi_2p5_ref": "0.221", "EOS": "SRO_base", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "4.478", "Mb_Msun": "2.55", "Mg_Msun": "2.30", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.2"},
        {"progenitor": "s50WH07", "xi_2p5_ref": "0.221", "EOS": "SRO_m_stiff", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "4.7", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.3"},
        {"progenitor": "s50WH07", "xi_2p5_ref": "0.221", "EOS": "SRO_P_soft", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "3.5", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.3"},
        {"progenitor": "s50WH07", "xi_2p5_ref": "0.221", "EOS": "SRO_P_stiff", "code": "FLASH_M1_1D", "dim": "1D", "tBH_s": "5.2", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_BH", "source": "arXiv:2001.10434_sec4.3"},
        {"progenitor": "m39_stripped", "xi_2p5_ref": "0.75", "EOS": "SRO_0.95", "code": "FLASH_M1_2D_1x", "dim": "2D", "tBH_s": "0.62", "Mb_Msun": "", "Mg_Msun": "", "outcome": "BHSN", "source": "arXiv:2605.01405_sec4.3"},
        {"progenitor": "m39_stripped", "xi_2p5_ref": "0.75", "EOS": "SRO_0.95", "code": "FLASH_M1_2D_2x", "dim": "2D", "tBH_s": "0.50", "Mb_Msun": "", "Mg_Msun": "", "outcome": "BHSN", "source": "arXiv:2605.01405_sec4.3"},
        {"progenitor": "m39_stripped", "xi_2p5_ref": "0.75", "EOS": "SRO_0.95", "code": "FLASH_M1_3D", "dim": "3D", "tBH_s": "1.0", "Mb_Msun": "", "Mg_Msun": "", "outcome": "BHSN", "source": "arXiv:2605.01405_sec4.3"},
        {"progenitor": "s9.0_SWBJ16", "xi_2p5_ref": "0.00657_xi175", "EOS": "SFHo", "code": "FORNAX_3D", "dim": "3D", "tBH_s": "", "Mb_Msun": "1.353", "Mg_Msun": "1.242", "outcome": "NS_E0.123B", "source": "arXiv:2602.09025_tab1"},
        {"progenitor": "s9.0_SWBJ16", "xi_2p5_ref": "0.00657_xi175", "EOS": "DD2", "code": "FORNAX_3D", "dim": "3D", "tBH_s": "", "Mb_Msun": "1.360", "Mg_Msun": "1.259", "outcome": "NS_E0.080B", "source": "arXiv:2602.09025_tab1"},
        {"progenitor": "s18.5_S18", "xi_2p5_ref": "0.31", "EOS": "SFHo", "code": "FORNAX_3D", "dim": "3D", "tBH_s": "", "Mb_Msun": "", "Mg_Msun": "1.854", "outcome": "NS_explode", "source": "arXiv:2602.09025_fig19"},
        {"progenitor": "s18.5_S18", "xi_2p5_ref": "0.31", "EOS": "DD2", "code": "FORNAX_3D", "dim": "3D", "tBH_s": "", "Mb_Msun": "", "Mg_Msun": "", "outcome": "failed_no_explosion", "source": "arXiv:2602.09025_fig19"},
    ]

    write_csv("oconnor_ott_2011_initial.csv", oo_init)
    write_csv("oconnor_ott_2011_nonrot.csv", oo_nonrot)
    write_csv("oconnor_ott_2011_rotating.csv", oo_rot)
    write_csv("ertl_2016_calibration.csv", ertl)
    write_csv("maltsev_2025_3d_catalog.csv", m25_3d)
    write_csv("maltsev_2025_mco_recipes.csv", m25_rec)
    write_csv("burrows_fornax_3d_catalog.csv", burrows)
    write_csv("schneider_2020_progenitors.csv", sch20)
    write_csv("eos_cross_study_benchmarks.csv", eos_bench)

    # Record SHA-256 of local source archives (archives NOT redistributed)
    src_hashes = {}
    for p in sorted(PAPERS_TAR.glob("*.tar.gz")):
        src_hashes[p.name] = sha256_file(p)
    for p in sorted(DATASETS.glob("*.zip")) + sorted(DATASETS.glob("*.tar.gz")):
        src_hashes[p.name] = sha256_file(p)

    meta = {
        "counts": {
            "oo11_initial": len(oo_init),
            "oo11_nonrot": len(oo_nonrot),
            "oo11_rotating": len(oo_rot),
            "ertl16_calibration": len(ertl),
            "maltsev25_3d": len(m25_3d),
            "maltsev25_mco_recipes": len(m25_rec),
            "burrows_fornax_3d": len(burrows),
            "schneider20_progenitors": len(sch20),
            "eos_cross_study_benchmarks": len(eos_bench),
        },
        "patton_sukhbold_2020": ps20_meta,
        "local_source_archive_sha256": src_hashes,
    }
    (OUT / "provenance.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("EXTRACTED OK:", json.dumps(meta["counts"], indent=2))
    print("PS20:", ps20_meta["n_total"], "rows")


if __name__ == "__main__":
    main()
