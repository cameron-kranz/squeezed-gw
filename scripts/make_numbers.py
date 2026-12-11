"""Write every number quoted in the report as a LaTeX macro.

    python scripts/make_numbers.py

Reads results/summary.json (written by scripts/make_figures.py, which also calls
this script at the end) and writes report/numbers.tex. The report text uses only
these macros for results, so no number in it is typed by hand. Runs in about a
second, so the report can be rebuilt without rerunning the Monte Carlo.

A lookup that finds no matching row raises, so a changed grid fails loudly
instead of quietly quoting a stale number.
"""

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "results" / "summary.json"
OUT = ROOT / "report" / "numbers.tex"


def find(rows, **keys):
    """The single row of `rows` whose fields match `keys` (floats compared with isclose)."""
    hits = [
        row for row in rows
        if all(math.isclose(row[k], v, rel_tol=1e-9, abs_tol=1e-12) for k, v in keys.items())
    ]
    if len(hits) != 1:
        raise KeyError(f"expected one row matching {keys}, found {len(hits)}")
    return hits[0]


def fixed(x, digits):
    if x is None:
        raise ValueError("value is null in summary.json")
    return f"{x:.{digits}f}"


def sci(x, digits=2):
    """1.83e-24 -> 1.83\\times10^{-24} (math mode)."""
    mantissa, exponent = f"{x:.{digits}e}".split("e")
    return rf"{mantissa}\times10^{{{int(exponent)}}}"


def build(summary):
    m = {}  # macro name (letters only) -> LaTeX text
    p = summary["parameters"]
    m["ArmLength"] = fixed(p["arm_length_m"], 0)
    m["TestMass"] = fixed(p["test_mass_kg"], 0)
    m["WavelengthNm"] = fixed(p["wavelength_m"] * 1e9, 0)
    m["ArmPoleHz"] = fixed(p["arm_half_bandwidth_hz"], 0)
    m["PowerRatio"] = fixed(p["input_power_over_I_SQL"], 0)
    m["ISQLkW"] = fixed(p["I_SQL_W"] / 1e3, 1)
    m["MirrorT"] = fixed(p["input_mirror_transmissivity"], 4)
    m["ArmPowerkW"] = fixed(p["arm_power_W"] / 1e3, 0)
    m["LossSplit"] = fixed(p["loss_split_s"], 1)

    opt = summary["optimum"]
    names = {0.5: "Five", 0.7: "Seven", 0.9: "Nine", 1.0: "One"}
    for theta, tname in ((10.0, "Ten"), (20.0, "Twenty"), (30.0, "Thirty"), (50.0, "Fifty")):
        row = find(opt, eta=1.0, theta_mrad=theta, delta0_mrad=0.0)
        m[f"Ropt{tname}"] = fixed(row["r_opt"], 3)
        m[f"Inj{tname}"] = fixed(row["injected_squeezing_db"], 2)
        for eta, ename in names.items():
            row = find(opt, eta=eta, theta_mrad=theta, delta0_mrad=0.0)
            m[f"Vmin{tname}Eta{ename}"] = fixed(row["v_min"], 4)
            m[f"Red{tname}Eta{ename}"] = fixed(row["observed_reduction_db"], 2)
    for eta, ename in names.items():
        if eta < 1:  # eta = 1 without jitter has no floor
            m[f"RedZeroEta{ename}"] = fixed(
                find(opt, eta=eta, theta_mrad=0.0, delta0_mrad=0.0)["observed_reduction_db"], 2)

    off = summary["static_offset"]
    for d0, dname in ((0.0, "Zero"), (30.0, "Thirty")):
        for eta, ename in ((1.0, "One"), (0.7, "Seven")):
            row = find(off, eta=eta, theta_mrad=20.0, delta0_mrad=d0)
            m[f"OffInj{dname}"] = fixed(row["injected_squeezing_db"], 1)
            m[f"OffRed{dname}Eta{ename}"] = fixed(row["observed_reduction_db"], 2)

    for det in ("H1", "L1"):
        row = summary["ligo_o4"][det]
        d = det[0]  # H or L
        m[f"Ofour{d}Inj"] = fixed(row["injected_squeezing_db"], 1)
        m[f"Ofour{d}Eta"] = fixed(row["eta_lower_bound"], 2)
        m[f"Ofour{d}Theta"] = fixed(row["theta_mrad"], 0)
        m[f"Ofour{d}Sq"] = fixed(row["model_squeezing_db"], 2)
        m[f"Ofour{d}SqMeas"] = fixed(row["measured_squeezing_db"], 1)
        m[f"Ofour{d}Anti"] = fixed(row["model_antisqueezing_db"], 2)
        m[f"Ofour{d}AntiMeas"] = fixed(row["measured_antisqueezing_db"], 1)

    st = summary["strain"]
    m["KappaUnityHz"] = fixed(st["kappa_unity_hz"], 0)
    i100 = st["f_hz"].index(100.0)
    m["HsqlHundred"] = sci(st["h_sql_per_rtHz"][i100])
    m["FisCrossZero"] = fixed(find(st["fis_crossover"], theta_mrad=0.0)["f_hz"], 0)
    ref = find(st["fis_crossover"], theta_mrad=30.0)
    m["FisCross"] = fixed(ref["f_hz"], 0)
    m["FigEta"] = fixed(ref["eta"], 1)
    m["FigTheta"] = fixed(ref["theta_mrad"], 0)
    m["FigR"] = fixed(ref["r"], 3)
    inv = st["fis_crossover_invariance"]
    if not math.isclose(inv["theta_mrad"], ref["theta_mrad"]):
        raise ValueError("crossover invariance computed for a different theta than Fig. 2")
    m["FisCrossSpread"] = sci(inv["f_hz_spread"], 0) if inv["f_hz_spread"] > 0 else "0"
    m["FisCrossCases"] = str(len(inv["cases"]))

    spread = st["loss_split_spread_10hz"]
    m["SpreadFdsTen"] = fixed(abs(spread["FDS"]["spread_db"]), 1)  # magnitude: the text says "changes by"
    m["SpreadFisTen"] = fixed(abs(spread["FIS"]["spread_db"]), 1)
    m["FdsTenSzero"] = fixed(spread["FDS"]["improvement_db_s0"], 2)
    m["FdsTenSone"] = fixed(spread["FDS"]["improvement_db_s1"], 2)

    def gain(mode, eta, s, theta, f):
        row = find([c for c in st["cases"] if c["mode"] == mode], eta=eta, s=s, theta_mrad=theta)
        return row["improvement_db"][st["f_hz"].index(f)]

    m["FdsTen"] = fixed(gain("FDS", 0.7, 0.5, 30.0, 10.0), 2)
    m["FdsHundred"] = fixed(gain("FDS", 0.7, 0.5, 30.0, 100.0), 2)
    m["FdsKilo"] = fixed(gain("FDS", 0.7, 0.5, 30.0, 1000.0), 2)
    m["FisTen"] = fixed(gain("FIS", 0.7, 0.5, 30.0, 10.0), 1)
    m["FisKilo"] = fixed(gain("FIS", 0.7, 0.5, 30.0, 1000.0), 2)
    m["FisTenIdeal"] = fixed(gain("FIS", 1.0, 0.5, 0.0, 10.0), 1)
    m["FdsIdeal"] = fixed(gain("FDS", 1.0, 0.5, 0.0, 1000.0), 2)

    mc = summary["monte_carlo"]
    if not mc["passed"]:
        raise ValueError("Monte Carlo check failed: refusing to write report numbers")
    m["McPoints"] = str(mc["n_grid_points"])
    m["McSamples"] = sci(mc["samples_per_point"], 0).replace(r"1\times", "")
    m["Seed"] = str(mc["seed"])
    m["McMaxZ"] = fixed(mc["max_abs_z"], 2)
    m["McMaxZLimit"] = fixed(mc["max_abs_z_limit"], 0)
    m["McMeanZ"] = fixed(mc["mean_z"], 3)
    m["McMeanZLimit"] = fixed(mc["mean_z_limit"], 3)
    m["McStdZ"] = fixed(mc["std_z"], 3)
    m["McStdZLimit"] = fixed(mc["std_z_minus_1_limit"], 3)
    m["McRelErr"] = fixed(100 * mc["max_relative_standard_error"], 2)
    m["McRelDev"] = fixed(100 * mc["max_abs_relative_deviation"], 2)
    return m


def main():
    with open(SUMMARY, encoding="utf-8") as file:
        summary = json.load(file)
    macros = build(summary)
    for name in macros:
        if not name.isalpha():
            raise ValueError(f"macro name {name!r} must be letters only")
    lines = [
        "% Generated by scripts/make_numbers.py from results/summary.json. Do not edit.",
        *(rf"\newcommand{{\{k}}}{{{v}}}" for k, v in macros.items()),
    ]
    OUT.parent.mkdir(exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="\n") as file:
        file.write("\n".join(lines) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)} ({len(macros)} macros)")


if __name__ == "__main__":
    main()
