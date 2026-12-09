#!/usr/bin/env python3
"""Collect the results of run_verification.sh into tables for the documentation.

Usage:
  python collect_verification.py [OUTPUT_DIR]      (default: the newest directory in output/)

Reads, from OUTPUT_DIR (output/<tag>/ of run_verification.sh):
  logs/solve_<case>.log       "Run statistics" block of the solver  -> runtime.csv
  meta.txt                    commit, date, host, CPU/GPU, build
  pipe_pressure_drop*.csv, carreau_summary*.csv, murray_flows*.csv, murray_summary*.csv,
  aneurisk_sac_static*.csv    simulation results                    -> accuracy.csv
and writes runtime.csv, accuracy.csv and verification.md next to them. Only the standard
library is needed. """
import csv
import glob
import os
import re
import sys

SUFFIX = "_verification"   # of the case names and files made by run_verification.sh
CASE_ORDER = ["pipe", "pipe_stent", "newtonian", "carreau", "flow_split", "aneurisk"]


def case_order(row):
    return CASE_ORDER.index(row["case"]) if row["case"] in CASE_ORDER else len(CASE_ORDER)


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def fmt(x, digits=4):
    if x is None or x == "":
        return ""
    if isinstance(x, str):
        return x
    if isinstance(x, int):
        return str(x)
    return f"{x:.{digits}g}"


def pct(sim, ref):
    return (sim / ref - 1.0) * 100.0 if sim is not None and ref else None


# ---------------------------------------------------------------- runtime

STAT_PATTERNS = {
    "build": r"^Build:\s+(\w+), (\w+) precision",
    "ranks": r"^MPI ranks:\s+(\d+) on (\d+) nodes?",
    "box": r"^Domain box:\s+(\d+) x (\d+) x (\d+) \(([\d.]+) M cells\)",
    "steps": r"^Steps:\s+(\d+)",
    "wall": r"^Wall time total:\s+([\d.]+) s",
    "setup": r"^\s+setup:\s+([\d.]+) s",
    "loop": r"^\s+time loop:\s+([\d.]+) s",
    "compute": r"^\s+compute\+comm:\s+([\d.]+) s",
    "vtk": r"^\s+VTK output:\s+([\d.]+) s",
    "checkpoints": r"^\s+checkpoints:\s+([\d.]+) s",
    "perf": r"^Performance:\s+([\d.]+) M updates/s.*?, ([\d.]+) ms/step",
    "mem": r"^Peak host memory:\s+max ([\d.]+) GB, min ([\d.]+) GB per rank, total ([\d.]+) GB",
    "execution": r"^(Execution: .*)$",
}


def parse_stats(log_path):
    """Values of the last 'Run statistics' block of a solver log (None if there is none)."""
    text = open(log_path, errors="replace").read().replace("\r", "\n")
    execution = None
    for line in text.splitlines():
        m = re.match(STAT_PATTERNS["execution"], line)
        if m:
            execution = m.group(1)
    start = text.rfind("*** Run statistics ***")
    if start < 0:
        return None
    block = text[start:].splitlines()
    found = {}
    for key, pattern in STAT_PATTERNS.items():
        for line in block:
            m = re.match(pattern, line)
            if m:
                found[key] = m.groups()
                break
    if "wall" not in found:
        return None
    g = lambda k, i=0: float(found[k][i]) if k in found else None
    return {
        "build": found["build"][0] if "build" in found else "",
        "precision": found["build"][1] if "build" in found else "",
        "mpi_ranks": int(found["ranks"][0]) if "ranks" in found else None,
        "nodes": int(found["ranks"][1]) if "ranks" in found else None,
        "domain_box": " x ".join(found["box"][:3]) if "box" in found else "",
        "cells_M": g("box", 3),
        "steps": int(found["steps"][0]) if "steps" in found else None,
        "wall_s": g("wall"), "setup_s": g("setup"), "loop_s": g("loop"), "compute_s": g("compute"),
        "vtk_s": g("vtk"), "checkpoint_s": g("checkpoints"),
        "M_updates_per_s": g("perf", 0), "ms_per_step": g("perf", 1),
        "mem_max_GB": g("mem", 0), "mem_total_GB": g("mem", 2),
        "execution": execution or "",
    }


def collect_runtime(out):
    rows = []
    for log in glob.glob(os.path.join(out, "logs", "solve_*.log")):
        name = os.path.basename(log)[len("solve_"):-len(".log")]
        stats = parse_stats(log)
        row = {"case": name.removesuffix(SUFFIX)}
        row.update(stats or {"execution": "no run statistics in the log (run failed or still running)"})
        rows.append(row)
    return sorted(rows, key=case_order)


# ---------------------------------------------------------------- accuracy

def acc(rows, case, quantity, sim, ref, unit):
    """Append one accuracy row; the difference is in percent of the reference (empty without reference)."""
    if sim is not None:
        rows.append({"case": case, "quantity": quantity, "simulated": sim, "reference": ref,
                     "diff_pct": pct(sim, ref), "unit": unit})


def results(out, pattern):
    """Rows of the first CSV matching the pattern in the result directory (empty if there is none)."""
    paths = glob.glob(os.path.join(out, pattern))
    return read_csv(paths[0]) if paths else []


def collect_accuracy(out):
    rows = []
    for case, what in (("pipe", "Hagen-Poiseuille"), ("pipe_stent", "Hagen-Poiseuille without stent")):
        for r in results(out, f"{case}_pressure_drop{SUFFIX}.csv"):
            acc(rows, case, f"pressure drop over the central half, against {what}",
                num(r["pressure_drop"]), num(r.get("pressure_drop_poiseuille")), "Pa")
            acc(rows, case, "outlet flow rate, against inlet", num(r["outlet_VFR"]), num(r["inlet_VFR"]), "m3/s")

    for r in results(out, f"carreau_summary{SUFFIX}.csv"):
        case, basis = r["case"].removesuffix(SUFFIX), r["radius_basis"].replace("_", " ")
        acc(rows, case, f"pressure gradient, {basis} radius", num(r["G_sim_Pa_m"]), num(r["G_analytical_Pa_m"]), "Pa/m")
        acc(rows, case, f"peak velocity, {basis} radius", num(r["peak_sim_ms"]), num(r["peak_analytical_ms"]), "m/s")
        if r["radius_basis"] == "calibrated" or case == "newtonian":
            for key, text, unit in (("profile_rms_pct", "velocity profile RMS error", "% of peak"),
                                    ("visc_median_pct", "viscosity, median deviation", "%"),
                                    ("stress_median_pct", "shear stress, median deviation", "%")):
                acc(rows, case, f"{text}, {basis} radius", num(r.get(key)), None, unit)
        acc(rows, case, f"change between the last two outputs, {basis} radius", num(r["steady_change"]), None,
            "of peak velocity")

    flows = results(out, f"murray_flows{SUFFIX}.csv")
    if flows:
        last = flows[-1]["output"]
        for r in [r for r in flows if r["output"] == last and r["kind"] != "inlet"]:
            acc(rows, "flow_split", f"{r['kind'].replace('_', ' ')} {r['opening']} ({last}), against Murray share",
                num(r["VFR_m3s"]), num(r["murray_share_m3s"]), "m3/s")
    for s in results(out, f"murray_summary{SUFFIX}.csv")[-1:]:
        acc(rows, "flow_split", f"total outlet flow, against inlet ({s['output']})",
            num(s["outlet_VFR_m3s"]), num(s["inlet_VFR_m3s"]), "m3/s")

    for r in results(out, f"aneurisk_sac_static{SUFFIX}.csv"):
        acc(rows, "aneurisk", "time-averaged sac velocity (volume average of the velocity magnitude)",
            num(r["ane_0_velocity_vol_avg"]), None, "m/s")
    return sorted(rows, key=case_order)


# ---------------------------------------------------------------- output

def write_csv(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore", restval="")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in fields})


def md_table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(lines)


def read_meta(out):
    meta = {}
    path = os.path.join(out, "meta.txt")
    if os.path.exists(path):
        for line in open(path):
            if "=" in line:
                k, v = line.rstrip("\n").split("=", 1)
                meta[k] = v
    return meta


def write_markdown(path, tag, meta, runtime, accuracy):
    lines = [f"# Verification results: {tag}", ""]
    info = [("Date", meta.get("date")), ("Commit", meta.get("git_commit")), ("Host", meta.get("host")),
            ("CPU", meta.get("cpu")), ("GPU", meta.get("gpu")), ("Build", meta.get("build")),
            ("MPI ranks requested", meta.get("np"))]
    lines += [f"- {k}: {v}" for k, v in info if v]
    if runtime:
        lines += ["", "## Run time", "", md_table(
            ["Case", "Build", "Ranks", "Cells [M]", "Steps", "Wall [s]", "Setup [s]", "Time loop [s]",
             "Output [s]", "MUPS", "ms/step", "Peak mem [GB]"],
            [[r["case"], f"{r['build']}, {r['precision']}" if r.get("build") else r["execution"], fmt(r.get("mpi_ranks")),
              fmt(r.get("cells_M"), 3), fmt(r.get("steps")), fmt(r.get("wall_s"), 5), fmt(r.get("setup_s"), 3),
              fmt(r.get("loop_s"), 5), fmt(r.get("vtk_s"), 3), fmt(r.get("M_updates_per_s"), 4),
              fmt(r.get("ms_per_step"), 3), fmt(r.get("mem_total_GB"), 3)] for r in runtime]), "",
            "MUPS: million lattice updates per second of the domain box, compute and communication only. "
            "Peak memory: sum over the ranks."]
    if accuracy:
        lines += ["", "## Accuracy", "", md_table(
            ["Case", "Quantity", "Simulated", "Reference", "Difference [%]", "Unit"],
            [[r["case"], r["quantity"], fmt(r["simulated"]), fmt(r["reference"]),
              f"{r['diff_pct']:+.2f}" if r["diff_pct"] is not None else "", r["unit"]] for r in accuracy])]
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    if len(sys.argv) > 1:
        out = os.path.abspath(sys.argv[1])
    else:
        dirs = [d for d in glob.glob(os.path.join(here, "output", "*")) if os.path.isdir(os.path.join(d, "logs"))]
        if not dirs:
            raise SystemExit("No run_verification.sh output found in tests/verification/output/")
        out = max(dirs, key=os.path.getmtime)
    runtime, accuracy, meta = collect_runtime(out), collect_accuracy(out), read_meta(out)
    write_csv(os.path.join(out, "runtime.csv"), runtime,
              ["case", "build", "precision", "mpi_ranks", "nodes", "domain_box", "cells_M", "steps",
               "wall_s", "setup_s", "loop_s", "compute_s", "vtk_s", "checkpoint_s", "M_updates_per_s",
               "ms_per_step", "mem_max_GB", "mem_total_GB", "execution"])
    write_csv(os.path.join(out, "accuracy.csv"), accuracy,
              ["case", "quantity", "simulated", "reference", "diff_pct", "unit"])
    write_markdown(os.path.join(out, "verification.md"), os.path.basename(out), meta, runtime, accuracy)
    print(f"{len(runtime)} runtime rows, {len(accuracy)} accuracy rows -> {out}/(runtime.csv, accuracy.csv, verification.md)")


if __name__ == "__main__":
    main()
