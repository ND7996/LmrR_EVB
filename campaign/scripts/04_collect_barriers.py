#!/usr/bin/env python3
"""
Step 4 -- collect EVB barriers from qfep output into one table.

Reads  campaign/runs/<SIM_LABEL>/replica<N>/qfep.out
Writes campaign/barriers.csv  (mean +/- SEM per variant, joined to mapping.csv
       and yields.csv), which is what the manuscript reads.

Run:  python3 campaign/scripts/04_collect_barriers.py

A variant with no output gets empty fields. Nothing is invented.
"""
import csv
import glob
import math
import os
import re
import statistics

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUNS = os.path.join(REPO, "campaign/runs")
MAPPING = os.path.join(REPO, "campaign/mapping.csv")
YIELDS = os.path.join(REPO, "campaign/yields.csv")
OUT = os.path.join(REPO, "campaign/barriers.csv")
MIN_REPLICAS = 3

RE_DG = re.compile(r"dG\*?\s*[=:]\s*(-?\d+\.?\d*)", re.I)
RE_DG0 = re.compile(r"dG0\s*[=:]\s*(-?\d+\.?\d*)", re.I)


def parse_qfep(path):
    """Return (dG_act, dG_react) from one qfep output."""
    text = open(path, errors="replace").read()
    m, m0 = RE_DG.search(text), RE_DG0.search(text)
    if m:
        return float(m.group(1)), float(m0.group(1)) if m0 else None

    # fallback: reconstruct from the bin-averaged profile
    pts, started = [], False
    for line in text.splitlines():
        if "bin-averaged" in line.lower() or "part 3" in line.lower():
            started = True
            continue
        if started:
            f = line.split()
            if len(f) >= 4:
                try:
                    pts.append(float(f[3]))
                except ValueError:
                    pass
    if len(pts) > 2:
        base = min(pts[: len(pts) // 2])
        return max(pts) - base, pts[-1] - base
    return None, None


def read_csv(path, key):
    if not os.path.isfile(path):
        return {}
    with open(path, newline="") as fh:
        return {r[key]: r for r in csv.DictReader(fh) if r.get(key)}


def sem(v):
    return statistics.stdev(v) / math.sqrt(len(v)) if len(v) > 1 else None


def main():
    if not os.path.isdir(RUNS):
        print(f"No runs yet: {RUNS}\nSee campaign/README.md, step 3.")
        return

    mapping = read_csv(MAPPING, "sim_label")
    yields = read_csv(YIELDS, "experimental_label")

    rows = []
    for sim in sorted(os.listdir(RUNS)):
        vdir = os.path.join(RUNS, sim)
        if not os.path.isdir(vdir):
            continue
        acts, reacts = [], []
        for out in sorted(glob.glob(os.path.join(vdir, "**", "qfep*.out"), recursive=True)):
            a, r = parse_qfep(out)
            if a is not None:
                acts.append(a)
                if r is not None:
                    reacts.append(r)

        exp = mapping.get(sim, {}).get("experimental_label", "")
        y = yields.get(exp, {})
        rows.append({
            "experimental_label": exp,
            "sim_label": sim,
            "yield_mean": y.get("yield_mean", ""),
            "yield_sem": y.get("yield_sem", ""),
            "dG_act": round(statistics.mean(acts), 2) if acts else "",
            "dG_act_sem": round(sem(acts), 2) if sem(acts) else "",
            "dG_react": round(statistics.mean(reacts), 2) if reacts else "",
            "n_profiles": len(acts),
            "status": "ok" if len(acts) >= MIN_REPLICAS else f"only {len(acts)}",
        })

    wt = next((r for r in rows if r["experimental_label"] == "WT"), None)
    for r in rows:
        if wt and r["dG_act"] != "" and wt["dG_act"] != "":
            r["ddG_act"] = round(r["dG_act"] - wt["dG_act"], 2)
        else:
            r["ddG_act"] = ""

    fields = ["experimental_label", "sim_label", "yield_mean", "yield_sem",
              "dG_act", "dG_act_sem", "ddG_act", "dG_react", "n_profiles", "status"]
    rows.sort(key=lambda r: r["experimental_label"] or "zz")
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    print(f"Wrote {len(rows)} rows to {OUT}\n")
    print(f"{'variant':>8} {'sim':>10} {'n':>3} {'dG*':>7} {'SEM':>6} {'ddG*':>7}  status")
    for r in rows:
        print(f"{r['experimental_label'] or '?':>8} {r['sim_label']:>10} "
              f"{r['n_profiles']:>3} {str(r['dG_act']):>7} "
              f"{str(r['dG_act_sem']):>6} {str(r['ddG_act']):>7}  {r['status']}")


if __name__ == "__main__":
    main()
