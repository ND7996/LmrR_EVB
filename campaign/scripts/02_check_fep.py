#!/usr/bin/env python3
"""
Step 2 -- check a Q FEP file before running production.

A usable EVB FEP file must have:
  - an integer total charge in EACH state
  - a non-empty [bond_types] section (the Morse parameters)
  - a real [off_diagonals] line: no <FIX> placeholder, and H12 not zero

Run:  python3 campaign/scripts/02_check_fep.py <file.fep> [more.fep ...]
      (no arguments: checks the four files in concerted/input/)

Exit status is 1 while any file is unusable.
"""
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULTS = [
    "concerted/input/fep/LMRR_WT2.fep",
    "concerted/input/fep/LMRR_WT3.fep",
    "concerted/input/fep/LMRR_WT4.fep",
    "concerted/input/fixed.fep",
]


def sections(path):
    """Split a .fep file into {section name: [lines]}, comments stripped."""
    out, cur = {}, None
    for raw in open(path, errors="replace"):
        line = raw.split("#")[0].split("!")[0].strip()
        if not line:
            continue
        if line.startswith("["):
            cur = line.strip("[]").strip().lower()
            out.setdefault(cur, [])
        elif cur:
            out[cur].append(line)
    return out


def check(path):
    if not os.path.isfile(path):
        print(f"  missing: {path}")
        return False

    sec = sections(path)
    ok = True
    print(f"\n=== {os.path.relpath(path, REPO)} ===")

    # --- charges ---
    q1 = q2 = 0.0
    n = 0
    for line in sec.get("change_charges", []):
        f = line.split()
        try:
            q1 += float(f[1])
            q2 += float(f[2])
            n += 1
        except (IndexError, ValueError):
            pass
    print(f"  atoms {n}   q(state 1) = {q1:+.4f}   q(state 2) = {q2:+.4f}")
    for name, q in (("state 1", q1), ("state 2", q2)):
        if abs(q - round(q)) > 1e-3:
            print(f"  FAIL  {name} charge is not an integer ({q - round(q):+.4f} off)")
            ok = False

    # --- Morse parameters ---
    if not sec.get("bond_types"):
        print("  FAIL  [bond_types] empty -- no Morse parameters")
        ok = False
    else:
        print(f"  bond types: {len(sec['bond_types'])}")

    # --- H12 ---
    offd = sec.get("off_diagonals", [])
    if not offd:
        print("  FAIL  [off_diagonals] empty -- H12 undefined")
        ok = False
    elif any("<FIX>" in l for l in offd):
        print("  FAIL  [off_diagonals] still has the <FIX> placeholder")
        ok = False
    else:
        for l in offd:
            f = l.split()
            if len(f) >= 6:
                try:
                    A, mu = float(f[4]), float(f[5])
                except ValueError:
                    continue
                print(f"  H12: A_ij = {A}, mu_ij = {mu}")
                if A == 0.0 and mu == 0.0:
                    print("  FAIL  H12 is zero -- states uncoupled, no barrier")
                    ok = False

    print("  ->", "PASS" if ok else "NOT USABLE")
    return ok


if __name__ == "__main__":
    args = sys.argv[1:] or [os.path.join(REPO, p) for p in DEFAULTS]
    sys.exit(0 if all([check(p) for p in args]) else 1)
