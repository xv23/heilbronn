#!/usr/bin/env python3
"""Check every saved point set in exact rational arithmetic. Standard library only.

Every coordinate in results/ is read as an exact fraction, so the areas below are
true values, not rounded ones. The last column compares them with the best known
values stored in records.json, whose digits are truncated.
"""
import glob
import itertools
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


def min_area(points):
    best = None
    for a, b, c in itertools.combinations(points, 3):
        s = abs((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]))
        best = s if best is None or s < best else best
    return best / 2


def load(path):
    with open(path) as f:
        d = json.load(f, parse_float=Fraction, parse_int=Fraction)
    return int(d["n"]), [tuple(p) for p in d["points"]]


def status(ratio):
    if ratio > 1 + Fraction(1, 10**9):
        return "ABOVE the stored record: check the source again"
    return "matches" if ratio > 1 - Fraction(1, 10**9) else "below"


def main():
    with open(os.path.join(HERE, "records.json")) as f:
        known = json.load(f)
    rows = []
    for path in sorted(glob.glob(os.path.join(HERE, "results", "n*.json"))):
        n, pts = load(path)
        if len(pts) != n or not all(0 <= v <= 1 for p in pts for v in p):
            sys.exit(f"{path}: wrong number of points, or a point outside the square")
        area = min_area(pts)
        ratio = area / Fraction(known["values"][str(n)])
        rows.append((n, area, ratio))
    print("| n | this search | best known | ratio | |\n|---|---|---|---|---|")
    for n, area, ratio in rows:
        proven = ", proven optimal" if n in known["proven_optimal"] else ""
        print(f"| {n} | {float(area):.13f} | {known['values'][str(n)]} | {float(100 * ratio):.3f} % | {status(ratio)}{proven} |")


if __name__ == "__main__":
    main()
