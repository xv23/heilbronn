#!/usr/bin/env python3
"""Draw each saved point set, with its smallest triangles, as figures/nNN.svg."""
import glob
import itertools
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SIZE, PAD = 400, 16


def area(a, b, c):
    return abs((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])) / 2


def svg(n, pts):
    tri = [(area(*t), t) for t in itertools.combinations(pts, 3)]
    least = min(v for v, _ in tri)
    small = [t for v, t in tri if v < least * (1 + 1e-7)]
    at = lambda p: (PAD + p[0] * SIZE, PAD + (1 - p[1]) * SIZE)
    side = SIZE + 2 * PAD
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {side} {side}" role="img">',
           f"<title>{n} points, {len(small)} smallest triangles of area {least:.10f}</title>",
           f'<rect width="{side}" height="{side}" fill="#fff"/>',
           f'<rect x="{PAD}" y="{PAD}" width="{SIZE}" height="{SIZE}" fill="none" stroke="#1d2433" stroke-width="1.5"/>']
    for t in small:
        out.append('<polygon points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in map(at, t))
                   + '" fill="#2f6fde" fill-opacity=".10" stroke="#2f6fde" stroke-opacity=".45" stroke-width=".8"/>')
    for x, y in map(at, pts):
        out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.5" fill="#1d2433"/>')
    return "\n".join(out + ["</svg>\n"])


if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    for path in sorted(glob.glob(os.path.join(HERE, "results", "n*.json"))):
        with open(path) as f:
            d = json.load(f)
        with open(os.path.join(HERE, "figures", f"n{d['n']:02d}.svg"), "w") as f:
            f.write(svg(d["n"], d["points"]))
