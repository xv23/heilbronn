#!/usr/bin/env python3
"""Search for good point sets for the Heilbronn triangle problem in the unit square.

    python3 search.py 10 --minutes 5 --workers 6

1. anneal.c places the points roughly, often with an imposed symmetry.
2. Sequential linear programming then refines them: areas are linearised around the
   current points, the smallest is maximised inside a small trust region, and a step
   is kept only if the true minimum area grows. This may break the symmetry.
3. A few points of a good set are thrown elsewhere and the process repeats.

The best set is written to results/nNN.json.
"""
import argparse
import ctypes
import itertools
import json
import math
import multiprocessing as mp
import os
import subprocess
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

HERE = os.path.dirname(os.path.abspath(__file__))


def triples(n):
    return np.array(list(itertools.combinations(range(n), 3))).T


def signed_areas(p, t):
    a, b, c = p[t[0]], p[t[1]], p[t[2]]
    return 0.5 * ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))


def improve(p, t, radius=0.05, tol=1e-13, max_steps=200):
    """Sequential linear programming. Returns (points, minimum area)."""
    n = len(p)
    s = signed_areas(p, t)
    best = np.abs(s).min()
    for _ in range(max_steps):
        if radius < tol:
            break
        sign = np.where(s >= 0, 1.0, -1.0)
        # a triangle cannot lose more than ~2*radius of area in one step: skip the safe ones
        near = np.flatnonzero(np.abs(s) < best + 3 * radius + 1e-9)
        i, j, k = t[:, near]
        g = 0.5 * sign[near]
        x, y = p[:, 0], p[:, 1]
        m = len(near)
        rows = np.tile(np.arange(m), 7)
        cols = np.concatenate([2 * i, 2 * j, 2 * k, 2 * i + 1, 2 * j + 1, 2 * k + 1, np.full(m, 2 * n)])
        vals = np.concatenate([-g * (y[j] - y[k]), -g * (y[k] - y[i]), -g * (y[i] - y[j]),
                               -g * (x[k] - x[j]), -g * (x[i] - x[k]), -g * (x[j] - x[i]), np.ones(m)])
        # unknowns are scaled by the radius, so the solver stays accurate for tiny steps
        a_ub = csr_matrix((vals, (rows, cols)), shape=(m, 2 * n + 1))
        b_ub = (np.abs(s[near]) - best) / radius
        flat = p.ravel()
        lo = np.maximum(-1.0, -flat / radius)
        hi = np.minimum(1.0, (1 - flat) / radius)
        cost = np.zeros(2 * n + 1)
        cost[-1] = -1
        bounds = np.column_stack([np.append(lo, 0.0), np.append(hi, np.inf)])
        r = linprog(cost, A_ub=a_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if r.status != 0:
            radius *= 0.25
            continue
        q = np.clip(flat + radius * r.x[:-1], 0, 1).reshape(n, 2)
        s2 = signed_areas(q, t)
        value = np.abs(s2).min()
        if value > best:
            gain, promised = value - best, radius * r.x[-1]
            p, s, best = q, s2, value
            radius = min(0.2, radius * 2) if gain > 0.7 * promised else radius * (1 if gain > 0.25 * promised else 0.5)
        else:
            radius *= 0.25
    return p, best


def target(n):
    """Cantrell's heuristic estimate of the best area, used only to scale the energy."""
    return (3 * math.log(n - 2) + 3) / (3 * n * n - 14 * n + 18)


def load_anneal():
    lib = os.path.join(HERE, "anneal.so")
    src = os.path.join(HERE, "anneal.c")
    if not os.path.exists(lib) or os.path.getmtime(lib) < os.path.getmtime(src):
        subprocess.run(["cc", "-O3", "-ffast-math", "-march=native", "-shared", "-fPIC", src, "-o", lib, "-lm"], check=True)
    f = ctypes.CDLL(lib).anneal
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_int] * 3 + [ctypes.c_long, ctypes.c_uint64, ctypes.c_double, ctypes.c_double,
                                       ctypes.c_int, ctypes.c_void_p]
    return f


def layouts(n):
    """(symmetry, points on the mirror line, orbit size). At most two points can share a line."""
    out = [(0, 0, 1)]
    if n % 2 == 0:
        out += [(1, 0, 2)] * 2 + [(3, 0, 2), (3, 2, 2), (4, 0, 2), (4, 2, 2)]
    else:
        out += [(3, 1, 2), (4, 1, 2)] * 2
    if n % 4 == 0:
        out += [(2, 0, 4)] * 4
    return out


def worker(n, seed, deadline, queue):
    rng = np.random.default_rng(seed)
    anneal, t, area, shapes = load_anneal(), triples(n), target(n), layouts(n)
    best, runs = 0.0, 0

    def run(p, sym, axis, moves, hot, fresh):
        p = np.ascontiguousarray(p, dtype=float).copy()
        anneal(n, sym, axis, moves, int(rng.integers(1 << 62)), area, hot, fresh, p.ctypes.data)
        return improve(p, t, radius=0.01, tol=1e-6)

    while time.time() < deadline:
        sym, axis, size = shapes[rng.integers(len(shapes))]
        home, value = run(np.zeros((n, 2)), sym, axis, 600000, 0.1, 1)
        stale, limit = 0, 12
        while True:
            runs += 1
            if value > best * (1 + 1e-9):
                fine, fine_value = improve(home, t, radius=1e-3)
                best = max(best, fine_value)
                queue.put(("best", fine_value, fine.tolist(), seed))
            if stale > limit or time.time() > deadline:
                break
            # ruin and recreate: throw one to three orbits elsewhere, then settle again
            trial = home.copy()
            heads = np.concatenate([np.arange(axis), np.arange(axis, n, size)])
            who = rng.choice(heads, min(len(heads), rng.integers(1, 4)), replace=False)
            trial[who] = rng.random((len(who), 2))
            trial, v = run(trial, sym, axis, 150000, 0.02, 0)
            if v > value * (1 + 1e-7):
                home, value, stale = trial, v, 0
                limit = 60 if value > 0.9 * best else 12
            else:
                stale += 1
    queue.put(("done", runs, None, seed))


def path_for(n):
    return os.path.join(HERE, "results", f"n{n:02d}.json")


def saved_value(n):
    try:
        with open(path_for(n)) as f:
            return json.load(f)["min_area"]
    except FileNotFoundError:
        return 0.0


def search(n, minutes, workers, seed):
    queue = mp.Queue()
    began = time.time()
    seeds = [seed * 1000 + i for i in range(workers)]
    procs = [mp.Process(target=worker, args=(n, s, began + 60 * minutes, queue)) for s in seeds]
    load_anneal()  # compile once, before the workers start
    for p in procs:
        p.start()
    best, hits, runs, done = saved_value(n), {}, 0, 0
    while done < workers:
        kind, value, points, who = queue.get()
        if kind == "done":
            runs, done = runs + value, done + 1
            continue
        hits[who] = value
        if value > best * (1 + 1e-10):
            best = value
            with open(path_for(n), "w") as f:
                json.dump({"n": n, "min_area": value, "points": points}, f, indent=1)
            print(f"n={n} {value:.15f} after {time.time() - began:.0f} s", flush=True)
    for p in procs:
        p.join()
    agree = sum(v > best * (1 - 1e-8) for v in hits.values())
    print(f"n={n} final {best:.15f}  runs={runs}  workers agreeing={agree}/{workers}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("n", type=int, nargs="+")
    ap.add_argument("--minutes", type=float, default=5, help="per n (default: 5)")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    for n in a.n:
        search(n, a.minutes, a.workers, a.seed)
