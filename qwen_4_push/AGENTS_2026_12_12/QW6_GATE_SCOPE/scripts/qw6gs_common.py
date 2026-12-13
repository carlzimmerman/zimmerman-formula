"""QW6_GATE_SCOPE common code: read-only loaders and the frozen arithmetic.

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical and alt are computed and reported separately; never pooled.
Repo-relative paths only; every loader reads a committed record file and nothing else.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = LANE.parents[2]
ASTRA = REPO / 'astra_63_push'
JOIN = ASTRA / 'join'
HCR = REPO / 'closure_2026_12_08' / 'HCR1_hud_joint_corner'
FRD = REPO / 'closure_2026_11_19' / 'FRD1_frida_udg_sealed_prediction'
QG = REPO / 'qwen_4_push' / 'instructions_from_claude' / '01_OPEN_QUESTIONS.md'

TERM = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; '
        'footings never pooled; adopts nothing; changes no gate word.')

FOOTS = ('canonical', 'alt')
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}   # m/s^2, never pooled

# Record constants, read not invented.
DTA = 11.81          # Delta_ta, CFG556 / FDP1
SHARE = 5.41         # the fitted share
LINE = -0.10         # G10c line, PRX1 section 5


def jload(path):
    with open(path, encoding='utf-8') as fp:
        return json.load(fp)


def rows(path):
    with open(path, encoding='utf-8', newline='') as fp:
        yield from csv.DictReader(fp)


# ---------------------------------------------------------------- the record's debit
def debit(F, m, D=DTA):
    """Overlap.lean's debit: fraction of the local uniform field withdrawn in [1, 3.5] r_ta.

    Exact copy of `noncomputable def debit (F m : R) := m*(1181/100-F)/((1-F)*((7/2)^3-1))`.
    """
    return m * (D - F) / ((1.0 - F) * ((3.5 ** 3) - 1.0))


def two_host_bound(F, m=1.0, D=DTA):
    """Exact equal-capacity two-host ceiling: c <= 2 - 2 d (Overlap.equal_capacity)."""
    d = debit(F, m, D)
    return d, 2.0 - 2.0 * d


# ---------------------------------------------------------------- exact sphere geometry
def sphere_volume(R):
    return 4.0 * math.pi * R ** 3 / 3.0


def sphere_overlap(R1, R2, s):
    """Exact intersection volume of two solid spheres, radii R1, R2, centre separation s."""
    if s >= R1 + R2:
        return 0.0
    if s <= abs(R1 - R2):
        return sphere_volume(min(R1, R2))
    return (math.pi * (R1 + R2 - s) ** 2
            * (s * s + 2.0 * s * (R1 + R2) - 3.0 * (R1 - R2) ** 2) / (12.0 * s))


def shell_intersection(Ri, Ro, ri, ro, s):
    """|shell_i cap shell_j| with shells (ri,Ro) etc. Exact by inclusion-exclusion of balls."""
    return (sphere_overlap(Ro, ro, s) - sphere_overlap(Ro, ri, s)
            - sphere_overlap(Ri, ro, s) + sphere_overlap(Ri, ri, s))


def shell_volume(Ri, Ro):
    return sphere_volume(Ro) - sphere_volume(Ri)


def shell_union(Ri, Ro, ri, ro, s):
    """|shell_i union shell_j|, exact."""
    inter = shell_intersection(Ri, Ro, ri, ro, s)
    return shell_volume(Ri, Ro) + shell_volume(ri, ro) - inter


def overlap_fraction(Ri, Ro, ri, ro, s):
    """Fraction of shell i's own volume lying inside shell j."""
    return shell_intersection(Ri, Ro, ri, ro, s) / shell_volume(Ri, Ro)


# ---------------------------------------------------------------- max flow (scipy)
def build_flow(nodes, edges, source, sink):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_flow
    us = np.array([e[0] for e in edges], dtype=np.int32)
    vs = np.array([e[1] for e in edges], dtype=np.int32)
    cs = np.array([e[2] for e in edges], dtype=np.int64)
    g = csr_matrix((cs, (us, vs)), shape=(nodes, nodes))
    res = maximum_flow(g, source, sink)
    return int(res.flow_value), res.flow, g


def reachable_from(cap, flow, source, nodes):
    """Source side of the min cut: BFS on residual capacity cap - flow > 0."""
    residual = (cap - flow).tocsr()
    seen = np.zeros(nodes, dtype=bool)
    seen[source] = True
    stack = [source]
    indptr, indices, data = residual.indptr, residual.indices, residual.data
    while stack:
        u = stack.pop()
        for k in range(indptr[u], indptr[u + 1]):
            if data[k] > 0 and not seen[indices[k]]:
                seen[indices[k]] = True
                stack.append(indices[k])
    return seen
