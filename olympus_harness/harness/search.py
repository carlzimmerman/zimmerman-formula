"""Counted brute-force search over a declared family of formulas.

The family is data, not code, so the null test and the mutation check can
re-run exactly the search that produced a claim. Every candidate is counted.
"""
from fractions import Fraction

import numpy as np

F1 = {
    "id": "F1",
    "int_max": 12,
    "powers": ["-2", "-1", "-1/2", "1/2", "1", "2"],
    "pi_powers": [-1, 1],
}
SAME = 1e-12  # relative difference below which two values count as one


def raw_values(constants: dict, spec: dict = F1) -> np.ndarray:
    """Every positive candidate value, unsorted: enough where only the
    distance to a target matters (the mutant runs)."""
    n = spec["int_max"]
    A = np.arange(1.0, n + 1)
    B = np.concatenate([np.arange(-n, 0.0), np.arange(1.0, n + 1)])
    out = []
    for value in constants.values():
        for ps in spec["powers"]:
            base = float(value) ** float(Fraction(ps))
            ab = np.outer(A, 1 / A) * base
            out.append(ab.ravel())
            out.append(((A[:, None, None] * base + B[None, :, None]) / A[None, None, :]).ravel())
            out.extend((ab * np.pi ** q).ravel() for q in spec["pi_powers"])
    v = np.concatenate(out)
    return v[np.isfinite(v) & (v > 0)]


class Family:
    """All positive values of the declared templates, sorted and de-duplicated.

    T1: a * C**p / b
    T2: (a * C**p + b) / c      (b != 0, either sign)
    T3: a * pi**q * C**p / b
    """

    def __init__(self, constants: dict, spec: dict = F1):
        self.names, self.spec = list(constants), spec
        n = spec["int_max"]
        A = np.arange(1, n + 1)
        B = np.concatenate([np.arange(-n, 0), np.arange(1, n + 1)])
        cols = []

        def add(t, v, ci, pi, a, b=0, c=0, q=0):
            v = np.asarray(v, dtype=float).ravel()
            full = [np.broadcast_to(np.asarray(x), np.shape(a)).ravel()
                    for x in (t, ci, pi, a, b, c, q)]
            cols.append((v, *full))

        for ci, name in enumerate(self.names):
            for pi, ps in enumerate(spec["powers"]):
                base = float(constants[name]) ** float(Fraction(ps))
                a, b = np.meshgrid(A, A, indexing="ij")
                add(1, a * base / b, ci, pi, a, b)
                a3, b3, c3 = np.meshgrid(A, B, A, indexing="ij")
                add(2, (a3 * base + b3) / c3, ci, pi, a3, b3, c3)
                for q in spec["pi_powers"]:
                    add(3, a * np.pi ** q * base / b, ci, pi, a, b, 0, q)

        v = np.concatenate([c[0] for c in cols])
        meta = np.stack([np.concatenate([c[i] for c in cols]) for i in range(1, 8)])
        self.n_raw = int(v.size)
        ok = np.isfinite(v) & (v > 0)
        v, meta = v[ok], meta[:, ok]
        cost = meta[3] + np.abs(meta[4]) + meta[5] + 100 * meta[0]
        order = np.lexsort((cost, v))
        v, meta = v[order], meta[:, order]
        keep = np.ones(v.size, dtype=bool)
        keep[1:] = v[1:] > v[:-1] * (1 + SAME)
        self.vals, self.meta = v[keep], meta[:, keep].astype(int)
        self.n_distinct = int(self.vals.size)

    def formula(self, i: int) -> str:
        t, ci, pi, a, b, c, q = (int(x) for x in self.meta[:, i])
        ps = self.spec["powers"][pi]
        cp = self.names[ci] if ps == "1" else f"{self.names[ci]}**({ps})"
        if t == 1:
            return f"{a}*{cp}/{b}"
        if t == 2:
            return f"({a}*{cp} + {b})/{c}"
        return f"{a}*pi**({q})*{cp}/{b}"

    def nearest(self, x: float) -> int:
        j = int(np.searchsorted(self.vals, x))
        cand = [k for k in (j - 1, j) if 0 <= k < self.n_distinct]
        return min(cand, key=lambda k: abs(self.vals[k] - x))

    def min_dist(self, x) -> np.ndarray:
        """Distance from each x to the nearest family value."""
        x = np.atleast_1d(np.asarray(x, dtype=float))
        j = np.searchsorted(self.vals, x)
        lo = np.abs(x - self.vals[np.clip(j - 1, 0, self.n_distinct - 1)])
        hi = np.abs(x - self.vals[np.clip(j, 0, self.n_distinct - 1)])
        return np.minimum(lo, hi)

    def other_min_dist(self, x: float, own_value: float) -> float:
        """Distance from x to the nearest family value that is not own_value."""
        j = int(np.searchsorted(self.vals, x))
        best = float("inf")
        for k in range(max(0, j - 3), min(self.n_distinct, j + 3)):
            if abs(self.vals[k] - own_value) <= SAME * abs(own_value):
                continue
            best = min(best, abs(self.vals[k] - x))
        return best

    def best(self, x: float, top: int = 1) -> list:
        """The nearest family members to x, with the count of tries."""
        j = int(np.searchsorted(self.vals, x))
        idx = sorted(range(max(0, j - top), min(self.n_distinct, j + top)),
                     key=lambda k: abs(self.vals[k] - x))[:top]
        return [{"formula": self.formula(k), "value": float(self.vals[k]),
                 "rel_error": float(abs(self.vals[k] - x) / abs(x)) if x else None}
                for k in idx]
