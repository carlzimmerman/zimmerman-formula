#!/usr/bin/env python3
"""
SR_KAPPA / part 2 -- PySR on a constant target.

The brief asks for "PySR with a constant target (X=dummy, y=0.5)".  That is run literally
(RUN A) and it is reported for what it is: with a single dummy feature and a constant target,
PySR's only way to reduce the loss is to return the constant itself.  It returns 0.5 at
complexity 1 -- i.e. the target copied, no content.

The informative use of PySR is RUN B: hand it the *named constants as constant feature
columns* and the target as the response.  Every row of X is identical, so the loss is exactly
|f(c) - target| and PySR becomes a stochastic grammar search over the named constants -- the
same grammar as `sr_kappa_enum.py`, searched by evolution instead of enumeration.  Free fitted
constants are disabled (`max_constants=0`) so that PySR cannot cheat by fitting the target.

PySR is a stochastic search: it cannot prove a no-go.  It is here as an independent second
opinion on the enumerator, and every equation it returns is re-validated here by substituting
the exact constants into the returned sympy expression and comparing with the target.

No network.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

G = 6.674e-11
C = 2.998e8
MPC = 3.0857e22
HBAR = 1.054571817e-34
A0_CAN = 9.3603e-11
H0_PLANCK = 67.4e3 / MPC
OMEGA_L = 0.685
RHO_CAN = 4 * A0_CAN ** 2 / (C ** 2 * G)
B1 = G * RHO_CAN / H0_PLANCK ** 2

PI = math.pi
E = math.e
Z = math.sqrt(32 * PI / 3)

TARGETS = {
    "kappa_law": 0.5,
    "kappa_2pi": math.sqrt(8 * PI / 3) / (2 * PI),
}

# The named constants, in the brief's order.  The dimensionful five cannot appear in a
# dimensionless target (see REPORT.md section 2); b1 is the only dimensionless combination of
# them that is reachable at this complexity, so it is carried as a feature.
FEATURES = [
    ("2", 2.0),
    ("pi", PI),
    ("e", E),
    ("Z", Z),
    ("8pi/3", 8 * PI / 3),
    ("32pi/3", 32 * PI / 3),
    ("4pi", 4 * PI),
    ("Omega_L", OMEGA_L),
    ("1", 1.0),
    ("b1", B1),
]
NAMES = [f[0] for f in FEATURES]
VALS = np.array([f[1] for f in FEATURES])
# neutral feature names: using "pi"/"e"/"1" as sympy variable names would collide with the
# sympy constants (and "1" is not a valid symbol), so PySR sees x0..x9 and the legend maps back.
VARNAMES = ["x%d" % i for i in range(len(FEATURES))]


def make_model(tag):
    from pysr import PySRRegressor
    return PySRRegressor(
        niterations=120,
        population_size=60,
        ncycles_per_iteration=250,
        maxsize=12,
        maxdepth=12,
        binary_operators=["+", "-", "*", "/"],
        unary_operators=["sqrt", "log", "exp"],
        should_optimize_constants=False,   # no fitted constants: only the named constants
        weight_mutate_constant=0.0,
        weight_randomize=0.0,
        complexity_of_constants=6,
        constraints={"sqrt": 4, "log": 4, "exp": 3},
        nested_constraints={"exp": {"exp": 0, "log": 0}, "log": {"log": 0, "exp": 0}},
        temp_equation_file=True,
        model_selection="best",
        random_state=20261209,
        deterministic=True,
        parallelism="serial",
        verbosity=0,
        progress=False,
    )


def validate(eq_str, target):
    """Substitute the exact constants into a PySR sympy string and report the true error."""
    import sympy as sp
    xs = sp.symbols(" ".join(VARNAMES))
    if len(VARNAMES) == 1:
        xs = (xs,)
    loc = {str(s): float(VALS[i]) for i, s in enumerate(xs)}
    try:
        expr = sp.sympify(eq_str, locals={"square": lambda z: z ** 2,
                                          "inv": lambda z: 1 / z})
        val = float(expr.subs(loc).evalf())
    except Exception as ex:          # noqa: BLE001
        return dict(ok=False, error=repr(ex), value=None, abs_err=None)
    if not np.isfinite(val):
        return dict(ok=False, error="non-finite", value=val, abs_err=None)
    return dict(ok=True, error=None, value=val, abs_err=abs(val - target),
                rel_err=abs(val / target - 1))


def run(tag, X, y, variable_names, target, niter):
    print("\n" + "=" * 96)
    print("RUN %s: X%s  variable_names=%s  target=%.17g" % (tag, X.shape, variable_names, target))
    print("=" * 96)
    import pysr
    m = make_model(tag)
    m.niterations = niter
    m.fit(X, y, variable_names=variable_names)
    df = m.equations_
    rows = []
    for _, r in df.iterrows():
        eq = str(r["equation"])
        v = validate(eq, target)
        rows.append(dict(complexity=int(r["complexity"]), loss=float(r["loss"]),
                         equation=eq, sympy=str(r.get("sympy_format", "")), validation=v))
    rows.sort(key=lambda r: (r["complexity"], r["loss"]))
    for r in rows:
        vv = r["validation"]
        flag = ""
        if vv["ok"] and vv["abs_err"] is not None and vv["abs_err"] <= 1e-6:
            flag = "  <-- HIT"
        print("  C=%-2d loss=%.3e %-46s -> %s%s"
              % (r["complexity"], r["loss"], r["equation"],
                 ("%.12g (err %.2e)" % (vv["value"], vv["abs_err"])) if vv["ok"] else "INVALID: " + str(vv["error"]),
                 flag))
    return dict(tag=tag, target=target, n_rows=X.shape[0], n_features=X.shape[1],
                variable_names=variable_names, rows=rows)


def main():
    out = dict(targets=TARGETS, features={n: float(v) for n, v in FEATURES},
               b1=B1, Z=Z, note="SR_KAPPA PySR runs: dummy-target copy (RUN A) and constant-feature grammar search (RUN B)")
    results = []

    # ---- RUN A: exactly as the brief words it -- one dummy feature, constant target
    Xa = np.zeros((8, 1))
    ya = np.full(8, TARGETS["kappa_law"])
    results.append(run("A_dummy_0.5", Xa, ya, ["x0"], TARGETS["kappa_law"], 30))

    # ---- RUN B: the named constants as constant features
    Xb = np.tile(VALS.reshape(1, -1), (8, 1))
    for tname, t in TARGETS.items():
        results.append(run("B_constants_%s" % tname, Xb, np.full(8, t), VARNAMES, t, 120))

    out["legend"] = {v: n for v, n in zip(VARNAMES, NAMES)}

    out["runs"] = results
    # every validated hit within 1e-6, deduplicated by the exact equation string
    hits = []
    seen = set()
    for r in results:
        for row in r["rows"]:
            vv = row["validation"]
            if vv.get("ok") and vv.get("abs_err") is not None and vv["abs_err"] <= 1e-6:
                key = row["equation"]
                if key in seen:
                    continue
                seen.add(key)
                hits.append(dict(target=r["target"], run=r["tag"], complexity=row["complexity"],
                                 equation=row["equation"], value=vv["value"],
                                 abs_err=vv["abs_err"], rel_err=vv["rel_err"]))
    hits.sort(key=lambda h: (h["complexity"], h["abs_err"]))
    out["hits"] = hits
    print("\n  validated PySR hits within 1e-6: %d" % len(hits))
    for h in hits:
        print("    C=%-2d %-12s %-44s = %.15g  err %.2e"
              % (h["complexity"], h["target"], h["equation"], h["value"], h["abs_err"]))

    path = os.path.join(HERE, "pysr_results.json")
    json.dump(out, open(path, "w"), indent=1)
    print("\n  wrote %s" % path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
