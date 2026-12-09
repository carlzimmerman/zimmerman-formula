"""
SRF2 PySR leg (section 5): regression of the needed shift (HUD rows: their D; SPARC rows: 0) on the cleaned
speed-free features, train half of SR_LAW's mask_r1; operator sets O1 {+,-,*,/} and O2 (+ exp, log, square), maxsize
12 and 25, seeds 0 and 1, each footing.  Every front expression is graded in full under E1 with F = clip(pred, -3, 0)
(the shift that removes a residual D is -D, i.e. F = D).  Checkpointed per run in work/parts/PYSR_*.json.

Run:  python3 -B srf2_pysr.py      No network.
"""
import os, sys, json, time, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srf2_core as C   # noqa: E402

PARTS = os.path.join(HERE, "work", "parts")
cols = json.load(open(os.path.join(HERE, "srf2_leak.json")))["clean_cols"]
D = C.Data()


def main():
    from pysr import PySRRegressor
    import sympy
    for foot, ops, mx, seed in itertools.product(C.FOOTS, ("O1", "O2"), (12, 25), (0, 1)):
        tag = f"PYSR_{foot}_{ops}_m{mx}_s{seed}"
        fn = os.path.join(PARTS, tag + ".json")
        if os.path.exists(fn):
            continue
        Pr = C.Problem(D, foot, 1, cols)
        X = Pr.Xrows
        y = np.r_[D.row[foot]["Dh"], np.zeros(len(D.sr_idx))]
        w = np.r_[np.full(D.nH, 0.5 / D.nH), np.full(len(D.sr_idx), 0.5 / len(D.sr_idx))]
        tr = D.mask
        t0 = time.time()
        m = PySRRegressor(niterations=40, populations=15, population_size=27,
                          binary_operators=["+", "-", "*", "/"],
                          unary_operators=[] if ops == "O1" else ["square", "exp", "log"],
                          maxsize=mx, elementwise_loss="L1DistLoss()", temp_equation_file=True,
                          deterministic=True, parallelism="serial", random_state=seed, verbosity=0,
                          progress=False, model_selection="best")
        m.fit(X[tr], y[tr], weights=w[tr])
        xs = sympy.symbols("x0:%d" % len(cols))
        graded = []
        for _, r in m.equations_.iterrows():
            e = r["sympy_format"]
            f = sympy.lambdify(xs, e, "numpy")
            expr = str(e)
            for i, nm in enumerate(Pr.feats):
                expr = expr.replace("x%d" % i, nm) if False else expr
            g = Pr.grade_fn(lambda XX, f=f: f(*[XX[:, i] for i in range(XX.shape[1])]),
                            "%s   [x_i = %s]" % (str(e), ",".join(Pr.feats)), int(r["complexity"]),
                            C.E.n_const(str(r["equation"])))
            g["sr_loss"] = float(r["loss"])
            graded.append(g)
        json.dump(dict(spec=dict(tag=tag, foot=foot, e=1, ops=ops, cap=mx, seed=seed, cols=cols, pysr=True),
                       members=int(len(m.equations_)), graded=graded, secs=time.time() - t0),
                  open(fn, "w"), default=float)
        print(tag, "front", len(m.equations_), "secs %.0f" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
