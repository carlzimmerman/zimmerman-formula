"""QW5 J DERIVE — F4, the record's own maximal variational span at eta = 10, over the A4 class.

A4's S3 evaluated 192 states at eta = 10 and reported zeros on 48 of them (real s = 0.53-0.70 absolute, smallest
min |Delta|/median = 2.6e-14), reading them as bounded interface modes and keeping "KL HOLDS with a shift".
The main run's F4 cell tests only S*; this script re-measures the class: the 64 parameter corners of A4's grid,
theta in {0, 1}, m_L = 0, e = 0, at eta = 10, on a coarse window around the reported zeros (Re s-hat in
[0.045, 0.4], Im in [-0.5, 0.5]) plus the frozen 8 x 13 scan for every state whose coarse minimum is small.

Run:  python3 qw5j_f4class.py     (writes qw5j_f4class.out / qw5j_f4class.json)
Information only: adopts nothing, changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.
"""
import sys, json, time, itertools
import sympy as sp
import mpmath as mp

from qw5j_pencil import build_symbols, Pencil

T0 = time.time()
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


F = sp.Rational
SYM = build_symbols()
say("== the A4 class at eta = 10, e = 0: 64 corners x theta, the coarse window, then the frozen scan")
GRID = dict(a=[F(1, 2), F(2)], Hl=[F(1, 2), F(2)], gam=[F(1, 2), F(2)], P0=[F(0), F(7, 10)],
            A0=[F(0), F(3, 10)], Q0=[F(4, 5), F(5, 4)])
COARSE_RE = [F(45, 1000), F(1, 20), F(3, 50), F(7, 100), F(9, 100), F(12, 100), F(1, 5), F(2, 5)]
COARSE_IM = [F(-1, 2), F(-1, 4), F(0), F(1, 4), F(1, 2)]
RE8 = [F(float(x)).limit_denominator(10 ** 6) for x in [0.05, 0.186, 0.321, 0.457, 0.593, 0.729, 0.864, 1.0]]
IM13 = [F(float(x)).limit_denominator(10 ** 6) for x in [-1.5, -1.25, -1.0, -0.75, -0.5, -0.25, 0.0,
                                                         0.25, 0.5, 0.75, 1.0, 1.25, 1.5]]

res = []
nz = 0
worst = None
for vals in itertools.product(*GRID.values()):
    a, Hl, gam, P0, A0, Q0 = vals
    for th in (0, 1):
        par = {SYM["a"]: a, SYM["Hl"]: Hl, SYM["Ht"]: F(1), SYM["gam"]: gam, SYM["P0"]: P0, SYM["A0"]: A0,
               SYM["Q0"]: Q0, SYM["th"]: sp.Integer(th), SYM["sE"]: sp.Integer(1), SYM["K"]: sp.Integer(1),
               SYM["mL"]: sp.Integer(0), SYM["er"]: sp.Integer(0)}
        P = Pencil(SYM, par)
        ds = [P.delta(sh, sp.Integer(10), dps=60) for sh in [(r, i) for r in COARSE_RE for i in COARSE_IM]]
        ds = [d for d in ds if d["Delta"] is not None]
        if not ds:
            continue
        mn = min(d["Delta"] for d in ds)
        med0 = sorted(d["Delta"] for d in ds)[len(ds)//2]
        ratio_coarse = float(mn/med0)
        tag = dict(a=str(a), Hl=str(Hl), gam=str(gam), P0=str(P0), A0=str(A0), Q0=str(Q0), theta=th,
                   coarse_ratio=ratio_coarse, nbad=len(COARSE_RE)*len(COARSE_IM) - len(ds))
        if ratio_coarse < 1e-2:            # refine with the frozen scan + a local grid
            fullp = []
            for r in RE8:
                for i in IM13:
                    d = P.delta((r, i), sp.Integer(10), dps=60)
                    if d["Delta"] is not None:
                        fullp.append((d["Delta"], (r, i)))
            medf = sorted(x[0] for x in fullp)[len(fullp)//2]
            best = min(fullp, key=lambda z: z[0])
            coarsep = []
            for r in COARSE_RE:
                for i in COARSE_IM:
                    d = P.delta((r, i), sp.Integer(10), dps=60)
                    if d["Delta"] is not None:
                        coarsep.append((d["Delta"], (r, i)))
            bestc = min(coarsep, key=lambda z: z[0])
            r0, i0 = float(bestc[1][0]), float(bestc[1][1])
            for it in range(2):
                wr, wi = 0.02/(2**it), 0.05/(2**it)
                for k in range(7):
                    for l in range(5):
                        rr = min(max(r0 - wr + 2*wr*k/6, 0.045), 0.4)
                        ii = min(max(i0 - wi + 2*wi*l/4, -0.5), 0.5)
                        sh = (F(float(rr)).limit_denominator(10 ** 9), F(float(ii)).limit_denominator(10 ** 9))
                        d = P.delta(sh, sp.Integer(10), dps=60)
                        if d["Delta"] is not None and d["Delta"] < bestc[0]:
                            bestc = (d["Delta"], sh)
                r0, i0 = float(bestc[1][0]), float(bestc[1][1])
            tag.update(full_ratio=float(best[0]/medf), full_min=str(best[0]), full_arg=[str(best[1][0]), str(best[1][1])],
                       ratio=float(bestc[0]/medf), arg=[str(bestc[1][0]), str(bestc[1][1])],
                       zero=bool(bestc[0] < mp.mpf('1e-6')*medf))
            nz += tag["zero"]
            if worst is None or tag["ratio"] < worst["ratio"]:
                worst = tag
            say("   %s theta=%d: coarse %.2e -> refined ratio %.3e at %s -> %s"
                % (dict(a=str(a), Hl=str(Hl), gam=str(gam), P0=str(P0), A0=str(A0), Q0=str(Q0)), th,
                   ratio_coarse, tag["ratio"], tag["arg"], "ZERO" if tag["zero"] else "no zero"))
        res.append(tag)
say("== states scanned: %d; states with a refined zero: %d" % (len(res), nz))
if worst:
    say("   smallest refined ratio over the class: %.3e at %s theta=%d, s-hat %s"
        % (worst["ratio"], dict(a=worst["a"], Hl=worst["Hl"], gam=worst["gam"], P0=worst["P0"],
                                A0=worst["A0"], Q0=worst["Q0"]), worst["theta"], worst["arg"]))
out = dict(lane="QW5_J_DERIVE", item="F4 class at eta = 10, e = 0", n_states=len(res), n_zero=int(nz),
           worst=worst, rows=res, seconds=round(time.time() - T0, 1), log=LOG)
json.dump(out, open("qw5j_f4class.json", "w"), indent=1, default=str)
open("qw5j_f4class.out", "w").write("\n".join(LOG) + "\n")
say("done", out["seconds"], "s")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
