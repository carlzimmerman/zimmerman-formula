#!/usr/bin/env python3
"""NWT31R step 4 (i) and (ii). python3 -B step4.py contract | scatter  -> step4_contract.out, step4_scatter.out
(i) other contraction formulas: none; Blumenthal et al. 1986 (circles, r_i M_i(r_i) = r_f [M_b(r_f) + M_c(r_i)]); Gnedin et al. 2004 (the same with M at rbar = 0.85 R200 (r/R200)^0.8, no crossing of shells).
The initial total is M_c 6.41/5.41. Both are solved exactly (bisection). Clusters and groups keep the lane's formula in this table except in the 'none' line.
(ii) scatter in the count (dex in lump mass) and in concentration (dex) per disc galaxy, same draws for both arms. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys
from rlib import *; import rlib
def shells(D, R2, MbF, r, kind):
    """D(r) uncontracted lump mass (vectorised), MbF(r) final baryons inside r; returns the contracted lump mass at r"""
    bar = (lambda x: x) if kind == "B86" else (lambda x: .85 * R2 * (x / R2) ** .8); B = MbF(bar(r)); lo = np.log(r * .3 + 0 * B); hi = np.log(r * 300 + 0 * B)
    for _ in range(45):
        m = .5 * (lo + hi); d = D(bar(np.exp(m))); up = np.exp(m) * d * 6.41 / 5.41 > r * (d + B); hi = np.where(up, m, hi); lo = np.where(up, lo, m)
    return D(np.exp(.5 * (lo + hi)))
def r2(M, z): return (3 * M / (800 * math.pi * rhoc(z))) ** (1 / 3)
def sp(arm, f, kind, s=1., cf=.8, ds=None, dc=None, res=False):
    if kind in ("C20", None): return sparc(arm, f, s=s, cf=cf, con=kind, ds=ds, dc=dc)
    num = den = 0.
    for q in S:
        Mb = np.maximum(q["Mb"], 0); ok = (q["Mb"] > 0) & (q["Mo"] > 0)[:, None]; r = q["r"]; o = np.empty_like(Mb); lr = np.log(r[:, 0])
        for j in range(Mb.shape[1]):
            Mt = float(q["Mt"][0, j]); M = float(m200(Mt)); D = lambda x: lump(M, x, 0., s, cf); mb = np.maximum(Mb[:, j], 1.)
            def BF(x): return np.where(x > r[-1, 0], np.minimum(mb[-1] * x / r[-1, 0], max(Mt, mb[-1])), np.where(x < r[0, 0], mb[0] * (x / r[0, 0]) ** 2, np.exp(np.interp(np.log(x), lr, np.log(mb)))))
            o[:, j] = shells(D, r2(M, 0.), BF, r[:, 0], kind)
        m = combine(arm, law(Mb, r, f), Mb, o); e = np.where(ok, np.log10(np.maximum(q["Mo"], 1e-30))[:, None] - np.log10(np.maximum(m, 1e-30)), 0); W = np.where(ok, q["w"][:, None], 0)
        a = (W * e * e).sum(0); b = W.sum(0); j = int(np.argmin(a / np.maximum(b, 1e-30))); num += a[j]; den += b[j]
    return math.sqrt(num / den)
def lens(arm, f, kind, s, cf, z, out=None):
    def F(Mb, r):
        r = np.maximum(np.asarray(r, float), 1e-6); M = float(m200(Mb)); D = lambda x: lump(M, x, z, s, cf, out)
        C = shells(D, r2(M, z), lambda x: Mb + 0 * x, r, kind) if kind in ("B86", "G04") else contract(D(r), Mb, kind); return combine(arm, law(Mb, r, f), Mb + 0 * r, C)
    return F
if __name__ == "__main__":
    OUT = []; w = sys.argv[1]
    def P(s): print(s, flush=True); OUT.append(s)
    if w == "contract":
        import rhot as Hc
        K = KRR(); L = LI(); P("contraction formula: G10a rms (line 0.0660), KRR (73.68), Li et al. at z 0.19 (30.58), X-COP and groups with the same formula where it can be used")
        for kind in ("C20", None, "G04", "B86"):
            for arm, f in (("max", "canonical"), ("max", "alt"), ("bc", "canonical")):
                for s, cf in ((1., .8),) + (((.7, .67), (1.1, .67)) if arm == "bc" else ((.7, .67),)):
                    q = FEET.index(f); k = K.chi2(sum(K.parts(q, lens(arm, f, kind, s, cf, .3)))); l = L.chi2(sum(L.parts(lens(arm, f, kind, s, cf, .19)))); k4 = K.chi2(sum(K.parts(q, lens(arm, f, kind, s, cf, .3, 4.)))); l4 = L.chi2(sum(L.parts(lens(arm, f, kind, s, cf, .19, 4.))))
                    h = f"X-COP {Hc.xcop(arm, f, s=s, cf=cf, con=kind):+.3f} groups {Hc.groups(arm, f, s=s, cf=cf, con=kind)[0]:+.3f}" if kind in ("C20", None) else ""
                    P(f"{str(kind):5s} {arm:4s} {f if arm != 'bc' else 'no law':9s} s {s} c {cf}: G10a {sp(arm, f, kind, s, cf):.4f} | cut KRR {k:.0f} Li {l:.1f} | on to 4 R200 KRR {k4:.0f} Li {l4:.1f} {h}")
        for kind in (None, "G04"):
            T = [(sp("bc", "canonical", kind, s, cf), s, cf) for cf in (.67, .8, 1.) for s in ((.8, .9, 1., 1.1, 1.2, 1.4, 1.6) if kind is None else (1., 1.2, 1.4))]; b = min(T); P(f"lump alone, {kind}: least G10a over s, concentration {b[0]:.4f} at s {b[1]} c {b[2]}; settings under 0.0660: " + ", ".join(f"({s}, {c}: {v:.4f}, X-COP {Hc.xcop('bc', 'canonical', s=s, cf=c, con=kind if kind is None else 'C20'):+.3f})" for v, s, c in T if v <= .066))
    else:
        rng = np.random.default_rng(31); P("scatter per disc galaxy: G10a rms, median and 16 to 84 per cent of 60 draws; no scatter first")
        n = len(S); Z = rng.normal(size=(60, 2, n))
        for sm, sc in ((0., 0.), (.16, .11), (.2, .16), (.3, .16)):
            for arm, f, s, cf in (("max", "canonical", 1., .8), ("max", "alt", 1., .8), ("bc", "canonical", 1., .8), ("bc", "canonical", 1.125, .67)):
                v = [sparc(arm, f, s=1., cf=cf, ds=s * 10 ** (sm * z[0]), dc=10 ** (sc * z[1] - .11 * 0)) for z in (Z if sm else Z[:1])]
                P(f"mass {sm:.2f} dex, concentration {sc:.2f} dex: {arm:4s} {f if arm != 'bc' else 'no law':9s} s {s} c {cf}: {np.median(v):.4f}" + (f" ({np.percentile(v, 16):.4f} to {np.percentile(v, 84):.4f}), draws under 0.0660: {sum(np.array(v) <= .066)} of {len(v)}" if sm else ""))
    open(os.path.join(HERE, f"step4_{w}.out"), "w").write("\n".join(OUT) + "\n")
