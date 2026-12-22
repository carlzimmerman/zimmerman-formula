#!/usr/bin/env python3
"""NWT31 Milky Way row: G12's rule (g12_rule.py, both scorers unedited) on the published DR4 papers, with the model's curve in place of form B's sealed one."""
from nwt31_lib import *
_p = os.path.join(UP, "..", "MGR1_milky_way_gate_rescore"); sys.path.insert(0, _p); os.environ.pop("DIAG_RMAX", None)
with contextlib.redirect_stdout(io.StringIO()): import g12_rule as GR
Sd, LF, MW = GR.S, GR.LF, GR.MW; PUB = GR.published(); C0, B0 = Sd.curve_at_s, Sd.band; SCAL = dict(LF.SCAL); GKM = 4.30091e-6; RC_ = Sd.Rc
PROF = [LF.baryon_profile(Sd.d, v) for v in MW.VAR]
def curve_of(S, f, dlg=0.0):
    c = C0("RMv", f); o = []
    for k, p in enumerate(PROF):
        r = RC_; j = np.argsort(r, kind="stable"); r = r[j]; mb = p(r); Mb = float(p(60.0)); rM = math.sqrt(Mb / QU[f]); ex = np.maximum(c[k][j] ** 2 * r / GKM - mb, 0); M2 = M200(Mb, S["bud"]) * 10 ** dlg; C = lump(r, mb, M2, 0.0, S, rM); a = S["arm"]
        if a == "N": M = mb + C
        elif a == "L": M = mb + ex + C
        elif a == "M": M = mb + np.maximum(ex * (T(r / rM, (rM / S["val"]) ** 2 + 0 * r) if S["ruler"] == "kpc" else 1.0), C)
        else:
            g_ = np.geomspace(0.05, 3e3, 600); m_ = p(g_); R = reach(dict(S, a0=A0[f]), rM, g_, m_ + lump(g_, m_, M2, 0.0, S))
            M = mb + C + ((np.where(r <= R, ex, np.interp(R, r, ex) * min(R / r[0], 1.0)) if a == "F" else ex * T(r / rM, (rM / R) ** 2 + 0 * r)) if R > 0 else 0)
        q = np.empty(len(r)); q[j] = np.sqrt(GKM * M / r); o.append(q)
    return np.array(o)
def grade(S, f, dlg=0.0, full=True):
    V = curve_of(S, f, dlg); at = lambda x: np.array([np.interp(x, RC_, v) for v in V]); v20 = at(20.0); d = lambda m, e: 0.0 if v20.min() <= m <= v20.max() else (m - (v20.max() if m > v20.max() else v20.min())) / e
    o = dict(V20=[float(v20.min()), float(v20.max())], V8=[float(at(8.122).min()), float(at(8.122).max())], monari=d(217.9, 2.8), dillamore=d(214.9, 3.5))
    if not full: return o
    Sd.curve_at_s = lambda m, ft: V if m == "RMv" else C0(m, ft)
    Sd.band = lambda m, ft, q: (float(at(SCAL[q]).min()), float(at(SCAL[q]).max()), at(SCAL[q])) if m == "RMv" and q in SCAL else B0(m, ft, q)
    GR.gate.seen.clear(); GR.votes.seen.clear()
    try: w, rows = GR.word(PUB, f)
    finally: Sd.curve_at_s, Sd.band = C0, B0; GR.gate.seen.clear(); GR.votes.seen.clear()
    o.update(word=w, against=[f"{r}: {x[0]}" for r, v in rows.items() for x in v if x[1] == "against"]); return o
if __name__ == "__main__":
    import time
    print("sealed radii", RC_[:3], RC_[-3:], "baryons", [f"{float(p(60.0)):.3g}" for p in PROF])
    L0 = dict(arm="L", ruler="none", val=0, s=0.0, cf=1.0, con=False, bud="a")
    for f in FEET: t = time.time(); print(f, "law alone", grade(L0, f), f"{time.time() - t:.0f} s")
    for S in (dict(L0, arm="N", s=1.0, con=True), dict(L0, arm="F", ruler="kpc", val=20., s=.5, con=True)):
        for f in FEET: print(S["arm"], f, grade(S, f))
def s_alone(S, f):
    """least and largest common share (grid 0.36 to 2, step 0.04) for which the Milky Way alone sits within 1 sigma of Monari's 20 kpc point"""
    q = [s for s in np.arange(0.36, 2.0, 0.04) if abs(grade(dict(S, s=float(s)), f)["monari"]) < 1]; return (min(q), max(q)) if q else None
