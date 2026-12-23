"""KWH1, after the words, no vote: does the core keep its charge? Charge at rest feels the clock's push outwards, a0 u, and the pull inwards, a0 M/r^2 (D v/Dt = grad Xi - grad phi; equal wherever charge rests). In the empty gap they differ. If the push wins just outside the core, charge that slips out is driven on to the shell and the core leaks; if the pull wins, it falls back.
For the halos light picks (main row, four mass bins), and for smaller cores with the same share. python3 -B kwh1_edge.py -> kwh1_edge.out"""
from kwh1_table import *; import json; LG = []; LR = json.load(open(HERE + "/kwh1_light_real.json"))["rows"]["main"]; MID = (10.5, 10.85, 11.1, 11.35); GMS = 6.6743e-11 * 1.98892e30; KPC = 3.0856776e19; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); NM_ = int((MT < 1).sum())
def P(s=""): print(s, flush=True); LG.append(s)
def gap(m, th, X, fr):
    """core, shell start, end; (push - pull)/pull just outside the core (1, 3, 10 per cent of its radius further out), its largest and least value in the gap; share found"""
    t, _ = family(m, th, fr=fr, X=np.array([X])); t = t[0]
    if not np.isfinite(t[1]): return None
    o, f = halo(t[4], m, th, fr=fr, h=.002, n=5000); r, M, u, ph = o[:, 0], o[:, 1], o[:, 3], o[:, 4]; F = u * r ** 2 / M - 1; c, s, R = t[2], t[3], t[1]
    if s < 0: k = (r > c) & (r < c * 1.3); return c, s, R, None, None, None, t[6]
    k = (r > c * 1.0005) & (r < s * .9995); w = np.interp(np.log(c * np.array([1.01, 1.03, 1.1])), np.log(r), F); return c, s, R, w, F[k].max(), F[k].min(), t[6]
P("push over pull, less 1, in the gap. Positive: slipped charge is driven outwards. First at 1, 3, 10 per cent outside the core, then largest and least in the gap")
for mu, th in ((5., .5), (3.5, .5), (3.5, .8), (5., .8)):
    for f in ("canonical", "alt"):
        v = LR[f]["W"][f"{mu:g}|{th:g}"]
        for b in range(4):
            M = v["N"][b] * 10 ** MID[b]; rm = np.sqrt(GMS * M / A0[f]) / KPC; m = mu / 1e3 * rm; q = []
            for fr in (1., .8, .5):
                g = gap(m, th, v["X"][b], fr)
                if g is None: q.append(f"core part {fr:g}: none"); continue
                q.append(f"core part {fr:g}: core {g[0] * rm:.0f} kpc" + (", no shell" if g[1] < 0 else f", shell {g[1] * rm:.0f} to {g[2] * rm:.0f}: " + " ".join(f"{x:+.4f}" for x in g[3]) + f"; {g[4]:+.3f} {g[5]:+.3f}"))
            P(f"{f} mu {mu:g} theta {th:g} bin {b + 1}, mu r_M {m:.3f}, X {v['X'][b]:.1f} | " + " | ".join(q))
P("Termination line: KWH1; " + END); open(HERE + "/kwh1_edge.out", "w").write("\n".join(LG) + "\n")
