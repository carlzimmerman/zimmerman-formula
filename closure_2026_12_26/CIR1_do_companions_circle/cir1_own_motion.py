"""CIR1, after the reading, no vote: why do the two simulated skies differ on claim B? TNG's table gives the mean speed of ALL that is bound to a central galaxy's halo, not of the galaxy itself; UniverseMachine gives the speed of the halo's core.
Here every central galaxy of TNG300 gets a motion of its own inside its halo, b times the halo's spread of speeds (Evrard and others 2008, from the halo's dark mass), and claim B is read again. The same with UniverseMachine's cores. python3 -B cir1_own_motion.py AXIS tng|um [wide] | all
wide: the same motion in the wide form of claim A, shares against by angle and by host mass, printed only."""
from cir1_sky import *
import json
BB = {"0-90": (0, 90), "60-120": (60, 120), "90-180": (90, 180)}; BS = (0., .1, .2, .3, .4, .5, .6)
if sys.argv[1] != "all":
    ax = int(sys.argv[1]); t0 = time.time(); o = {}
    if len(sys.argv) > 3:
        w = sys.argv[2]; *v, L, H, asc = box(w); k = v[2] > 8.6; pos, vel, m, Mh, up, lost = (q[k] for q in v); h = .6774; first = np.zeros(len(m), bool); s = np.lexsort((-Mh, up)); first[s[np.r_[True, up[s][1:] != up[s][:-1]]]] = True; sg = 1082.9 * (h * Mh / 1e15) ** .3361; oth = [q for q in range(3) if q != ax]
        for b in (0., .3):
            r = np.random.default_rng(100 + ax); x = np.random.default_rng(900 + ax).normal(size=len(m)); Q = dict(XY=pos[:, oth] % L, Sz=pos[:, ax] * H + vel[:, ax] + b * sg * first * x + r.normal(0, 12, len(m)), m=m, Mh=Mh, up=up, lost=lost, L=L, LV=L * H, asc=asc, rng=r); T = claim_a(Q, CUT["wide"]); hit = T[:, 2] < 0; A = T[:, 1]; q = (A >= 60) & (A < 120); g = lambda k: "%.3f" % hit[k].mean()
            print("%-4s axis %d own motion %.1f: against at 0-15 %s, 60-120 %s, 150-180 %s | 60-120, hosts below 11.0 %s, above %s (%d pairs)" % (w, ax, b, g(A < 15), g(q), g(A >= 150), g(q & (T[:, 3] < 11)), g(q & (T[:, 3] >= 11)), len(T)), flush=True)
        sys.exit()
    for w in (sys.argv[2],):
        *v, L, H, asc = box(w); k = v[2] > 10.; pos, vel, m, Mh, up, lost = (q[k] for q in v); h = .6774; first = np.zeros(len(m), bool); s = np.lexsort((-Mh, up)); first[s[np.r_[True, up[s][1:] != up[s][:-1]]]] = True; sg = 1082.9 * (h * Mh / 1e15) ** .3361
        for b in BS:
            r = np.random.default_rng(100 + ax); x = np.random.default_rng(900 + ax).normal(size=len(m)); k = m > 10.; oth = [q for q in range(3) if q != ax]
            Q = dict(XY=pos[k][:, oth] % L, Sz=(pos[:, ax] * H + vel[:, ax] + b * sg * first * x + r.normal(0, 12, len(m)))[k], m=m[k], Mh=Mh[k], up=up[k], lost=lost[k], L=L, LV=L * H, asc=asc, rng=r); o["%g" % b] = claim_b(Q, RB)
        hm = (m > 11) & (m < 11.5) & first; print(w, "axis %d: hosts' halo dark mass, middle 10^%.2f suns, spread of speeds %.0f km/s; %.0fs" % (ax, np.median(np.log10(Mh[hm])), np.median(sg[hm]), time.time() - t0), flush=True)
    np.savez(os.path.join(S, "own_%s_%d.npz" % (w, ax)), **o)
else:
    J = {}
    for w, nm in (("tng", "TNG300"), ("um", "UniverseMachine")):
        for b in BS:
            v = [np.load(os.path.join(S, "own_%s_%d.npz" % (w, a)))["%g" % b] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); hit = T[:, 2] * T[:, 3] > 0; J["%s %g" % (w, b)] = q = {n: share(T[:, 0], None, hit, (T[:, 1] >= a[0]) & (T[:, 1] < a[1]), nb=150)[:2] for n, a in BB.items()}
            print("%-16s own motion %.1f of the halo's spread:" % (nm, b), " ".join("%s %.3f+-%.3f" % (n, *x) for n, x in q.items()), flush=True)
    R = json.load(open("cir1_read_B.json"))["new systems"]; print("the real sky:                                      ", " ".join("%s %.3f+-%.3f" % (n, *R[n][:2]) for n in BB))
    for w, nm in (("tng", "TNG300"), ("um", "UniverseMachine")): print(nm, "gives the real sky's share within 90 degrees at an own motion of %.2f (%.2f to %.2f) of the halo's spread" % tuple(np.interp(R["0-90"][0] + s * R["0-90"][1], [J["%s %g" % (w, b)]["0-90"][0] for b in BS], BS) for s in (0, -1, 1)))
    json.dump(J, open("cir1_own_motion.json", "w")); print("CIR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
if sys.argv[1] == "all":
    from cir1 import list_b, table_b
    Q = list_b(); R = table_b(Q); R = R[R[:, 5] == 0]; bands = ((35, 80), (80, 150), (150, 300), (300, 1000)); print("\nsame way within 90 degrees, by the slower of the two speeds (km/s): " + " | ".join("%d-%d" % b for b in bands))
    def row(nm, T): h = T[:, 1] < 90; lo = np.minimum(abs(T[:, 2]), abs(T[:, 3])); print("%-34s" % nm, " | ".join("%.3f+-%.3f (%.2f of pairs)" % (*share(T[:, 0], None, T[:, 2] * T[:, 3] > 0, h & (lo >= a) & (lo < b), nb=150)[:2], (h & (lo >= a) & (lo < b)).sum() / h.sum()) for a, b in bands), flush=True)
    row("the real sky, new systems", R)
    for w, nm in (("tng", "TNG300"), ("um", "UniverseMachine")):
        for b in (0., .3): v = [np.load(os.path.join(S, "own_%s_%d.npz" % (w, a)))["%g" % b] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); row("%s, own motion %.1f" % (nm, b), T)
