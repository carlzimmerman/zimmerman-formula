"""TCL2 review: own runs and own count of C. python3 -B rev.py stat | base | attack | attack2 | scan. Big output goes to _external_data/tcl2_review. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json, math, ctypes, subprocess
import numpy as np
from concurrent.futures import ProcessPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); L = os.path.dirname(H); ROOT = os.path.dirname(os.path.dirname(L)); BIG = ROOT + "/_external_data/tcl2_review"; SO = BIG + "/rev.dylib"
G = 6.6743e-11 * 1.98847e42 / 3.0856776e22 ** 3 * (3.15576e16) ** 2; H0 = 67.4 / 3.0856776e19 * 3.15576e16; OM = .0224 * 6.41 / .674 ** 2; OL = 1 - OM; RM = OM * 3 * H0 ** 2 / (8 * math.pi * G)
A0 = {f: a / 3.0856776e22 * 3.15576e16 ** 2 for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}; GYR = 3.0856776e19 / 3.15576e16 * 1e-3 ; KMS = 977.79
B = {"xcop": (.06, [.02, .03, .05, .07, .1, .15, .2, .3, .4, .5, .6, .7, 1, 1.2, 2], [.276, .462, .799, 1.158, 1.812, 3.242, 5.152, 10.11, 16.42, 23.87, 32.04, 40.81, 68.18, 86.41, 144.]), "clash": (.35, [.02, .03, .05, .07, .1, .15, .2, .3, .4, .5, .6, 2], [.26, .509, 1.14, 1.94, 3.407, 6.154, 9.361, 18.09, 28.86, 41.31, 55.42, 184.7])}
age = lambda z: 2 / (3 * H0 * OL ** .5) * math.asinh((OL / OM) ** .5 * (1 + z) ** -1.5); hub = lambda z: H0 * (OM * (1 + z) ** 3 + OL) ** .5
def D(z): u = np.linspace(1e-6, (1 / (1 + z)) ** .5, 40001); a = u * u; y = 2 * u * (a / (OM + OL * a ** 3)) ** 1.5; return hub(z) / H0 * np.sum((y[1:] + y[:-1]) / 2 * np.diff(u))
KL = lambda b: 2 / (1 + np.sqrt(1 + 4 / b))
def prof(name, x):
    """linear mean excess at the time seen, x = M/M0"""
    k = name.split(":"); f = [float(z) for z in k[1:]]
    if k[0] == "e": return 1.686 * f[1] * np.maximum(x, f[2]) ** -f[0]            # history, amplitude, flat inside
    if k[0] == "step": return np.where(x < f[0], f[1] * np.maximum(x / f[0], .05) ** -.4, np.where(x < f[2], f[3], f[3] * (x / f[2]) ** -.6))  # early part, then a flat part that falls in at one go
def run(a):
    kind, foot, tau, j, pr, o = a; o = dict(o); S = o.get("N", 1); zo, tr, tm = B[kind]; Mt = tm[-1]; M0 = 6.41 * Mt; zi = o.get("zi", 30.); lib = ctypes.CDLL(SO)
    def sh(n1, n2):
        ed = np.concatenate([np.linspace(0, 1, n1 + 1), np.linspace(1, 6, n2 + 1)[1:]]); x = (ed[1:] + ed[:-1]) / 2; d = prof(pr, x) * D(zi) / D(zo); fg = (OM * (1 + zi) ** 3 / (OM * (1 + zi) ** 3 + OL)) ** .55; r = (3 * M0 * x / (4 * math.pi * RM * (1 + zi) ** 3 * (1 + d))) ** (1 / 3); return r, r * hub(zi) * (1 - fg * d / 3 / (1 + d) ** .43 * (1 + 0 * d)), np.diff(ed) * M0
    r, v, m = sh(12000 * S, 5000 * S); ro, vo, mo = sh(2000, 800); m = m * 5.41 / 6.41; mo = mo / 6.41; ns = 101; R = np.array([.05, .1, .2, .3, .5, 1.]); out = np.zeros((ns, 6, 3)); st = np.zeros(4); T1 = age(zo); ton = T1 - o["on"] if "on" in o else 0; lon = T1 - o["lon"] if "lon" in o else 0
    p = np.array([G, A0[foot], 1e9 if o.get("nopush") else o.get("D0", .08 / 1.08), o.get("nH", 1.), o.get("nz", 0.), ton, .003, tau, H0, OM, RM * 5.41 / 6.41, j, Mt, hub(zo), age(zi), T1, .01, o.get("acc", .03), lon, 2.])
    q = lambda x: np.ascontiguousarray(x, float).ctypes.data_as(ctypes.c_void_p); hold = [np.array(x, float) for x in (p, r, v, m, ro, vo, mo, tr, np.array(tm) / Mt, R)]; P, r, v, m, ro, vo, mo, tr, tm, R = hold
    c = lambda x: x.ctypes.data_as(ctypes.c_void_p); lib.rev(c(P), len(r), c(r), c(v), c(m), len(ro), c(ro), c(vo), c(mo), len(tr), c(tr), c(tm), ns, 6, c(R), c(out), c(st))
    u = G / (A0[foot] * R ** 2); K = out[..., 0] * u; b = out[..., 1] * u; z = K / KL(b); s = dict(case=[kind, foot, tau, j, pr, o], k=np.log(np.maximum(z.mean(0), 1e-3)).tolist(), end=math.log(max(z[-1, 1], 1e-3)), top=float(z[:, 1].max()), Ktop=float(K[:, 1].max()), Kmean=float(K[:, 1].mean()), track=z[::10, 1].tolist(), vrms=float(out[..., 1, 2].mean() * KMS), Mc1=float(out[-1, 5, 0]), body=st[1] / Mt, steps=int(st[0])); return s
OBS = json.load(open(L + "/../TCL1_threshold_clock_in_clusters/tcl1_a1.json"))
def C(foot, kx, kc, ce=.2):
    r = []
    for key, k0 in (("xcop", kx), ("clash", kc)): k, e, q = np.array(OBS[foot][key]); k = k - k0; s = math.hypot(math.sqrt((e ** 2).sum()) / len(k), ce * q.mean()); r.append((k.mean(), s, int((k > 2 * e).sum())))
    w = [1 / x[1] ** 2 for x in r]; c = (w[0] * r[0][0] + w[1] * r[1][0]) / math.sqrt(sum(w)); wd = "SHUT" if c >= 5 and r[0][0] / r[0][1] >= 3 and r[1][0] / r[1][1] >= 3 and r[0][2] >= 9 and r[1][2] >= 12 else "WINDOW" if c < 3 else "CANNOT TELL"; return c, wd, r
def pmap(J):
    if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(H + "/rev.c"): subprocess.check_call(["clang", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", SO, H + "/rev.c"])
    with ProcessPoolExecutor(6) as ex: return list(ex.map(run, J))
OUTL = []
def P(s): print(s, flush=True); OUTL.append(s)
def table(J, name):
    Z = pmap([(k,) + j for j in J for k in B]); json.dump(Z, open(BIG + "/" + name + ".json", "w"))
    for i, j in enumerate(J):
        x, c = Z[2 * i], Z[2 * i + 1]; s = C(j[0], x["k"][1], c["k"][1]); e = C(j[0], x["end"], c["end"]); P("%-9s tau %-4g j %.2f %-22s %-34s k %+.2f %+.2f C %5.2f %-11s | at the end %+.2f %+.2f C %5.2f | top %.2f %.2f times, top K %.2f %.2f | speed %4.0f %4.0f km/s | body %.2f" % (j[0], j[1], j[2], j[3], json.dumps(j[4]), x["k"][1], c["k"][1], s[0], s[1], x["end"], c["end"], e[0], x["top"], c["top"], x["Ktop"], c["Ktop"], x["vrms"], c["vrms"], x["body"]))
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "stat":
        g = lambda n: math.log(json.load(open(ROOT + "/_external_data/tcl2/runs/" + n + ".json"))["q"][1])
        for f in A0:
            for t in (.5, 1, 2, 4, 0): z = min((C(f, *[g("%s_%s_t%g_j%g_e%g" % (k, f, t, j, e)) for k in B]) + (j, e) for j in (.05, .2, .35) for e in (.25, .4, .6)), key=lambda q: q[0]); P("%s tau %g: smallest C %.2f %s, X-COP %.1f, CLASH %.1f, clusters %d %d, j %g e %g" % (f, t, z[0], z[1], z[2][0][0] / z[2][0][1], z[2][1][0] / z[2][1][1], z[2][0][2], z[2][1][2], z[3], z[4]))
            for j in (.05, .2, .35): P("   control j %g: C %.2f" % (j, C(f, *[g("%s_%s_t0_j%g_e0.4_nopush" % (k, f, j)) for k in B])[0]))
            s = C(f, 0, 0)[2]; law = {}
            for k, r_ in zip(B, s): b = G * B[k][2][B[k][1].index(.1)] / (A0[f] * .01); law[k] = KL(b); P("   %s: b %.3f, K_law %.3f; ceiling K = 1 is %.2f times the law (k %.2f); the real mean less two errors is k %.2f, K %.2f" % (k, b, law[k], 1 / law[k], -math.log(law[k]), r_[0] - 2 * r_[1], law[k] * math.exp(r_[0] - 2 * r_[1])))
            P("   both kinds exactly at the ceiling: C %.2f %s" % C(f, *[-math.log(law[k]) for k in B])[:2]); kk = next(x for x in np.arange(0, 2, .005) if C(f, x, min(x, -math.log(law["clash"])))[1] != "SHUT"); P("   the word SHUT is lost once both stand %.2f times the law (k %.3f): C %.2f, X-COP %d of 12" % (math.exp(kk), kk, C(f, kk, kk)[0], C(f, kk, kk)[2][0][2])); kk = next((x for x in np.arange(0, 2, .005) if C(f, x, 0)[1] != "SHUT"), 9); P("   ... or X-COP alone %.2f times" % math.exp(kk))
    if md == "base": table([(f, t, j, "e:%g:1:.02" % e, o) for f in A0 for t, j, e, o in ((1., .2, .4, {}), (4., .05, .4, {}), (4., .35, .6, {}), (0, .05, .6, {}), (0, .2, .4, {}), (0, .35, .4, {"nopush": 1}), (0, .2, .4, {"nopush": 1}))], md)
    if md == "attack": table([(f, t, .05, p, o) for f in A0 for t in (0, 1.) for p, o in (("e:.05:1:.02", {}), ("e:.05:1.15:.02", {}), ("step:.5:2.6:1.:1.75", {}), ("step:.3:2.6:1.5:1.9", {}), ("e:1:1:.1", {"zi": 100.}), ("e:.6:1:.02", {"zi": 100.}), ("e:.4:1:.02", {"nH": 0.}), ("e:.4:1:.02", {"nH": 0., "nz": .8}), ("e:.4:1:.02", {"nH": 2.}))], md)
    if md == "attack2": table([(f, 0, .35, "e:.4:1:.02", o) for f in A0 for o in ({"on": .05}, {"on": .1}, {"on": .2}, {"on": .5}, {"on": 1.}, {"on": 3.}, {"nH": 0., "D0": .5}, {"nH": 0., "D0": 1.}, {"nH": 0., "D0": 2.})], md)
    if md not in ("scan", "gap"): open(H + "/rev_" + md + ".out", "w").write("\n".join(OUTL) + "\nTCL2 review; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n")
if __name__ == "__main__" and sys.argv[1] == "scan":
    OUTL.clear(); pr = ["step:%g:2.6:%g:%g" % (x, y, a) for x, y in ((.2, .6), (.3, 1.), (.5, 1.), (.7, 1.4), (.5, 1.5)) for a in (1.65, 1.7, 1.75, 1.8, 1.9, 2.1)]; J = [(k, f, t, j, p, {}) for f in A0 for t in (0, 4.) for j in (.05, .35) for p in pr for k in B]; Z = pmap(J); json.dump(Z, open(BIG + "/scan.json", "w"))
    P("part x of the cluster early, a pause, the rest up to y in one go; 30 shapes, j 0.05 and 0.35")
    for f in A0:
        for t in (0, 4.):
            W = {k: [z for z in Z if z["case"][:3] == [k, f, t]] for k in B}; c = [(C(f, a["k"][1], b["k"][1]), a, b) for a, b in zip(W["xcop"], W["clash"])]; b = min(c, key=lambda q: q[0][0]); mx = {k: max(W[k], key=lambda z: z["k"][1]) for k in B}
            P("%s tau %g: smallest C %.2f %s at %s j %g (k %+.2f %+.2f; body %.2f %.2f); not SHUT in %d of %d; best k X-COP %+.2f, CLASH %+.2f, each at its own best shape C %.2f %s; largest at any moment %.2f and %.2f times, K %.2f and %.2f" % (f, t, b[0][0], b[0][1], b[1]["case"][4], b[1]["case"][3], b[1]["k"][1], b[2]["k"][1], b[1]["body"], b[2]["body"], sum(q[0][1] != "SHUT" for q in c), len(c), mx["xcop"]["k"][1], mx["clash"]["k"][1], *C(f, mx["xcop"]["k"][1], mx["clash"]["k"][1])[:2], max(z["top"] for z in W["xcop"]), max(z["top"] for z in W["clash"]), max(z["Ktop"] for z in W["xcop"]), max(z["Ktop"] for z in W["clash"])))
            for k in B: z = mx[k]; q = pmap([tuple(z["case"][:5]) + ({"N": 2, "acc": .015},)])[0]; P("     best %s, %s j %g: k %+.2f; twice the shells and half the step %+.2f, top %.2f times; course every 0.2 Gyr: %s" % (k, z["case"][4], z["case"][3], z["k"][1], q["k"][1], q["top"], " ".join("%.2f" % x for x in z["track"])))
    open(H + "/rev_scan.out", "w").write("\n".join(OUTL) + "\nTCL2 review; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n")
if __name__ == "__main__" and sys.argv[1] == "gap":
    OUTL.clear(); P("is it the late matter or the pause that lifts the core? no loss. First the scan by strength A of the late part (below 1.686 it has not come in yet)"); Z = json.load(open(BIG + "/scan.json"))
    for f in A0:
        for A in ("1.65", "1.7", "1.75", "1.8", "1.9", "2.1"):
            W = {k: [z for z in Z if z["case"][:3] == [k, f, 0] and z["case"][4].endswith(":" + A)] for k in B}; P("%s A %s: " % (f, A) + "; ".join("%s k %+.2f to %+.2f, body %.2f to %.2f, top %.2f" % (k, min(z["k"][1] for z in W[k]), max(z["k"][1] for z in W[k]), min(z["body"] for z in W[k]), max(z["body"] for z in W[k]), max(z["top"] for z in W[k])) for k in B))
    J = [(f, 0, .05, "step:%g:2.6:%g:%g" % s, {}) for f in A0 for s in ((.2, .6, .5), (.2, .6, 1.65), (.3, 1., .5), (.3, 1., 1.65))]; table(J, "gap"); open(H + "/rev_gap.out", "w").write("\n".join(OUTL) + "\nTCL2 review; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n")
