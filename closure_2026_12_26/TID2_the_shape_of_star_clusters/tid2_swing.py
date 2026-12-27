"""TID2, after both readings (no vote): a cluster swings up and down through the disc. The first program asks for the squeeze at the cluster's PRESENT height. Here every cluster is followed back along its own swing (its listed proper motion and radial velocity) and the squeeze is averaged over the last tens of millions of years, with a memory that fades (20, 40, 80 million years) or evenly over the last 170. Then the first program's reading is done again. Raised by the second independent reader of the paper.
python3 -B -W ignore tid2_swing.py -> tid2_swing.out"""
import pyarrow.parquet as pq; from tid2_lib import *; from tid2_read import read, two; from tid1_flow import turn; import ocl3_lib as L3
OUT = []; say = lambda s: (print(s, flush=True), OUT.append(s))
c, m = clusters(); H = radii(m); q = pq.read_table(os.path.join(L3.BIG, "clusters.parquet"), columns=["id", "pmra", "pmdec", "radial_velocity"]).to_pandas().set_index("id").loc[c.id]; pl, pb = turn(c.ra.values, c.dec.values, q.pmra.values, q.pmdec.values); l, b, D = np.radians(c.l.values), np.radians(c.b.values), c.distance_50.values / 1e3
def upward():
    """speed out of the plane, km/s; the Sun's 7.25 up; where no radial velocity is listed the one of a circle with 233 km/s (the Sun's own 11.1, 12.2, 7.25)"""
    R = c.Rgal.values; vr = 233 * (R0 / R - 1) * np.sin(l) * np.cos(b) - (11.1 * np.cos(l) * np.cos(b) + 12.2 * np.sin(l) * np.cos(b) + 7.25 * np.sin(b)); v = q.radial_velocity.values; v = np.where(np.isfinite(v), v, vr); return K * D * pb * np.cos(b) + v * np.sin(b) + 7.25, np.isfinite(q.radial_velocity.values)
W, has = upward(); R, z0 = c.Rgal.values, (D * np.sin(b) + .02) * 1e3; TR = TX * (R0 / R) ** 2
def sq(z): z = abs(z) / 1e3; rho = .041 * np.exp(-(R - R0) / 3.15 - z / .15) + .043 * np.exp(-(R - R0) / 2.6 - z / .3) + .012 * (R0 / R) ** 2; return (4 * np.pi * GN * rho * (R / R0) ** 2 - 1.85e-4) / TX
G = np.linspace(0, 6000, 6001); KZ = np.zeros((len(c), len(G)), "f4")        # pull toward the plane at each height: the squeeze added up from the plane
for i in range(len(c)): r = .041 * np.exp(-(R[i] - R0) / 3.15 - G / 150) + .043 * np.exp(-(R[i] - R0) / 2.6 - G / 300) + .012 * (R0 / R[i]) ** 2; n2 = ((4 * np.pi * GN * r * (R[i] / R0) ** 2 - 1.85e-4) / TX) * TR[i]; KZ[i] = np.r_[0, np.cumsum(.5 * (n2[1:] + n2[:-1]))]
row = np.arange(len(c)); pull = lambda z: -np.sign(z) * KZ[row, np.minimum(np.round(abs(z)), 6000).astype(int)]
assert abs(sq(z0) - c.sq.values).max() < 1e-6
dt = .5 / .9778; z, w, S, Z = z0.copy(), W.copy(), [sq(z0)], [z0.copy()]
for _ in range(480): w = w - .5 * dt * pull(z); z = z - dt * w; w = w - .5 * dt * pull(z); S.append(sq(z)); Z.append(z.copy())        # backward in time, half a million years a step
S, Z = np.array(S), np.array(Z); t = .5 * np.arange(len(S)); fade = lambda a: (S * np.exp(-t / a)[:, None]).sum(0) / np.exp(-t / a).sum(); V = {"at the present height": c.sq.values, "memory of 20 million years": fade(20.), "memory of 40 million years": fade(40.), "memory of 80 million years": fade(80.), "evenly over the last 170": S[t <= 170].mean(0)}
new = ~c.seen664.values; say("clusters %d, with a listed radial velocity %d; speed out of the plane: spread %.1f km/s; highest point of the swing, middle one %.0f pc, now %.0f pc" % (len(c), has.sum(), 1.4826 * np.median(abs(W - np.median(W))), np.median(abs(Z).max(0)), np.median(abs(z0))))
for a, e in ((0, 30), (30, 60), (60, 120), (120, 200), (200, 400), (400, 3000)): k = (abs(z0) >= a) & (abs(z0) < e); say("   now %3d to %4d pc from the plane, %4d clusters: " % (a, e, k.sum()) + "; ".join("%s %.2f" % (n, v[k].mean()) for n, v in V.items()))
O = np.load(os.path.join(BIG2, "real_shapes.npz"))["all"]; k0 = new & (q.pmra.notna().values)
def tables(s, names=("base", "edge", "law", "lawedge")): d = c.assign(sq=s); return d, [askedof(a, d, H) for a in names]
for kind, names in (("each cluster's own list of stars (the first program)", ("base", "edge", "law", "lawedge")), ("four curves of lost stars, by spread", ("four_newton_far", "four_newton_edge", "four_canonical_far", "four_canonical_edge")), ("one curve of lost stars for all (as in the second program)", ("one_newton_far", "one_newton_edge", "one_canonical_far", "one_canonical_edge"))):
    if not glob.glob(os.path.join(BIG2, "ask_%s_*.npz" % names[3])): continue
    say("THE 1,696 THAT VOTE; " + kind)
    for n, s in V.items():
        d, (N, NE, L, LE) = tables(s, names); k = k0 & np.isfinite(N[:, 0]) & np.isfinite(L[:, 0]) & np.isfinite(NE[:, 0]) & np.isfinite(LE[:, 0]); r = read(O, d, k, N, NE, L, LE, say=lambda x: None); say("   squeeze %-28s %-9s F %.3f +- %.3f nothing free; %.3f +- %.3f constant free (%+.3f +- %.3f); %s; %s" % (n, r["lose"], *r["F"], r["A"], r["C"]))
        if n in ("at the present height", "memory of 40 million years") and kind.startswith("each"):
            A, B = (NE, LE) if r["lose"] == "thin edge" else (N, L); v = noise(N, c.n.values); e = np.quantile(c.sq.values[k], [0, 1 / 3, 2 / 3, 1]); say("      thirds by the PRESENT squeeze, seen and asked: " + "; ".join("%.3f +- %.3f, %.3f" % (x[0][0], x[1][0], x[2][0]) for x in (mean(O[g, 0], v[g], also=(A[g, 0],)) for g in (k & (c.sq.values >= a) & (c.sq.values <= b_) for a, b_ in zip(e[:-1], e[1:])))))
say("NO MODEL: does the shape follow the squeeze of now, or that of the swing? Q on the logarithm of both, all with the same half-star spread, share beyond half the radius, mass, age and direction taken out")
u = lambda v: (v - v[k0].mean()) / v[k0].std(); med = np.array([np.median(H[i]) for i in c.id]); far = np.array([(H[i] > .5).mean() for i in c.id]); base = [np.ones(len(c)), u(med), u(far), u(med) ** 2, u(np.log(c.M.values)), u(c.age.values), np.cos(2 * c.f.values)]; v = noise(np.full((len(c), 9), 1.2), c.n.values); lg = lambda s: np.log(np.clip(s, .3, 5.5))
for lab, g in (("the 1,696", k0), ("all 2,360", np.ones(len(c), bool))):
    for n in ("memory of 20 million years", "memory of 40 million years", "evenly over the last 170"):
        a, b_ = lg(c.sq.values), lg(V[n]); r1 = mean(O[g, 0], v[g], np.stack([*base, a, b_], 1)[g]); r2, r3 = (mean(O[g, 0], v[g], np.stack([*base, x], 1)[g]) for x in (a, b_)); say("   %s, %-28s alone: now %+.4f +- %.4f, swing %+.4f +- %.4f; together: now %+.4f +- %.4f, swing %+.4f +- %.4f (the two go together: r = %.2f)" % (lab, n, r2[0][-1], r2[1][-1], r3[0][-1], r3[1][-1], r1[0][-2], r1[1][-2], r1[0][-1], r1[1][-1], np.corrcoef(a[g], b_[g])[0, 1]))
np.savez(os.path.join(BIG2, "swing.npz"), id=c.id.values, now=c.sq.values, m20=V["memory of 20 million years"], m40=V["memory of 40 million years"], m80=V["memory of 80 million years"], even=V["evenly over the last 170"], W=W, z=z0, top=abs(Z).max(0)); open(os.path.join(HERE, "tid2_swing.out"), "w").write("\n".join(OUT) + "\n")
