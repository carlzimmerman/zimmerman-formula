"""HOP1B, part B: the Milky Way's satellites when each halo has a push of its own. Host, list, orbits and the body at rest are SDR1's, read-only; the simulation is hop1b_sat.c.
python3 -W ignore -B hop1b_satruns.py check | sabotage | run N row [row ...] ; rows: vote f g h i fine. Runs are stored as they land. Information only; adopts nothing; kappa = 1/2, 5.41 FITTED."""
import numpy as np, os, sys, json, struct, subprocess, tempfile, time; sys.dont_write_bytecode = True; from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); BIG = HERE + "/../../_external_data/hop1b"; sys.path.insert(0, HERE + "/../SDR1_satellites_under_the_drag"); import sdr1_orbits as o, sdr1_body as b
BIN = BIG + "/sat"; os.makedirs(BIG + "/sat_runs", exist_ok=True); KEY = "t size sig Min own over back thalf steps bp be bo hostpaid purse touches moved whole drift".split()
if not os.path.exists(BIN) or os.path.getmtime(BIN) < os.path.getmtime(HERE + "/hop1b_sat.c"): t_ = BIN + str(os.getpid()); subprocess.check_call(["cc", "-O3", "-mcpu=native", "-ffast-math", "-o", t_, HERE + "/hop1b_sat.c", "-lm"]); os.replace(t_, BIN)
ROWS = dict(vote={}, f=dict(Mb=8e10, N=2000), g=dict(half=1, N=2000), h=dict(light=1, N=1000), i=dict(K=333., N=2000), fine=dict(fine=2., seed=2, N=5000), seed2=dict(seed=2), empty1=dict(empty=1), empty2=dict(empty=1, seed=2))
def call(H, C, S, tab, seed): 
    fd, p = tempfile.mkstemp(prefix="hop1b_"); os.close(fd)
    with open(p, "wb") as f: f.write(struct.pack("3i", len(C), len(S), len(tab)) + np.r_[np.array(H, float), np.zeros(24 - len(H))].tobytes() + C.tobytes() + S.tobytes() + np.ascontiguousarray(tab, float).tobytes())
    r = subprocess.run([BIN, p, str(seed)], capture_output=True, text=True); os.remove(p); return r.stdout, r.returncode
def host_depth(H):
    """depth of the host's push: the whole pull summed out to the edge, there push and pull are equal"""
    g = np.where(H.r < H.edge, H.g, 0.); I = np.concatenate([np.cumsum((.5 * (g[1:] + g[:-1]) * np.diff(H.r))[::-1])[::-1], [0.]]); return lambda r: np.interp(r, H.r, I)
def sat(Ms, Rh, sig, tab, foot, K=500., N=5000, ns=1500, seed=1, a=None, light=0, fine=1., shared=0, trace=0, U0=None, rnd=1, sab=0):
    a = a or Rh; rs = np.random.default_rng(seed); rh = 1.3048 * a; a0s = o.A0[foot] if light else b.gift(Ms, a, sig); B = b.body(Ms, a, a0s, 0. if light else 3.); r, Mc, g, re, s2, nu = B; j = np.argmax(Mc >= Mc[-1]) + 1; m = Mc[-1] / N
    def ball(x): u = rs.normal(size=(len(x), 3)); return u * (x / np.linalg.norm(u, axis=1))[:, None]
    # a quiet start: sixes at one radius, along plus and minus three axes turned at random, so that the charge at rest has no one-sided or oval part by chance
    n6 = N // 6; N = 6 * n6; m = Mc[-1] / N; rc = np.interp((np.arange(n6) + rs.random(n6)) / n6 * Mc[-1], Mc[:j], r[:j]); qr = np.linalg.qr(rs.normal(size=(n6, 3, 3)))[0]; C = np.c_[(np.concatenate([qr, -qr], axis=1) * rc[:, None, None]).reshape(-1, 3), np.zeros((N, 3))]; q = rs.random(ns) * .985; x = a / np.sqrt(q ** (-2 / 3) - 1); S = np.c_[ball(x), rs.normal(size=(ns, 3)) * np.sqrt(np.interp(x, r, s2))[:, None]]; S[:, 3:] -= S[:, 3:].mean(0)
    rr = min(rh, re); vc = np.sqrt(rr * np.interp(rr, r, g)); dt = min(.04 * rr / vc, .3 * rr / 250) / fine; Rb = 1.1 * re; U0 = 1.1 * np.sqrt(o.G * Ms * a0s) if U0 is None else U0
    out, rc_ = call([m, K * o.CM * 200, .15, a0s, o.D0, b.EPS, Ms, a, rh, Rb, 3 * Rb, dt, re, Rh, U0, 0, shared, trace, rnd, sab], C, S, tab, seed)
    if trace: print(out)
    d = dict(zip(KEY, map(float, out.strip().split("\n")[-1].split()))); d.update(start=float(b.spread(B, a)), a0s=float(a0s), re=float(re), Mc=float(Mc[-1]), purse0=float(U0), ysat0=float(a0s * o.TZ(np.interp(r, r, [0 if x_ > re else 1 for x_ in r]) * np.clip((o.G * Mc / r ** 2 / a0s) / np.maximum(1 - o.G * Mc / r ** 2 / a0s, .02), 0, 50), r))); return d
def path(z, H, K):
    q = o.latest(z, H, .15 * K, K)
    if q is None: return None
    t, met, T, kind = q; return t, met, T, kind
def withdepth(P_, z, H, K):
    """SDR1's table does not carry the radius: the depth is put on from the host's pull, which falls outward"""
    f = host_depth(H); g = np.linalg.norm(P_[:, 8:11], axis=1); k = H.r < H.edge; r = np.interp(-g, -H.g[k], H.r[k]); return np.c_[P_, np.where(g > 0, f(r), 0.)]
def job(a):
    foot, row, i = a; z = o.satellites()[i]; F = BIG + "/sat_runs/%s_%s_%s.json" % (foot, row, z["name"])
    if os.path.exists(F): return a, None
    k = dict(ROWS[row]); H = o.Host(foot, k.pop("Mb", 6.6e10)); K = k.get("K", 500.); q = path(z, H, K); w = time.time()
    if q is None: d = dict(name=z["name"], kind="not touched", broken=False)
    else:
        t, met, T, kind = q; A = z["Rh"] / 2 if k.pop("half", 0) else z["Rh"]; W = withdepth(t, z, H, K)
        if k.pop("empty", 0): W[:, 1:] = 0.  # no charge, pull or push of the host, for the same time
        d = sat(z["Ms"], z["Rh"], z["sig"], W, foot, a=A, **k); s0 = d["start"] if k.get("light") else z["sig"]; d.update(name=z["name"], kind=kind, met=float(met), gyr=float(T), inside=bool(np.linalg.norm(z["X"]) < H.edge), sec=time.time() - w, broken=bool(d["size"] > 2 or d["sig"] < .6 * s0), s0=float(s0))
    json.dump(d, open(F + ".tmp", "w")); os.replace(F + ".tmp", F); return a, d
def line(d): return "%-17s not touched" % d["name"] if "size" not in d else "%-17s size %.2f spread %.2f of the start, charge inside %.2f, own left %.2f, gone over %.3f, %.2f Gyr, met %.1f, %s" % (d["name"], d["size"], d["sig"] / d["s0"], d["Min"], d["own"], d["over"], d["gyr"], d["met"], "BROKEN" if d["broken"] else "holds")
def control(i):
    z = o.satellites()[i]; H = o.Host("canonical"); t, met, T, kind = path(z, H, 500.); t = withdepth(t, z, H, 500.); t[:, 5:8] = 0; d = sat(z["Ms"], z["Rh"], z["sig"], t, "canonical", K=0.); e = np.zeros((2, 12)); e[1, 0] = 1.; e[:, 5:8] = -np.array([600., -700., 400.]); s = [sat(z["Ms"], z["Rh"], z["sig"], e, "canonical", K=k) for k in (0., 500.)]; e[:, 5:8] = 0; return z, T, d, s, sat(z["Ms"], z["Rh"], z["sig"], e, "canonical")
def shared(i):
    z = o.satellites()[i]; H = o.Host("canonical"); t, met, T, kind = path(z, H, 500.); t = withdepth(t, z, H, 500.); t[:, 5:8] = 0; return z, T, sat(z["Ms"], z["Rh"], z["sig"], t, "canonical", K=0., N=2000, shared=1)
def check(sab):
    L, ok = [], [True]
    def say(s, good): ok[0] &= bool(good); L.append(("pass  " if good else "FAIL  ") + s); print(L[-1], flush=True)
    if sab:
        H = o.Host("canonical"); I = [i for i, z in enumerate(o.satellites()) if np.linalg.norm(z["X"]) < H.edge][:4]
        with Pool(2) as p:
            for z, T, d in p.map(shared, I): br = d["size"] > 2 or d["sig"] < .6 * z["sig"]; say("sabotage, the host's push acts on the satellite's own charge, nothing met: %s size %.2f, spread %.2f of the start, own charge left %.2f" % (z["name"], d["size"], d["sig"] / z["sig"], d["own"]), not br)
        w = "refused, %d of 4 broken" % sum(l.startswith("FAIL") for l in L); w = w if all(l.startswith("FAIL") for l in L) else "NOT REFUSED on all four: " + w; print(w); open(HERE + "/hop1b_sat_SABOTAGE.out", "w").write("\n".join(L + [w]) + "\n"); sys.exit(0 if ok[0] else 1)
    rs = np.random.default_rng(5); N = 40000; hd = lambda dt: [1., 1., .15, 1, 1, 1, 1, 1, 1, 1., 1, dt, 1, 1, 0, 1]
    def box(V, T, dt): e = np.zeros((2, 12)); e[1, 0] = T; r, c_ = call(hd(dt), np.c_[rs.random((N, 3)), V], np.zeros((0, 6)), e, 3); return [float(x) for x in r.split()], c_
    a1, r1 = box(rs.normal(size=(N, 3)) * N, 5. / N, .1 / N); say("uniform gas: meetings per charge over K 200 rho t %.4f" % (a1[0] / 5), abs(a1[0] / 5 - 1) < .03); V = np.zeros((N, 3)); V[:N // 20, 0] = N; a2, r2 = box(V, 1 / .15 / N, .05 / N)
    say("a cold stream at k rho t = 1 keeps %.4f of its speed, exp(-1/2) = %.4f" % (a2[1] / N, np.exp(-.5)), abs(a2[1] / N / np.exp(-.5) - 1) < .02); say("(d) books of every touch, momentum %.1e, energy with warmth %.1e" % (max(a1[2], a2[2]), max(a1[3], a2[3])), not (r1 or r2))
    with Pool(2) as p:
        for z, T, d, s, M in p.map(control, range(4)):
            q = z["sig"]; say("(d) nothing met, %s: size %.2f, spread %.2f of the start, %.2f Gyr" % (z["name"], d["size"], d["sig"] / q, T), abs(d["size"] - 1) < .15 and abs(d["sig"] / q - 1) < .1)
            for n, e in zip(("without touches", "with touches"), s): say("(e) at rest, alone, in an even pull, 0.98 Gyr, %s: size %.2f, spread %.2f of the start, charge inside %.2f" % (n, e["size"], e["sig"] / q, e["Min"]), abs(e["size"] - 1) < .15 and abs(e["sig"] / q - 1) < .1)
            say("in empty space the whole body moves by %.4f of its half-light radius in 0.98 Gyr, the middle of its charge by %.4f, with touches" % (M["whole"] / z["Rh"], M["moved"] / z["Rh"]), M["whole"] / z["Rh"] < .05)
    z = o.satellites()[6]; H = o.Host("canonical"); t, met, T, kind = path(z, H, 500.); d = sat(z["Ms"], z["Rh"], z["sig"], withdepth(t, z, H, 500.)[:40], "canonical", N=1000, U0=2e4); say("(d) books of touches and of going over, Draco's first steps with a full purse and 1000 charges, %.0f touches, %.2f of the charge gone over: worst error %.1e, %.1e, %.1e" % (d["touches"], d["over"], d["bp"], d["be"], d["bo"]), max(d["bp"], d["be"], d["bo"]) < 1e-9 and d["over"] > 0)
    L.append("ALL PASS" if ok[0] else "FAULT"); print(L[-1]); open(HERE + "/hop1b_sat_known.out", "w").write("\n".join(L) + "\n"); sys.exit(0 if ok[0] else 1)
if __name__ == "__main__":
    c = sys.argv[1:]
    if c[0] in ("check", "sabotage"): check(c[0] == "sabotage")
    if c[0] == "run":
        J = [(f, r, i) for r in c[2:] for f in o.A0 for i in range(len(o.satellites()))]
        with Pool(int(c[1])) as p:
            for a, d in p.imap_unordered(job, J):
                if d: print(a[0], a[1], line(d), "%.0f s" % d.get("sec", 0), flush=True)
