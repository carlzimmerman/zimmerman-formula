"""LSS1, question 2 (FROZEN_CRITERIA.md section 3): small satellites in motion under the rules of LTF1, nothing changed.

LTF1's second program is read, never edited. A copy in memory differs in this and nothing else:
  U1  lengths are counted in units of Rh/3 kpc: G, a0, the meeting constant k and the length of a billion years are rewritten for that unit;
  U2  the cluster's tables are replaced by the host's (a galaxy by section 5 of the rules, 6.6e10 Msun, scale 3 kpc, all its cold charge settled and at rest);
  U3  the cut at R = 3200, which belongs to the cluster, is taken out;
  U4  the body's mass and size come from SDR1's list, laid out by the copy's own galaxy();  the orbit has the list's two radii;
  U5  the counters of step 0 are in (they change no number).
Modes: "" a set as the rules have it; control: the cold bits as ordinary matter, gravity only, no meetings; saba: the host's settled charge
counted as loose; sabb: every bit told that the satellite does not hold it; ltf1: the cluster's tables and the unit 1 back (known answer K2).

python3 -B lss1_motion.py one NAME SET ORB N DRAW OUT.json [MODE]     ORB: alone, host, oA_B (outer A to inner B kpc)
python3 -B lss1_motion.py known                                        K2 and K3
nice -n 10 python3 -B lss1_motion.py queue LANES [GROUP ...]           groups: p control tear sab jalone jhost tearj sabj; finished or claimed runs are skipped
LSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, re, json, math, time, ctypes, inspect, subprocess, importlib.util
for _k in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[_k] = "1"
import numpy as np
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME)); sys.path.insert(0, ME)
import step0_caps
REC = step0_caps.REC; LIST = ROOT + "/closure_2026_12_24/SDR1_satellites_under_the_drag/sdr1_list.out"; BOX = ROOT + "/_external_data/lss1/motion"
G0, A00, GYR0, K0, D0, EPS = 4.30197e-6, 3490.54, 1.022712, 2.0889e-5, 0.0740741, 0.003; E1 = D0 / (1 - D0); EDGE = E1 - (D0 + EPS * E1)
MB, AH = 6.6e10, 3.0


def sats():
    Z = {}
    for l in open(LIST):
        m = re.match(r"(\S+)\s+(\S+)\s+Rh ([\d.]+) kpc, spread ([\d.]+) \+- ([\d.]+), stars ([\d.e+]+) Msun, now at (\d+) kpc, orbit without drag (\d+) to (\d+)", l)
        if m: Z[m.group(1)] = dict(Rh=float(m.group(3)), Ms=float(m.group(6)), inner=float(m.group(8)), outer=float(m.group(9)))
    return Z


def law_cold(ms, r, G, A0):
    """cold mass on the law for a star mass profile ms(r): the lines of galaxy() in LTF1's second program"""
    def Dof(g):
        lo, hi = np.zeros_like(g), 2 * g / (1 - EPS) + 5
        for _ in range(80):
            m = .5 * (lo + hi); s = m - m / (1 + m) - EPS * m > g; hi = np.where(s, m, hi); lo = np.where(s, lo, m)
        return np.maximum(D0, lo / (1 + lo)) + EPS * lo
    g = G * ms / (r * r * A0); ok = g >= EDGE; mc = np.where(ok, Dof(g) * A0 * r * r / G, 0.)
    redge = np.exp(np.interp(-np.log(EDGE), -np.log(g), np.log(r))); Mc = (D0 + EPS * E1) * A0 * redge ** 2 / G
    return np.where(ok, np.maximum.accumulate(mc), Mc), redge, Mc


def load(lam, mode="", orb=None, body=None):
    S = step0_caps.load(); S.SO = BOX + "/so"; S.G, S.A0, S.GYR = G0 / lam, A00 * lam, GYR0 / lam                         # U1, U5
    for a, b, n in (("#define G 4.30197e-6", "#define G %r" % (G0 / lam), 1), ("#define A0 3490.54", "#define A0 %r" % (A00 * lam), 1), ("2.0889e-5", "%r" % (K0 / lam ** 2), 2), ("R<3200", "R<1e300", 1)):   # U1, U3
        assert S.SRC.count(a) == n, a
        S.SRC = S.SRC.replace(a, b)
    if mode == "ltf1": return S
    cum = S.cum

    def host(L, SET):                                                                                                          # U2, in kpc; only the first row of radii and the density go over to the unit
        lR = np.linspace(np.log(.5), np.log(3e4), 8001); R = np.exp(lR); ms = MB * np.minimum((R / (R + AH)) ** 2 / (60 / 61) ** 2, 1); mc, redge, Mc = law_cold(ms, R, G0, A00); M = ms + mc
        Ds = G0 * mc / (R * R * A00); Dl = np.zeros_like(R); fl, fs = np.zeros_like(R), np.ones_like(R)
        if mode == "saba": Dl, Ds, fl, fs = Ds, Dl, fs, fl
        E = np.vectorize(L.fE); e = A00 * E(Dl + Ds); wl = A00 * np.vectorize(L.fbS1)(Ds); rho = np.gradient(mc, R) / (4 * np.pi * R * R); rho[R > redge] = 0
        phi = -(cum(G0 * M / R, lR, True) + G0 * M[-1] / R[-1])
        return lR - np.log(lam), np.array([M, Dl, Ds, cum((e - wl) * R, lR, True), cum(e * R, lR, True), cum(A00 * E(Dl) * R, lR, True), np.full_like(R, 1e-9), rho * lam ** 3, fl, fs, np.sqrt(G0 * M / R), phi])

    def orbit(L, o):                                                                                                           # U4
        if o == "alone": return np.zeros(3), np.zeros(3)
        ra, rp = orb; lR = L.lR + np.log(lam); phi = lambda q: float(np.interp(np.log(q), lR, L.tb[11]))
        L2 = 2 * (phi(ra) - phi(rp)) / (1 / rp ** 2 - 1 / ra ** 2); R0 = min(ra, 300.); vt = math.sqrt(L2) / R0; vr2 = 2 * (phi(ra) + L2 / (2 * ra * ra) - phi(R0)) - vt * vt
        return np.array([R0 / lam, 0, 0]), np.array([-math.sqrt(max(vr2, 0.)), vt, 0])
    src = inspect.getsource(S.galaxy); old = 'Ms, Re = {"3e10": (3e10, 3.), "1e11": (1e11, 5.)}[gal]'; assert src.count(old) == 1
    S.BODY = body; exec(compile(src.replace(old, "Ms, Re = BODY[gal]"), "galaxy() of second.py, body from the list", "exec"), S.__dict__)   # U4
    S.cluster, S.orbit = host, orbit
    vf = os.environ.get("LSS1_VOLFLOOR")                                                                                        # trial knob: the bit's volume in set J from a density that may be finer than 0.3
    if vf:
        import textwrap
        ts = textwrap.dedent(inspect.getsource(S.Sim.tree)); a = "s.rho = s.m[-1]"; assert ts.count(a) == 1
        ts = ts.replace(a, "s.rhov = s.m[-1]*16/(4/3*np.pi*np.maximum(d[:, 16], %r)**3); s.rho = s.m[-1]" % float(vf)); ss = textwrap.dedent(inspect.getsource(S.Sim.shapes)); b = "s.m[-1]/s.rho[i-s.ns]*W"; assert ss.count(b) == 1
        ns_ = {}; exec(compile(ts + "\n" + ss.replace(b, "s.m[-1]/s.rhov[i-s.ns]*W"), "tree() and shapes() of second.py, volume knob", "exec"), S.__dict__, ns_); S.Sim.tree, S.Sim.shapes = ns_["tree"], ns_["shapes"]
    if mode == "sabb":
        sp0 = S.Sim.spheres

        def sp(s): r = sp0(s); s.held[:] = 0; return r
        S.Sim.spheres = sp
    return S


def ordinary(S, s, draw):
    """control: the cold bits as ordinary matter. Eddington's formula has no answer for a body with a sharp edge, so the speeds are drawn
    from the spread that holds each shell up (Jeans, equal in all directions), never above 0.95 of the speed of escape (DEPARTURES H1)"""
    ns = s.ns; r = np.geomspace(1e-3, 4e3, 6000); Ms = s.m[0] * ns; a = s.Re / 1.8153; ms = Ms * np.minimum((r / (r + a)) ** 2 / (60 / 61) ** 2, 1); mc, redge, Mc = law_cold(ms, r, S.G, S.A0)
    pull = S.G * (ms + mc) * r / (r * r + S.SOFT ** 2) ** 1.5; rho = np.gradient(mc, r) / (4 * np.pi * r * r); rho[r > redge] = 0; psi = S.cum(pull, r, True) + S.G * (ms[-1] + mc[-1]) / r[-1]
    sg2 = S.cum(rho * pull, r, True) / np.maximum(rho, 1e-300); q = np.linalg.norm(s.x[ns:] - s.cen, axis=1); sg = np.sqrt(np.maximum(np.interp(q, r, sg2), 0)); ve = np.sqrt(2 * np.interp(q, r, psi))
    v = np.random.default_rng(draw + 777).normal(size=(s.N, 3)) * sg[:, None]; sp = np.linalg.norm(v, axis=1); v *= np.minimum(1, .95 * ve / np.maximum(sp, 1e-12))[:, None]
    s.v[ns:] += v; s.st[ns:] = 3; s.force(); s.spheres()


def run(name, SET, orb, N, draw, mode="", tmax=5.):
    t0 = time.time(); Z = sats()
    if mode == "ltf1": S = load(1., mode); lam = 1.; s = S.Sim(SET, name, orb, N, draw, False)
    else:
        z = Z[name]; lam = z["Rh"] / 3.; ro = None if orb == "alone" else (z["outer"], z["inner"]) if orb == "host" else tuple(map(float, orb[1:].split("_")))
        S = load(lam, mode, ro, {name: (z["Ms"], 3.)}); s = S.Sim(SET, name, orb, N, draw, mode == "control", dt=float(os.environ.get("LSS1_DT", .5)))
        if mode == "control": ordinary(S, s, draw)
    out = [s.read(0)]; rmin = rmax = float(np.linalg.norm(s.cen)) * lam
    for i in range(1, round(tmax * 10) + 1):
        for _ in range(round(100 / s.tm)): s.go(1); q = float(np.linalg.norm(s.cen)) * lam; rmin, rmax = min(rmin, q), max(rmax, q)
        out.append(s.read(i / 10))
    c = list((ctypes.c_long * 4).in_dll(S.lib(), "CNT"))
    return dict(name=name, set=SET, orb=orb, N=N, draw=draw, mode=mode, unit_kpc=lam, sec=time.time() - t0, U0=s.U0, F0=s.F0, rmin=rmin, rmax=rmax, meetings=[int(q) for q in s.cnt],
                caps=dict(held_calls=c[0], held_at_cap=c[1], held_most_passes=c[2], middle_at_cap=c[3]), out=out)


def known():
    ok = []
    r = run("3e10", "J", "o1000_150", 80000, 1, "ltf1", tmax=.2); g = json.load(open(step0_caps.OLD + "/J_3e10_o1000_150_80000_d1.json")); same = r["out"] == g["out"][:3] and r["U0"] == g["U0"]
    print("K2  the copy with the cluster's tables and the unit 1 against the graded run J 3e10 1000 to 150, 0.2 billion years: %s" % ("the same in every number" if same else "DIFFERS")); ok.append(same)
    for name in ("fornax_1", "pegasus_4"):
        z = sats()[name]; lam = z["Rh"] / 3.; S = load(lam, "", None, {name: (z["Ms"], 3.)}); s = S.Sim("P", name, "alone", 80000, 1, False); s.meet(); got = int(s.cnt[0])
        p = 1 - np.exp(-.5 * K0 * (s.rho / lam ** 3) * (s.tm * GYR0 / 1e3)); rng = np.random.default_rng(5); n = s.N; tot = []          # the rule's rate, in kpc, Msun, km/s
        for _ in range(4):
            u = np.zeros(n, bool); k = 0; hit = rng.random(n) < p
            for i in rng.permutation(n):
                if u[i] or not hit[i]: continue
                f = s.nb[i][~u[s.nb[i]]]
                if len(f): u[i] = u[f[rng.integers(len(f))]] = True; k += 1
            tot.append(k)
        e = float(np.mean(tot)); good = abs(got / e - 1) < .05; ok.append(good); print("K3  %s: own meetings in one step %d, by the rule's rate in kpc, Msun and km/s %.0f (ratio %.3f, line 5 per cent)" % (name, got, e, got / e))
    print("known answers K2, K3: %s" % ("HOLD" if all(ok) else "DO NOT HOLD")); return all(ok)


def jobs(groups):
    V = json.load(open(ME + "/lss1_weight.json"))["votes_q2"]; J = dict(p=[], control=[], jalone=[], jhost=[])
    for d in (1, 2):
        for n in V:
            for o in ("alone", "host"): J["p"].append((n, "P", o, 80000, d, "")); J["control"].append((n, "P", o, 80000, d, "control")); J["j" + o].append((n, "J", o, 80000, d, ""))
    J["tear"] = [("sculptor_1", "P", "o80_3", 80000, 1, ""), ("sculptor_1", "P", "o80_3", 80000, 1, "control")]; J["tearj"] = [("sculptor_1", "J", "o80_3", 80000, 1, "")]
    J["sab"] = [("draco_1", "P", "host", 80000, 1, "saba"), ("sculptor_1", "P", "host", 80000, 1, "sabb")]; J["sabj"] = [("draco_1", "J", "host", 80000, 1, "saba")]
    return [j for g in groups for j in J[g]]


def nm(j): return "%s_%s_%s_%d_d%d%s" % (*j[:5], "_" + j[5] if j[5] else "")


def queue(lanes, groups):
    from concurrent.futures import ThreadPoolExecutor
    for d in ("runs", "logs", "locks"): os.makedirs(BOX + "/" + d, exist_ok=True)
    Q = jobs(groups); print("%d runs" % len(Q), flush=True)

    def go(j):
        n = nm(j); p = "%s/runs/%s.json" % (BOX, n)
        if os.path.exists(p): return
        try: os.mkdir("%s/locks/%s" % (BOX, n))
        except FileExistsError: return
        t = time.time(); c = subprocess.call([sys.executable, "-W", "ignore", "-B", os.path.abspath(__file__), "one", *map(str, j[:5]), p] + ([j[5]] if j[5] else []), stdout=open("%s/logs/%s.log" % (BOX, n), "w"), stderr=subprocess.STDOUT)
        print("%s %s, %.0f s, exit %d" % (time.strftime("%H:%M"), n, time.time() - t, c), flush=True)
    list(ThreadPoolExecutor(lanes).map(go, Q)); print("QUEUE DONE", *groups, flush=True)


if __name__ == "__main__":
    a = sys.argv
    if len(a) > 7 and a[1] == "one":
        r = run(a[2], a[3], a[4], int(a[5]), int(a[6]), a[8] if len(a) > 8 else "", tmax=float(os.environ.get("LSS1_TMAX", 5))); t = "%s.%d" % (a[7], os.getpid()); json.dump(r, open(t, "w")); os.replace(t, a[7])
    elif len(a) > 1 and a[1] == "known": sys.exit(0 if known() else 1)
    elif len(a) > 2 and a[1] == "queue": queue(int(a[2]), a[3:] or ["tear", "sab", "p", "control", "jalone"])
    else: sys.exit(__doc__)
