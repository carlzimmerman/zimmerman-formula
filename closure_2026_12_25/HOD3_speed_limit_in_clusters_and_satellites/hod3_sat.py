"""HOD3, satellites (FROZEN_CRITERIA.md sections 3, 4, 6.5).   python3 -W ignore -B hod3_sat.py build | host N | check N | push N | drag N | grade
The programs are those of HOD1 (round galaxy), HPS1B (push) and SDR1 (drag), read only: their text is taken as it stands and the speed limit is put in; compiled copies and runs lie in _external_data/hod3/sat.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, subprocess, sys, time, types; sys.dont_write_bytecode = True; os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np; from concurrent.futures import ProcessPoolExecutor, as_completed
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../.."); BIG = ROOT + "/_external_data/hod3/sat"; os.makedirs(BIG, exist_ok=True); L5, L4 = ROOT + "/closure_2026_12_25", ROOT + "/closure_2026_12_24"; R1, HP, SD = L5 + "/HOD1_what_could_hold_it_off_the_disc", L4 + "/HPS1B_blind_host_push", L4 + "/SDR1_satellites_under_the_drag"
FL = {"0": (0., 0., 0.), "Y0.1": (0., .1, 0.), "Y0.2": (0., .2, 0.), "S2": (0., 0., 2.), "F1000": (1e6, 0., 0.), "F100": (1e4, 0., 0.)}; VAL = ("Y0.1", "Y0.2", "S2"); END = "HOD3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; F = "alt"
w2f = lambda f, y: f[0] + f[1] * y + (f[2] * y / 900) ** 2          # floor squared at depth y, (km/s)^2
def rep(t, a, b): assert t.count(a) == 1, (t.count(a), a); return t.replace(a, b)
def module(name, path, edits, **g):
    t = open(path).read(); [t := rep(t, a, b) for a, b in edits]; m = types.ModuleType(name); m.__file__ = path; m.__dict__.update(g); sys.modules[name] = m; exec(compile(t, path, "exec"), m.__dict__); return m
def push_program():
    return module("hps1b_fl", HP + "/hps1b.py", [("hit=rng.random(len(xc))<-np.expm1(-KM*200*rh*dt); vc[hit]*=1-.075", "yh=lam*np.where(r<H.edge,np.interp(H.edge,H.r,H.phi)-np.interp(r,H.r,H.phi),0); hit=(rng.random(len(xc))<-np.expm1(-KM*200*rh*dt))&((vc**2).sum(1)>=W2F(FLO,yh)); vc[hit]*=1-.075"),
        ("A,B=od[i1],od[i1+1]; ", "A,B=od[i1],od[i1+1]; kp=((vc[A]-vc[B])**2).sum(1)>=W2F(FLO,.5*(yh[A]+yh[B])); A,B=A[kp],B[kp]; ")], W2F=w2f, FLO=FL["0"])
def drag_program():
    o = module("sdr1_orbits", SD + "/sdr1_orbits.py", [("a = host.acc(Y[0]) - dr * host.dens(Y[0]) * Y[1]", "a = host.acc(Y[0]) - dr * (Y[1] @ Y[1] >= W2F(FLO, np.interp(math.sqrt(Y[0] @ Y[0]), host.r, depth(host)))) * host.dens(Y[0]) * Y[1]"),
        ("rho = np.interp(np.linalg.norm(P[:, 1:4], axis=1), host.r, host.rho, right=0.)", "r_ = np.linalg.norm(P[:, 1:4], axis=1); rho = np.interp(r_, host.r, host.rho, right=0.) * ((P[:, 4:7] ** 2).sum(1) >= W2F(FLO, np.interp(r_, host.r, depth(host))))"),
        ("-.5 * k * CM * 200 * rho[:, None] * v, np.interp(r, host.r, host.gc)[:, None] * x / r[:, None]]", "-.5 * k * CM * 200 * (rho * ((v ** 2).sum(1) >= W2F(FLO, np.interp(r, host.r, depth(host)))))[:, None] * v, np.interp(r, host.r, host.gc)[:, None] * x / r[:, None], W2F(FLO, np.interp(r, host.r, depth(host)))]")], W2F=w2f, FLO=FL["0"], depth=depth)
    b = module("sdr1_body", SD + "/sdr1_body.py", [("np.random.seed(seed); rh =", "flo = tab[:, 11].copy(); tab = tab[:, :11]; np.random.seed(seed); rh ="), ("np.ascontiguousarray(tab).tobytes())", "np.ascontiguousarray(tab).tobytes() + flo.tobytes())")]); b.BIN = BIG + "/sdr1_fl"
    s = module("sdr1_fl", SD + "/sdr1.py", []); s.ROWS["seed2"] = {"seed": 2}; return o, b, s
def depth(h):          # the push of the host at rest is its gravity inside the edge: y(r) = its integral out to the edge
    if not hasattr(h, "y_"): c = np.concatenate([[0], np.cumsum(.5 * (h.gc[1:] + h.gc[:-1]) * np.diff(h.r))]); h.y_ = c[-1] - c
    return h.y_
def build():
    t = rep(open(R1 + "/hod1_round.c").read(), '%g %.9g %d\\n",s[i].r', '%g %.9g %d %.9g %.9g %.9g\\n",s[i].r'); t = rep(t, "s[i].u,s[i].st);fclose(g);}\n  double fh=0", "s[i].u,s[i].st,pl[i],ee[i],yy[i]);fclose(g);}\n  double fh=0"); t = rep(t, "if(prof){FILE*g", "if(prof){xout();xdepth(&X,N,ar,am,aw,aC,yy);FILE*g"); open(BIG + "/round3.c", "w").write(t)
    subprocess.run(["cc", "-O3", "-march=native", "-I", R1, "-o", BIG + "/round3", BIG + "/round3.c", "-lm"], check=True)
    t = open(SD + "/sdr1_sim.c").read(); t = rep(t, "static double books_p,books_e;", "static double books_p,books_e,FL2=0;static long npass;"); t = rep(t, "static void touch(P*a,P*b){", "static void touch(P*a,P*b){if(FL2>0){double s2=0;for(int k=0;k<3;k++){double w=b->v[k]-a->v[k];s2+=w*w;}if(s2<FL2){npass++;return;}}"); t = rep(t, "fread(T,8,11*nt,f);fclose(f);", "fread(T,8,11*nt,f);double*FT=calloc(nt,8);fread(FT,8,nt,f);fclose(f);"); t = rep(t, "if(mode==1){", "if(mode==1){FL2=h[17];"); t = rep(t, "L[k]=T[11*it+k]*(1-w)+T[11*(it+1)+k]*w;", "L[k]=T[11*it+k]*(1-w)+T[11*(it+1)+k]*w;FL2=FT[it]*(1-w)+FT[it+1]*w;")
    open(BIG + "/sdr1_fl.c", "w").write(t); subprocess.run(["cc", "-O3", "-march=native", "-Wno-unused-result", "-o", BIG + "/sdr1_fl", BIG + "/sdr1_fl.c", "-lm"], check=True)
def host(a):
    """one galaxy of 6.6e10 Msun grown to today with the floor: share of gravity its push cancels on calm charge, in bins of radius"""
    v, aa, sd = a; p = BIG + "/host_%s_%g_%d.txt" % a; f = FL[v]; t = time.time()
    if not os.path.exists(p): subprocess.run(["nice", "-n", "5", BIG + "/round3", "n=6000", "loose=0", "own=2", "k=500", "q=.15", "wb=900", "mb=6.6e10", "a0=1.1312e-10", "rat=20", "aa=%g" % aa, "seed=%d" % sd, "fv=%g" % f[0] ** .5, "fy=%g" % f[1], "fs=%g" % f[2], "prof=" + p], check=True, stdout=open(p + ".log", "w"))
    return a, time.time() - t
BINS = np.append(10 * 2 ** np.arange(0, 3.1, .5), 1e9)       # the last bin runs from 80 kpc to 0.95 of the radius where the push ends
def share(v):
    P, W = [], []
    for aa in (.5, 1.):
        for sd in (1, 2):
            q = BIG + "/host_%s_%g_%d.txt" % (v, aa, sd)
            if not os.path.exists(q): return None
            z = np.loadtxt(q); r, c = z[:, 0], z[:, 4] > 0; ed = r[(z[:, 8] > 0)].max(); p = []; w = []
            for a, b in zip(BINS[:-1], BINS[1:]): i = c & (r >= a) & (r < min(b, .95 * ed)); p.append(np.average(z[i, 8] / z[i, 7], weights=z[i, 3]) if i.sum() > 20 else np.nan); w.append(np.sqrt(np.average(z[i, 1] ** 2 + (z[i, 2] / z[i, 0]) ** 2, weights=z[i, 3]) / 3) / 1.022712 if i.sum() > 20 else np.nan)
            P.append(p); W.append(w)
    P = np.array(P); assert not np.isnan(P).any(); return np.mean(P, axis=0), np.min(P, axis=0), np.mean(W, axis=0), P
_M = {}
def prog(k):
    if k not in _M: _M[k] = push_program() if k == "push" else drag_program()
    return _M[k]
def push(a):
    tag, v, name, lam, meet = a; m = prog("push"); m.FLO = FL[v]; H = m.Host(F); s = next(s for s in m.satellites() if s["name"] == name)
    if np.linalg.norm(s["x"]) >= H.edge: return a, None
    t = time.time(); o = m.run(s, F, lam=lam, meet=meet); o.update(Rh=s["Rh"], sig=s["sig"], wall=time.time() - t, tag=tag, v=v); return a, {k: (x.item() if hasattr(x, "item") else x) for k, x in o.items()}
def drag(a):
    tag, v, name, row = a; o, b, s = prog("drag"); o.FLO = FL[v]; z = next(z for z in o.satellites() if z["name"] == name); r = s.one(z, F, s.ROWS[row]); r.update(tag=tag, v=v); return a, r
def names(): return [l.split()[0] for l in open(SD + "/sdr1_list.out") if " Rh " in l]
def pool(fn, J, n, out):
    p = BIG + "/" + out; K = lambda a: json.dumps(a); have = {json.loads(l)["job"] for l in open(p)} if os.path.exists(p) else set(); J = [a for a in J if K(a) not in have]; t = time.time()
    with ProcessPoolExecutor(n) as ex:
        for i, z in enumerate(as_completed([ex.submit(fn, a) for a in J])): a, r = z.result(); open(p, "a").write(json.dumps(dict(job=K(a), r=r)) + "\n"); print("%d of %d, %.0f s: %s %s" % (i + 1, len(J), time.time() - t, " ".join(map(str, a)), "outside the edge" if r is None else "broken" if r.get("broken") else "whole"), flush=True)
def load(p): p = BIG + "/" + p; return [json.loads(l)["r"] for l in open(p) if json.loads(l)["r"]] if os.path.exists(p) else []
def stored(p): return {(d := json.loads(l))["name"]: d for l in open(p)}
def stream(f):
    o, b, s = prog("drag"); import struct, tempfile; np.random.seed(5); N = 40000; V = np.zeros((N, 3)); V[:N // 20, 0] = 200.; T = 1 / .15 / N / 200 * 200; h = [1., 1., .15] + [0.] * 21; h[9], h[11], h[16], h[17] = 1., .005 / 1, 1., f ** 2; K = 1 / (.15 * N) / 1.; h[1] = K; P = np.c_[np.random.rand(N, 3), V]; tab = np.zeros((2, 11)); tab[1, 0] = 1.; q = tempfile.mkstemp()[1]; open(q, "wb").write(struct.pack("3i", N, 0, 2) + np.array(h).tobytes() + P.tobytes() + tab.tobytes() + np.zeros(2).tobytes()); r = subprocess.run([b.BIN, q, "3"], capture_output=True, text=True).stdout.split(); os.remove(q); return float(r[1]) / 200
def known(k):
    if k[0] == "push": return push(("check", "0", k[1], 1., k[2]))[1]
    if k[0] == "drag": return drag(("check", "0", k[1], k[2]))[1]
    return stream(k[1])
if __name__ == "__main__":
    md, n = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 1
    if md == "build": build(); print("built")
    if md == "host":
        with ProcessPoolExecutor(n) as ex: [print(z.result(), flush=True) for z in as_completed([ex.submit(host, (v, aa, sd)) for v in ("0",) + VAL for aa in (.5, 1.) for sd in (1, 2)])]
    if md == "check":
        LG = []; bad = 0
        def ok(c, s): global bad; bad += not c; LG.append(("PASS " if c else "FAIL ") + s); print(LG[-1], flush=True)
        J = [("push", "draco_1", False), ("push", "carina_1", False), ("push", "draco_1", True), ("drag", "draco_1", "e_K333"), ("drag", "carina_1", "e_K333"), ("drag", "hercules_1", "e_K333"), ("stream", 0.), ("stream", 100.), ("stream", 250.)]
        with ProcessPoolExecutor(n) as ex: Z = list(ex.map(known, J))
        for j, z in zip(J, Z):
            if j[0] == "push": d = stored(ROOT + "/_external_data/hps1b/%s_alt.jsonl" % ("meet" if j[2] else "vote")).get(j[1]); d and ok(abs(z["R"] / d["R"] - 1) < .02 and abs(z["S"] / d["S"] - 1) < .02 and z["broken"] == d["broken"], "(5) HPS1B, %s%s, whole push, no floor: size %.4f, stored %.4f kpc; spread %.3f, %.3f km/s" % (j[1], ", meetings on" if j[2] else "", z["R"], d["R"], z["S"], d["S"]))
            if j[0] == "drag": d = stored(SD + "/sdr1_runs_alt_%s.jsonl" % j[2]).get(j[1]); ok(abs(z["size"] / d["size"] - 1) < .02 and abs(z["sig"] / d["sig"] - 1) < .02 and z["broken"] == d["broken"], "(5) SDR1, %s, row %s, no floor: size %.4f, stored %.4f; spread %.3f, %.3f km/s" % (j[1], j[2], z["size"], d["size"], z["sig"], d["sig"])) if "size" in d else LG.append("     SDR1, %s: %s, as stored" % (j[1], z["kind"]))
            if j[0] == "stream": w = 1. if j[1] > 200 else np.exp(-.5); ok(abs(z - w) < .02, "(5) stream of 200 km/s, floor %.0f: keeps %.4f of its speed, %.4f asked" % (j[1], z, w))
        LG += ["ALL PASS" if not bad else "%d FAILED" % bad, END]; print(LG[-2]); open(HERE + "/hod3_sat_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
    if md == "push": assert "ALL PASS" in open(HERE + "/hod3_sat_check.out").read(); pool(push, [("vote", v, s, float("%.3f" % np.nanmin(share(v)[0])), True) for v in VAL for s in names()], n, "push.jsonl")
    if md == "drag": assert "ALL PASS" in open(HERE + "/hod3_sat_check.out").read(); pool(drag, [("vote", v, s, row) for row in ("main", "a_Mb5", "b_Mb8", "g_compact", "e_K333", "seed2") for v in VAL for s in names()], n, "drag.jsonl")
    if md == "grade":
        LG = []; P_ = lambda s="": (print(s, flush=True), LG.append(s)); OUT = {}; ALLS = names(); fm = lambda v: " ".join("%.3f" % x for x in v); wp = lambda b, n: "TAKES THEM APART" if b > n / 2 else "STRAINS THEM" if b >= n / 4 else "ALLOWS THEM"; wd = lambda b, n: "BREAK IT" if b >= 5 and b >= n / 4 else "STRAIN IT" if b >= 2 else "ALLOW IT"
        P_("After FROZEN_CRITERIA.md sections 3 and 4. Alt only."); P_("\nThe host's push over gravity on its calm charge, a galaxy of 6.6e10 Msun grown to today, mean of four runs, bins from 10 kpc by factors 1.41, last one 80 kpc to 0.95 of where the push ends")
        for v in ("0",) + VAL: s = share(v); P_("  %-5s %s; lowest %.3f (of a single run %.3f); random speed each way %s km/s" % (v, fm(s[0]), s[0].min(), s[3].min(), " ".join("%.0f" % x for x in s[2])))
        Q, D = load("push.jsonl"), load("drag.jsonl"); st = stored(ROOT + "/_external_data/hps1b/meet_alt.jsonl"); s0 = stored(SD + "/sdr1_runs_alt_main.jsonl")
        P_("\nThe host's push, HPS1B's program, meetings on with the floor. Stored, whole push, no floor, meetings on: %d of %d broken" % (sum(d["broken"] for d in st.values()), len(st)))
        for v in VAL:
            q = [r for r in Q if r["v"] == v]; b = sum(r["broken"] for r in q); done = sum(1 for l in open(BIG + "/push.jsonl") if json.loads(json.loads(l)["job"])[1] == v) if q else 0
            if done < len(ALLS): P_("  %s: %d of %d in" % (v, done, len(ALLS))); continue
            OUT[v] = dict(push=wp(b, len(q))); th = sorted(r["thalf"] for r in q if r["thalf"] is not None); P_("  %-5s push %.3f of gravity: %d of %d inside the edge broken: THE HOST'S PUSH %s; whole: %s; half the inner charge gone after %.3f Gyr in the middle (%d of %d)" % (v, q[0]["lam"], b, len(q), OUT[v]["push"], ", ".join(r["name"] for r in q if not r["broken"]) or "none", th[len(th) // 2] if th else 0, len(th), len(q)))
        P_("\nThe drag, SDR1's program with the floor, host's push left out. Stored, no floor: %d of %d broken (%s)" % (sum(d["broken"] for d in s0.values()), len(s0), ", ".join(k for k in s0 if s0[k]["broken"])))
        for v in VAL:
            W = {}
            for row in ("main", "a_Mb5", "b_Mb8", "g_compact", "e_K333", "seed2"):
                js = {}
                for l in open(BIG + "/drag.jsonl") if D else []: j = json.loads(l); a = json.loads(j["job"]); a[1] == v and a[3] == row and js.update({a[2]: j["r"]})
                if len(js) < len(ALLS): P_("  %-5s %-9s %d of %d in" % (v, row, len(js), len(ALLS))); continue
                b = [k for k in js if js[k]["broken"]]; W[row] = wd(len(b), len(ALLS)); P_("  %-5s %-9s %2d of %d broken: SATELLITES %s; %s" % (v, row, len(b), len(ALLS), W[row], ", ".join(sorted(b))))
            if "main" in W: OUT.setdefault(v, {})["drag"] = W["main"]; OUT[v]["drag_fragile"] = [r for r in W if W[r] != W["main"]]; P_("  %-5s WORD, drag: SATELLITES %s%s" % (v, W["main"], ", FRAGILE (%s)" % ", ".join(OUT[v]["drag_fragile"]) if OUT[v]["drag_fragile"] else ""))
        P_("\n" + END); open(HERE + "/hod3_sat_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/hod3_sat_grade.json", "w"), indent=1)
