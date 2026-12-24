"""SDR1: known answers, voting runs, rows, letter runs (FROZEN_CRITERIA.md). Stores each run as one line of sdr1_runs_<set>.jsonl and goes on where it stopped.
python3 -B sdr1.py check [sabotage] | list | run <foot> <row> | early <foot> | push <foot>. Information only; adopts nothing; kappa = 1/2, 5.41 FITTED."""
import numpy as np, sys, os, json, struct, subprocess, tempfile, time
import sdr1_orbits as o, sdr1_body as b
HERE = os.path.dirname(os.path.abspath(__file__))
ROWS = dict(main={}, x_K167={"K": 167.}, a_Mb5={"Mb": 5e10}, b_Mb8={"Mb": 8e10}, c_LMC={"lmc": 1}, d_half={"wind": .5}, e_K333={"K": 333.}, f_deep={"deep": True}, g_compact={"half": 1}, h_light={"light": True}, i_sigma={"low": 1}, j_fine={"N": 10000, "fine": 2., "seed": 2})
BC = dict(aquarius_2=5.5, bootes_1=6.5, canes_venatici_1=5.6, carina_1=5.1, carina_2=0., coma_berenices_1=4.6, draco_1=7.0, fornax_1=5.5, hercules_1=0., hydrus_1=0., leo_1=1.0, leo_2=1.0, leo_4=6.0, reticulum_2=3.9, sculptor_1=6.5, segue_1=4.4, sextans_1=0., tucana_2=0., tucana_4=4.8, ursa_major_1=7.0, ursa_major_2=4.3, ursa_minor_1=7.0, willman_1=4.4)  # Gyr, near end of 68 per cent, arXiv:2206.07419 Table 3


def one(z, foot, row, push=False, early=False):
    kw = dict(row); H = o.Host(foot, kw.pop("Mb", 6.6e10)); lmc = o.lmc_now() if kw.pop("lmc", 0) else None; w, K = kw.get("wind", 1.), kw.get("K", 500.)
    sig = z["sig"] - (z["esig"] if kw.pop("low", 0) else 0); a = z["Rh"] / 2 if kw.pop("half", 0) else z["Rh"]
    if early:
        t = min(BC.get(z["name"], 0.), 3.)
        if t <= 0: return dict(name=z["name"], kind="no early date")
        P = o.follow(z["X"], z["V"], H, 0., T=t); tab, m, T, kind = o.table(P, H, 0.), o.met(P, H), t, "early"
    else:
        q = o.latest(z, H, .15 * K * w, K * w, lmc)
        if q is None: return dict(name=z["name"], kind="not touched", broken=False)
        tab, m, T, kind = q
    t0 = time.time(); kw.setdefault("N", 5000 if row in ({}, ROWS["j_fine"]) or push or (early and not row) else 2000)
    if kw.get("light"): kw["N"] = 1000
    r = b.run(z["Ms"], z["Rh"], sig, tab, foot, a=a, push=push, **kw); s0 = r["start"] if kw.get("light") else sig
    r.update(name=z["name"], kind=kind, met=m, gyr=T, vin=float(np.linalg.norm(tab[0, 2:5])), sec=time.time() - t0, broken=bool(b.broken(r, s0))); return {k: (float("%.5g" % v) if isinstance(v, float) else v) for k, v in r.items()}


def job(foot, name, **kw):
    F = HERE + "/sdr1_runs_%s_%s.jsonl" % (foot, name); done = {json.loads(l)["name"] for l in open(F)} if os.path.exists(F) else set()
    for z in o.satellites():
        if z["name"] in done: continue
        r = one(z, foot, ROWS.get(name, {}), **kw)
        with open(F, "a") as f: f.write(json.dumps(r) + "\n")


def box(N, side, T, dt, V, q, sab=False):
    h = [1., 1., q] + [0.] * 21; h[9], h[11], h[16] = side, dt, 1.
    P = np.c_[np.random.rand(N, 3) * side, V]; tab = np.zeros((2, 11)); tab[1, 0] = T
    fd, p = tempfile.mkstemp(); os.close(fd); open(p, "wb").write(struct.pack("3i", N, 0, 2) + np.array(h).tobytes() + P.tobytes() + tab.tobytes())
    r = subprocess.run([b.BIN, p, "3"] + (["s"] if sab else []), capture_output=True, text=True); os.remove(p); return [float(x) for x in r.stdout.split()], r.returncode


def check(sab):
    L, ok = [], True; np.random.seed(5)
    def say(s, good): nonlocal ok; ok &= bool(good); L.append(("pass  " if good else "FAIL  ") + s); print(L[-1], flush=True)
    H = o.Host("canonical"); x, v = np.array([80., 0, 0]), np.array([-40., 120., 30.]); P = o.follow(x, v, H, 0., 6.); r = np.linalg.norm(P[:, 1:4], axis=1)
    pot = np.concatenate([[0], np.cumsum(.5 * (H.g[1:] + H.g[:-1]) * np.diff(H.r))]); E = .5 * (P[:, 4:7] ** 2).sum(1) + np.interp(r, H.r, pot); Lz = np.linalg.norm(np.cross(P[:, 1:4], P[:, 4:7]), axis=1)
    mi = [r[i] for i in range(1, len(r) - 1) if r[i] < r[i - 1] and r[i] < r[i + 1]]
    say("(1) orbit without drag: angular momentum %.1e, energy %.1e of the speed squared, pericentres %.2f to %.2f kpc" % (np.ptp(Lz) / Lz[0], np.ptp(E) / (v @ v), min(mi), max(mi)), np.ptp(Lz) / Lz[0] < 1e-5 and np.ptp(E) / (v @ v) < 1e-5 and max(mi) / min(mi) < 1.01)
    N = 40000; V = np.random.randn(N, 3); a, rc = box(N, 1., 1. / N * 5, 1e-3 / N * 100, V * N, .15, sab)
    say("(2) meetings per charge over K 200 rho t: %.4f" % (a[0] / 5), abs(a[0] / 5 - 1) < .03)
    V = np.zeros((N, 3)); V[:N // 20, 0] = N; a2, r2 = box(N, 1., 1. / .15 / N, .05 / N, V, .15, sab)
    say("(3) stream at k rho t = 1 keeps %.4f of its speed, exp(-1/2) = %.4f" % (a2[1] / N, np.exp(-.5)), abs(a2[1] / N / np.exp(-.5) - 1) < .02)
    say("(4) books of every touch: momentum, energy with warmth kept (%s)" % ("yes" if not (rc or r2) else "NO"), not (rc or r2))
    if not sab:
        Z = o.satellites()
        for z in Z[:4]:
            q = o.latest(z, H)
            if q is None: continue
            t = q[0].copy(); t[:, 5:8] = 0; r = b.run(z["Ms"], z["Rh"], z["sig"], t, "canonical", K=0.); say("(5) control, no meetings, %s: size %.2f, spread %.2f of the start, %.2f Gyr" % (z["name"], r["size"], r["sig"] / z["sig"], q[2]), abs(r["size"] - 1) < .15 and abs(r["sig"] / z["sig"] - 1) < .1)
        open(HERE + "/sdr1_check.out", "w").write("\n".join(L + ["ALL PASS" if ok else "FAULT"]) + "\n")
    else: open(HERE + "/sdr1_SABOTAGE.out", "w").write("\n".join(L + ["refused" if not ok else "NOT REFUSED"]) + "\n")
    print("ALL PASS" if ok else "FAULT"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    c = sys.argv[1:]
    if c[0] == "check": b.build(); check(len(c) > 1)
    if c[0] == "list":
        for z in o.satellites(): print("%-18s %s Rh %.3f kpc, spread %.1f +- %.1f, stars %.1e Msun, now at %.0f kpc, orbit without drag %.0f to %.0f" % (z["name"], "classical" if z["classical"] else "faint    ", z["Rh"], z["sig"], z["esig"], z["Ms"], np.linalg.norm(z["X"]), z["peri"], z["apo"]))
    if c[0] == "run": [job(f, r) for r in c[2].split(",") for f in c[1].split(",")]
    if c[0] == "early": [job(f, "early", early=True) for f in c[1].split(",")]
    if c[0] == "earlyrow": ROWS["early_" + c[2]] = ROWS[c[2]]; job(c[1], "early_" + c[2], early=True)
    if c[0] == "push": [job(f, "push", push=True) for f in c[1].split(",")]
