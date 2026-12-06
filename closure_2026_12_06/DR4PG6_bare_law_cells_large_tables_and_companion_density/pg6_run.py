#!/usr/bin/env python3
"""DR4PG6 stages (criteria sections 2-3).  Mock skies only: no data vtilde enters anything here.
  caffeinate -i nice -n 17 python3 -I -B pg6_run.py --step prior --K 4096|16384      prior-draw histograms
  ... --step tables --K 4096|16384 [--half 1|2]                                       node and companion tables
  ... --step stageA                                                                   fix 1 on DR4PG4's TC skies (gate)
  ... --step stageC                                                                   error factor on CALNR skies
  ... --step sky                                                                      fresh grading skies
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, signal, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg6_guard as GD  # noqa: E402
import pg6_lib as G6  # noqa: E402
import pg4_run as RUN  # noqa: E402
sys.path.pop(0)
L, Q, R = G6.L, G6.Q, G6.R
FITS = os.path.join(L.WORK, "fits6")
X = {"rows": {}, "tb": {}}
lines = []
SEED0 = 44_000_000_000
FAMID = {"CALNR": 1, "NR": 2, "C": 3, "HI": 4, "LO": 5, "P_BLc": 10, "P_BLa": 11, "TC_BLc": 20, "TC_BLa": 21,
         "K8m_BLc": 30, "K8m_BLa": 31, "K8f_BLc": 40, "K8f_BLa": 41}
NSKY = {"CALNR": 200, "NR": 200, "C": 60, "HI": 30, "LO": 30}
for _t in G6.TMS:
    NSKY["P_" + _t] = 100; NSKY["TC_" + _t] = 60; NSKY["K8m_" + _t] = 100; NSKY["K8f_" + _t] = 100


def out(s=""):
    print(s, flush=True); lines.append(s)


def _term(sig, frm):
    raise SystemExit(143)


# ------------------------------------------------------------------ fits with Row6
def row6(tm, tag):
    key = (tm, tag)
    if key not in X["rows"]:
        X["rows"][key] = G6.Row6(RUN.G["cfg"], tm, RUN.G["base"], tag)
    return X["rows"][key]


def fname6(t):
    return os.path.join(FITS, f"{t['name']}_{t['k0']:03d}.npz")


def task6(name, source, fam, tm, rung, nsk, tag, plant=None, gof=False, k_start=0):
    st = 5 if rung == "S2" else 10
    return [dict(name=name, source=source, fam=fam, tm=tm, rung=rung, k0=k, k1=min(k_start + nsk, k + st), tag=tag,
                 plant=plant, gof=gof) for k in range(k_start, k_start + nsk, st)]


def fit_job6(t):
    path = fname6(t)
    if os.path.exists(path):
        return t["name"], 0.0, L.rss_gb()
    t0 = time.time()
    row = row6(t["tm"], t["tag"])
    res = {k: [] for k in ("A", "sA", "f", "conv", "outside", "cfrac", "p")}
    for x, bins in L.xb(RUN.G["base"], RUN.G["cfg"], t["fam"], t["k0"], t["k1"], t.get("plant"), t["source"], RUN.G.get("kd")):
        if t["rung"] == "S2":
            import pg6_second as S6
            key = (t["tm"], t["tag"])
            if key not in X["tb"]:
                X["tb"][key] = S6.Tabs6(row)
            r = S6.second_fit(row, x, bins, X["tb"][key])
            for k in ("A", "sA", "f", "conv"):
                res[k].append(r[k])
            continue
        r = G6.fit(row, x, bins, t["rung"])
        for k in ("A", "sA", "f", "conv", "outside"):
            res[k].append(r[k])
        if t["rung"] == "LC":
            res["cfrac"].append(r["comp_frac"])
        if t.get("gof"):
            res["p"].append(G6.gof(row, x, r)["p"])
    tmp = path[:-4] + ".tmp.npz"
    try:
        np.savez(tmp, rss=L.rss_gb(), **{k: np.array(v) for k, v in res.items()}); os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return t["name"], time.time() - t0, L.rss_gb()


def load6(ts):
    parts = [np.load(fname6(t)) for t in ts]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0].files if k != "rss"}, max(float(p["rss"]) for p in parts)


def run_fits(ts):
    for tm, tag in sorted({(t["tm"], t["tag"]) for t in ts}):
        row6(tm, tag)                  # masses in the parent
    n = GD.install(RUN)
    cpu, wall, peak = RUN.pool_run(fit_job6, ts[:1], 1)
    if peak > 2.2:                     # D4: was 1.5 (coordinator's go; memory watched during the run)
        raise SystemExit(f"first fit chunk's peak resident {peak:.2f} GB > 2.2 GB: stage not run")
    c2, w2, p2 = RUN.pool_run(fit_job6, ts[1:], n)
    return dict(cpu=cpu + c2, wall=wall + w2, peak=max(peak, p2), nproc=n)


# ------------------------------------------------------------------ prior-draw histograms
def step_prior(K):
    os.makedirs(G6.PRIOR, exist_ok=True)
    cfg = RUN.G["cfg"]
    jobs = [(t, ch, i0, i1, K, cfg) for (t, ch, i0, i1) in G6.chunks_of(cfg)]
    n = GD.install(RUN)
    t0 = time.time(); cpu = 0.0; peak = 0.0
    with mp.get_context("fork").Pool(min(n, len(jobs))) as Pp:
        for arg, dt, rss in Pp.imap_unordered(G6.prior_job, RUN.guarded(jobs), chunksize=1):
            cpu += dt; peak = max(peak, rss)
            print(f"  prior job {arg}: {dt:.0f} s, peak resident {rss:.2f} GB (wall {time.time() - t0:.0f} s)", flush=True)
    out(f"prior draws to K = {K}: {len(jobs)} jobs, {n} processes; cpu {cpu:.0f} s, wall {time.time() - t0:.0f} s, peak resident {peak:.2f} GB")


def step_tables(K, half):
    import shutil

    def drop_prior():
        """after the last template's part files exist: the prior-draw histograms and the copied sky inputs are no longer
        needed (regenerable from the seeds); removed to keep work/ under 10 GB."""
        shutil.rmtree(G6.PRIOR, ignore_errors=True)
        for t in L.TAGS:
            f = os.path.join(L.WORK, "prep", f"GLs_{t}.pkl")
            if os.path.exists(f):
                os.remove(f)
        out("  removed work/prior (histograms) and the copied sky inputs before the last assembly (disk)")
    for i, tm in enumerate(G6.TMS):
        tag = K if half is None else (20480 + half)
        t0 = time.time()
        last = (i == len(G6.TMS) - 1) and half is None and K == 16384
        rss = G6.build_tables(tm, K if half is None else 2048, tag, half, before_assemble=drop_prior if last else None)
        out(f"tables {tm} K = {K} half {half} (tag {tag}): wall {time.time() - t0:.0f} s, child peak resident {rss:.2f} GB")
        if rss > 1.5:
            raise SystemExit("table build over 1.5 GB resident")


# ------------------------------------------------------------------ stage A
def step_stageA():
    out("Stage A (fix 1, gate): planted companion densities from 4,096 prior skies on DR4PG4's fresh TC skies. " + L.HDR)
    ts = []
    comp = {}
    for tm in G6.TMS:
        for tag, K, half in ((4096, 4096, None), (20481, 2048, 1), (20482, 2048, 2)):
            t0 = time.time()
            rss = G6.build_tables(tm, K, tag, half)
            if rss > 1.5:
                raise SystemExit(f"table build reached {rss:.2f} GB resident")
            tb = time.time() - t0
            tt = task6(f"A_TC_{tm}_K{tag}", "fresh", "TC_" + tm, tm, "LC", 60, tag)
            c = run_fits(tt)
            c.update(build_wall=tb, build_rss=rss)
            comp[f"{tm}_{tag}"] = c
            out(f"  {tm} tag {tag}: tables built in {tb:.0f} s (child peak {rss:.2f} GB); fits cpu {c['cpu']:.0f} s, wall "
                f"{c['wall']:.0f} s, peak {c['peak']:.2f} GB")
            ts += tt
            X["rows"].pop((tm, tag), None)
            for n_ in ("NA", "NCZ", "SA", "BA"):
                os.remove(G6.tab6(tm, n_, tag))
    res = {}
    known = json.load(open(os.path.join(L.HERE, "pg6_known.json")))
    for tm in G6.TMS:
        d, _ = load6([t for t in ts if t["name"] == f"A_TC_{tm}_K4096"])
        sb = float(np.mean(d["sA"])); m = float(np.mean(d["A"]))
        b = (m - 1) / sb
        cover = float(np.mean(np.abs(d["A"] - 1) <= d["sA"]))
        bh = []
        for tag in (20481, 20482):
            dh, _ = load6([t for t in ts if t["name"] == f"A_TC_{tm}_K{tag}"])
            bh.append((float(np.mean(dh["A"])) - 1) / sb)
        s_tab = abs(bh[0] - bh[1]) / 2
        ok = abs(b) <= 0.5 + s_tab and 0.53 <= cover <= 0.84
        res[tm] = dict(mean=m, sbar=sb, bias=b, cover=cover, halves=bh, s_tab=s_tab, pass_=bool(ok),
                       f_med=float(np.median(d["f"])), cfrac=float(np.mean(d["cfrac"])))
        out(f"  {tm}: TC mean A {m:+.4f}, {b:+.3f} sigma-bar from 1 (halves {bh[0]:+.3f} / {bh[1]:+.3f}, s_tab {s_tab:.3f}); "
            f"cover {cover:.3f}; f median {res[tm]['f_med']:.3f}, companion share {res[tm]['cfrac']:.3f}: "
            f"{'PASS' if ok else 'FAIL'} (line |b| <= 0.5 + s_tab, cover 0.53-0.84)")
    tw = known.get("twin_TC", {})
    for tm in G6.TMS:
        if tm in tw:
            low = abs(tw[tm]["bias"]) > 0.5
            out(f"  twin (DR4PG4's scaled shift, c = 0.75, reproduced in the known answer) {tm}: {tw[tm]['bias']:+.3f} sigma-bar: "
                f"{'reads low, as it must' if low else 'DOES NOT read low'}")
            res[tm]["twin_low"] = bool(low)
    res["compute"] = comp
    json.dump(res, open(os.path.join(L.HERE, "pg6_stageA.json"), "w"), indent=1)
    out("STAGE A: " + ", ".join(f"{tm} {'PASS' if res[tm]['pass_'] else 'FAIL -> NO WORD (COMPANION STATES)'}" for tm in G6.TMS))


# ------------------------------------------------------------------ skies of this lane
def sky_seed6(t, fam, k):
    return SEED0 + FAMID[fam] * 10_000_000 + L.TAGS.index(t) * 1_000_000 + k


def _gls_sub(GLs, idx):
    n = GLs["n"]
    g = dict(GLs)
    g["c"] = G6.D.SX.sub(GLs["c"], idx, n); g["star"] = G6.D.SX.sub(GLs["star"], idx, n)
    for k in ("L1", "L2", "has_rv", "vr_meas"):
        g[k] = GLs[k][idx]
    g["n"] = len(idx)
    return g


def make_sky6(GLs, t, fam, k):
    """one grading sky; companion-population families in two pair halves (DEPARTURES.md D1)."""
    seed = sky_seed6(t, fam, k)
    tm = fam.split("_", 1)[1] if "_" in fam else None
    tw0 = fam in ("NR", "CALNR") or fam.startswith("P_") or fam.startswith("K8")
    pop = L.T.pop_of("TW0") if tw0 else (L.T.pop_of("C") if fam == "C" or fam.startswith("TC_") else L.T.pop_of(fam))
    tmpl = L.TEMPL[tm] if tm else None
    A = R.a_true(fam) if tm else 1.0
    n = GLs["n"]
    halves = [np.arange(n)] if tw0 else [np.arange(0, n, 2), np.arange(1, n, 2)]
    V = np.empty(n, np.float32); C = np.zeros(n, np.int8); B = np.zeros(n, np.int8); un = 0
    for h, idx in enumerate(halves):
        g = GLs if tw0 else _gls_sub(GLs, idx)
        sd = seed + 500_000 * h
        base = L.PZ.base_draws(g, sd)
        srng = np.random.default_rng([sd, 77, 0])
        crng = np.random.default_rng([seed, 900 + FAMID[fam]] + ([] if tw0 else [h]))
        o, st, u = R.sky_cx_A(g, base, srng, *L.PZ.WIN[t], pop=pop, crng=crng, tmpl=tmpl, A=A)
        V[idx] = np.asarray(o["vt"], np.float32)
        C[idx] = st["has1"].astype(np.int8) + 2 * st["has2"].astype(np.int8)
        B[idx] = Q.ruwe_bin(st["ruwe_max"]); un += int(u)
    return V, C, B, un


def sky6_path(t, fam, ch):
    return os.path.join(L.SKIES4, f"{t}_G6{fam}_{ch:03d}.npz")


def sky_job6(arg):
    t, fam, ch = arg
    path = sky6_path(t, fam, ch)
    if os.path.exists(path):
        return str(arg), 0.0, L.rss_gb()
    t0 = time.time()
    GLs = L.gls(t)
    ks = range(ch * L.CHUNK, min(NSKY[fam], (ch + 1) * L.CHUNK))
    V = np.empty((len(ks), GLs["n"]), np.float32); C = np.empty_like(V, dtype=np.int8); B = np.empty_like(V, dtype=np.int8)
    for j, k in enumerate(ks):
        V[j], C[j], B[j], _ = make_sky6(GLs, t, fam, k)
    tmp = path[:-4] + ".tmp.npz"
    np.savez(tmp, vt=V, code=C, rb=B); os.replace(tmp, path)
    return str(arg), time.time() - t0, L.rss_gb()


def step_sky(fams, nmax=None):
    jobs = [(t, f, ch) for t in L.TAGS for f in fams for ch in range((NSKY[f] + L.CHUNK - 1) // L.CHUNK)]
    n = GD.install(RUN)
    if nmax:
        n = min(n, nmax); RUN.guarded = GD.guard_factory(n)
    cpu, wall, peak = RUN.pool_run(sky_job6, jobs, n)
    out(f"skies {fams}: cpu {cpu:.0f} s, wall {wall:.0f} s, peak resident {peak:.2f} GB")


# ------------------------------------------------------------------ stage C
def step_stageC(cells):
    out("Stage C: error factor lambda = SD(A-hat) / mean(sigma_A) on 200 CALNR Newton skies, 16,384-sky tables. " + L.HDR)
    ts = []
    for tm in cells:
        ts += task6(f"C_CALNR_{tm}", "fresh", "G6CALNR", tm, "LC", 200, 16384)
    comp = run_fits(ts)
    res = {}
    for tm in cells:
        d, _ = load6([t for t in ts if t["tm"] == tm])
        lam = float(np.std(d["A"], ddof=1) / np.mean(d["sA"]))
        res[tm] = dict(lam=lam, mean=float(np.mean(d["A"])), sd=float(np.std(d["A"], ddof=1)), sbar=float(np.mean(d["sA"])))
        out(f"  {tm}: SD {res[tm]['sd']:.4f}, mean sigma {res[tm]['sbar']:.4f} -> FROZEN lambda = {lam:.4f}")
    res["compute"] = comp
    json.dump(res, open(os.path.join(L.HERE, "pg6_stageC.json"), "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--step", required=True); ap.add_argument("--K", type=int, default=4096)
    ap.add_argument("--half", type=int, default=0); ap.add_argument("--nmax", type=int, default=0); ap.add_argument("--fams", default=""); ap.add_argument("--cells", default="BLc,BLa")
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, _term)
    os.makedirs(FITS, exist_ok=True)
    cfg = L.light_cfg()
    RUN.G["cfg"] = cfg; RUN.G["base"] = Q.Row(cfg)
    dU = cfg["U"]["conf"]["d"][cfg["U"]["idx"]].mean(); dV = cfg["V"]["conf"]["d"][cfg["V"]["idx"]].mean()
    RUN.G["kd"] = 0.074 / (dV - dU)
    t0 = time.time()
    if a.step == "prior":
        step_prior(a.K)
    elif a.step == "tables":
        step_tables(a.K, a.half or None)
    elif a.step == "stageA":
        step_stageA()
    elif a.step == "stageC":
        step_stageC(a.cells.split(","))
    elif a.step == "sky":
        step_sky(a.fams.split(","), a.nmax or None)
    out(f"[{a.step}] wall {time.time() - t0:.0f} s. " + L.HDR)
    open(os.path.join(L.HERE, f"pg6_{a.step}.out"), "a").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
