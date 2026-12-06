#!/usr/bin/env python3
"""DR4PG4 stages (criteria sections 2-3).  Mock skies only: no data vtilde enters anything here.
  caffeinate -i nice -n 17 python3 -I -B pg4_run.py --stage A        taper scale (DR4PG2's NR 0-99 select, 100-199 verify)
  ... --stage Bsky                                                    TP6c node histograms for K = 1,024 / 4,096 (and K*)
  ... --stage Btab [--K 1024,4096] [--tm TP6c]                        node tables from the histograms (+ 2,048 check)
  ... --stage Bfit                                                    the sampling-noise test and the frozen K*
  ... --stage C                                                       K7 check on the old TC skies, factor c if needed
  ... --stage sky                                                     fresh grading skies
Every fit stage: chunks of skies, atomic files under work/fits/, resumable; at most 2 processes; dispatch pauses while memory
free < 35 %, swap rising or free disk < 158 GB; each chunk records its process's peak resident memory.
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, signal, subprocess, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
import pg4_second as S2  # noqa: E402
sys.path.pop(0)
R, Q, P = L.R, L.Q, L.P
FITS = os.path.join(L.WORK, "fits")
G = {"rows": {}, "tb": {}}
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


def _term(sig, frm):
    raise SystemExit(143)


# ------------------------------------------------------------------ machine guard
def machine():
    mp_ = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    free = float(mp_.split(":")[-1].strip().rstrip("%"))
    sw = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout
    used = float(sw.split("used =")[1].split("M")[0])
    st = os.statvfs(L.HERE)
    disk = st.f_bavail * st.f_frsize / 1e9
    return free, used, disk


def guarded(jobs):
    last = None
    for j in jobs:
        while True:
            free, used, disk = machine()
            rising = last is not None and used > last + 256
            last = used
            if free >= 30 and disk >= 156 and not rising:      # D2
                break
            print(f"  [guard] memory free {free:.0f} %, swap used {used:.0f} MB{' (rising)' if rising else ''}, disk "
                  f"{disk:.1f} GB: waiting", flush=True)
            time.sleep(90)
        yield j


def pool_run(fn, jobs, nproc):
    t0 = time.time(); cpu = 0.0; peak = 0.0
    with mp.get_context("fork").Pool(nproc) as Pp:
        for i, (arg, dt, rss) in enumerate(Pp.imap_unordered(fn, guarded(jobs), chunksize=1)):
            cpu += dt; peak = max(peak, rss)
            if dt > 0:
                print(f"  {i + 1}/{len(jobs)} {arg if isinstance(arg, str) else arg[0]}: {dt:.0f} s, peak resident "
                      f"{rss:.2f} GB (wall {time.time() - t0:.0f} s)", flush=True)
    return cpu, time.time() - t0, peak


# ------------------------------------------------------------------ fits
def row_of(tm, tau, K=2048, cfac=1.0):
    key = (tm, float(tau), int(K), float(cfac))
    if key not in G["rows"]:
        G["rows"][key] = L.Row4(G["cfg"], tm, G["base"], tau, K, cfac)
    return G["rows"][key]


def fname(t):
    return os.path.join(FITS, f"{t['name']}_{t['k0']:03d}.npz")


def fit_job(t):
    path = fname(t)
    if os.path.exists(path):
        return t["name"], 0.0, L.rss_gb()
    t0 = time.time()
    row = row_of(t["tm"], t["tau"], t.get("K", 2048), t.get("cfac", 1.0))
    res = {k: [] for k in ("A", "sA", "f", "conv", "outside", "cfrac", "p")}
    for x, bins in L.xb(G["base"], G["cfg"], t["fam"], t["k0"], t["k1"], t.get("plant"), t["source"], G.get("kd")):
        if t["rung"] == "S2":
            key = (t["tm"], t["tau"], t.get("K", 2048), t.get("cfac", 1.0))
            if key not in G["tb"]:
                G["tb"][key] = S2.Tabs4(row)
            r = S2.second_fit(row, x, bins, G["tb"][key])
            for k in ("A", "sA", "f", "conv"):
                res[k].append(r[k])
            continue
        r = L.fit(row, x, bins, t["rung"])
        for k in ("A", "sA", "f", "conv", "outside"):
            res[k].append(r[k])
        if t["rung"] == "LC":
            res["cfrac"].append(r["comp_frac"])
        if t.get("gof"):
            res["p"].append(L.gof(row, x, r)["p"])
    tmp = path[:-4] + ".tmp.npz"
    try:
        np.savez(tmp, rss=L.rss_gb(), **{k: np.array(v) for k, v in res.items()}); os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return t["name"], time.time() - t0, L.rss_gb()


def task(name, source, fam, tm, rung, nsk, tau, K=2048, cfac=1.0, plant=None, gof=False, k_start=0):
    st = 5 if rung == "S2" else 10
    return [dict(name=name, source=source, fam=fam, tm=tm, rung=rung, k0=k, k1=min(k_start + nsk, k + st), tau=tau, K=K,
                 cfac=cfac, plant=plant, gof=gof) for k in range(k_start, k_start + nsk, st)]


def load(ts):
    parts = [np.load(fname(t)) for t in ts]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0].files if k != "rss"}, max(float(p["rss"]) for p in parts)


def first_then_rest(ts, nproc):
    """run the first chunk alone and check its peak resident memory (<= 2 GB) before the rest start."""
    cpu, wall, peak = pool_run(fit_job, ts[:1], 1)
    if peak > 1.5:
        raise SystemExit(f"first chunk's peak resident memory {peak:.2f} GB exceeds 1.5 GB (C3): stage not run")
    c2, w2, p2 = pool_run(fit_job, ts[1:], nproc)
    return cpu + c2, wall + w2, max(peak, p2)


def summ(d, truth=0.0):
    A, s = d["A"], d["sA"]
    sb = float(np.mean(s))
    return dict(n=len(A), mean=float(np.mean(A)), sd=float(np.std(A, ddof=1)), sbar=sb, bias=(float(np.mean(A)) - truth) / sb,
                sd_sbar=float(np.std(A, ddof=1)) / sb, cover=float(np.mean(np.abs(A - truth) <= s)), f_med=float(np.median(d["f"])))


# ------------------------------------------------------------------ stage A: taper scale
def stage_A(nproc):
    out("Stage A: taper scale by the frozen rule (DR4PG2's NR 0-59 select, 100-159 verify, D1; DR4PG3's 2,048-sky tables; "
        "tau = 0.01 from DR4PG3's committed fits of the same skies). " + L.HDR)
    res = {"cands": {}}
    chosen = None
    for tau in L.TAU_GRID:
        for half, k0 in (("select", 0), ("verify", 100)):
            ts = []
            for tm in ("BLc", "BLa", "TP6c", "TP6a"):
                ts += task(f"A_{tm}_tau{tau:g}_{half}", "old", "NR", tm, "LC", 60, tau, k_start=k0)
            if tau == 0.01:      # D1: DR4PG3's committed fits of the same skies at its own tau (bit-identical)
                cpu = wall = peak = 0.0
            else:
                for tm in ("BLc", "BLa", "TP6c", "TP6a"):
                    row_of(tm, tau)              # masses before the pool
                cpu, wall, peak = first_then_rest(ts, nproc)
            ok = True
            rr = {}
            for tm in ("BLc", "BLa", "TP6c", "TP6a"):
                if tau == 0.01:
                    fs = [np.load(os.path.join(L.PG3, "work", "cal", f"NR_{tm}_LLC_none_200_{k:03d}.npz")) for k in range(k0, k0 + 60, 10)]
                    d = {k: np.concatenate([f_[k] for f_ in fs]) for k in ("A", "sA", "f")}
                else:
                    d, _ = load([t for t in ts if t["tm"] == tm])
                s = summ(d)
                p = abs(s["bias"]) <= 0.2 and 0.8 <= s["sd_sbar"] <= 1.25
                ok &= p
                rr[tm] = dict(s, pass_=bool(p))
                out(f"  tau {tau:g} {half:6s} {tm:5s}: mean A {s['mean']:+.4f} ({s['bias']:+.3f} sigma-bar), SD/sigma-bar "
                    f"{s['sd_sbar']:.3f}, sigma-bar {s['sbar']:.4f}: {'PASS' if p else 'FAIL'}")
            out(f"  tau {tau:g} {half}: {'PASS' if ok else 'FAIL'} (cpu {cpu:.0f} s, wall {wall:.0f} s, peak resident {peak:.2f} GB)")
            res["cands"][f"{tau:g}_{half}"] = dict(rows=rr, pass_=bool(ok), cpu=cpu, wall=wall, peak=peak)
            if not ok:
                break
            if half == "verify":
                chosen = tau
        if chosen is not None:
            break
    res["tau"] = chosen
    out(f"FROZEN tau = {chosen}" if chosen is not None else "No candidate passes: every cell is NO WORD.")
    return res


# ------------------------------------------------------------------ stage B: TP6 node histograms and tables
HB = 1024   # skies per histogram block


def hpath(tm, kn, t, b):
    return os.path.join(L.TAB4, f"hist_{tm}_{kn}_{t}_{b}.npy")


def hist_job(arg):
    tm, kn, t, b = arg
    path = hpath(tm, kn, t, b)
    if os.path.exists(path):
        return str(arg), 0.0, L.rss_gb()
    t0 = time.time()
    cfg = G["cfg"]; ix = cfg[t]["idx"]; GLs = L.gls(t)
    A = float(L.NODES[tm][kn])
    cnt = np.zeros((len(ix), L.NG), np.int64)
    k = b * HB
    while k < (b + 1) * HB:
        if A == 0.0 and k < 2048:
            V = np.load(P.sky_path(t, "D", k // 64))[:, ix].astype(np.float64); k += 64
        else:
            V = np.stack([R.node_sky_N(GLs, t, tm, A, kk)[0] for kk in range(k, k + 16)])[:, ix].astype(np.float64); k += 16
        bb = np.clip(np.floor((np.log(np.maximum(V, 1e-30)) - (L.X0 - L.DX / 2)) / L.DX).astype(np.int64), 0, L.NG - 1)
        flat = (np.arange(len(ix))[None, :] * L.NG + bb).ravel()
        cnt += np.bincount(flat, minlength=len(ix) * L.NG).reshape(len(ix), L.NG)
    tmp = path[:-4] + ".tmp.npy"
    np.save(tmp, cnt.astype(np.uint16)); os.replace(tmp, path)
    return str(arg), time.time() - t0, L.rss_gb()


def stage_Bsky(nproc, Kmax, tms):
    jobs = [(tm, kn, t, b) for tm in tms for kn in range(len(L.NODES[tm])) for t in L.TAGS for b in range(Kmax // HB)]
    os.makedirs(L.TAB4, exist_ok=True)
    cpu, wall, peak = pool_run(hist_job, jobs[:1], 1)
    if peak > 1.5:
        raise SystemExit(f"peak resident {peak:.2f} GB > 1.5 GB (C3)")
    c2, w2, p2 = pool_run(hist_job, jobs[1:], nproc)
    out(f"Stage B skies {tms} up to K = {Kmax}: cpu {cpu + c2:.0f} s, wall {wall + w2:.0f} s, peak resident {max(peak, p2):.2f} GB")


def stage_Btab(K, tm, write_ncz=True):
    """NA (and NCZ) for template tm from the first K skies of the histograms (DR4PG1's smooth_tables / cum_table)."""
    from numpy.lib.format import open_memmap
    cfg = G["cfg"]
    nodes = L.NODES[tm]; Kn = len(nodes)
    n = sum(len(cfg[t]["idx"]) for t in L.TAGS)
    check = K == 2048
    if not check:
        names = {"NA": (n, L.NG, Kn, 3)} | ({"NCZ": (n, L.NG + 1, Kn)} if write_ncz else {})
        if all(os.path.exists(L.tab4(tm, k, K)) for k in names):
            return {}
        mm = {k: open_memmap(L.tab4(tm, k, K)[:-4] + ".tmp.npy", mode="w+", dtype=np.float32, shape=s) for k, s in names.items()}
    worst = 0.0
    o = 0
    for t in L.TAGS:
        nt = len(cfg[t]["idx"])
        for kn in range(Kn):
            c = sum(np.load(hpath(tm, kn, t, b)).astype(np.int64) for b in range(K // HB))
            d0, d1, d2 = P.smooth_tables(c, K, L.Q.HK / L.DX)
            tn = np.stack([d0, d1, d2], -1).astype(np.float32)
            if check:
                ref = L.LazyMap(R.tab(tm, "NA"))[o:o + nt, :, kn, :]
                worst = max(worst, float(np.max(np.abs(tn - ref))))
            else:
                mm["NA"][o:o + nt, :, kn, :] = tn
                if "NCZ" in mm:
                    mm["NCZ"][o:o + nt, :, kn] = P.cum_table(c, K)
            del c, d0, d1, d2, tn
        o += nt
    if check:
        out(f"Stage B check: {tm} node tables from 2,048 skies of this lane's histograms vs DR4PG3's: max |difference| {worst:.3g}")
        return dict(check_worst=worst)
    for k in mm:
        mm[k].flush()
    del mm
    for k in names:
        os.replace(L.tab4(tm, k, K)[:-4] + ".tmp.npy", L.tab4(tm, k, K))
    out(f"Stage B tables: {tm} K = {K} written ({', '.join(names)})")
    return {}


def stage_Bfit(nproc, tau):
    out("Stage B: sampling-noise test on TP6c (P_TP6c 0-99 from DR4PG2, K8f_TP6c 0-99 from DR4PG3), tau = %g. " % tau + L.HDR)
    ts = []
    for K in L.KSKY:
        for fam in ("P_TP6c", "K8f_TP6c"):
            ts += task(f"B_{fam}_K{K}", "old", fam, "TP6c", "LC", 100, tau, K=K)
    row_of("TP6c", tau, 1024); row_of("TP6c", tau, 4096)
    cpu, wall, peak = first_then_rest(ts, nproc)
    res = {"b": {}}
    ok = True
    fits = {}
    for fam in ("P_TP6c", "K8f_TP6c"):
        truth = L.a_true(fam)
        sb = float(np.mean(load([t for t in ts if t["name"] == f"B_{fam}_K2048"])[0]["sA"]))
        b = {}
        for K in L.KSKY:
            d, _ = load([t for t in ts if t["name"] == f"B_{fam}_K{K}"])
            b[K] = (float(np.mean(d["A"])) - truth) / sb
        mono = b[1024] > b[2048] > b[4096]
        den = b[2048] - b[4096]
        ratio = (b[1024] - b[2048]) / den if den != 0 else float("nan")
        noise = bool(mono and 1.0 <= ratio <= 4.0)
        # least squares b = b_inf + c / K through the three points
        X = np.stack([np.ones(3), 1.0 / np.array(L.KSKY, float)], 1)
        coef = np.linalg.lstsq(X, np.array([b[K] for K in L.KSKY]), rcond=None)[0]
        fits[fam] = coef
        ok &= noise
        res["b"][fam] = dict(b={str(k): v for k, v in b.items()}, ratio=ratio, monotone=bool(mono), noise=noise,
                             b_inf=float(coef[0]), c=float(coef[1]), sbar2048=sb)
        out(f"  {fam}: bias at K = 1,024 / 2,048 / 4,096: {b[1024]:+.3f} / {b[2048]:+.3f} / {b[4096]:+.3f} sigma-bar; "
            f"ratio of steps {ratio:.2f} (noise ~ 1/K gives 2; read in [1, 4]); fit b_inf {coef[0]:+.3f}, c / 2048 "
            f"{coef[1] / 2048:+.3f}: {'scales as noise' if noise else 'does NOT scale as noise'}")
    kstar = None
    if ok:
        for Ks in L.KSTAR_GRID:
            if all(abs(fits[f][0] + fits[f][1] / Ks) <= 0.1 for f in fits):
                kstar = Ks
                break
    res["noise"] = bool(ok); res["Kstar"] = kstar
    res.update(cpu=cpu, wall=wall, peak=peak)
    out(f"  sampling-noise reading: {'SCALES AS NOISE' if ok else 'DOES NOT SCALE AS NOISE'}; frozen K* = {kstar} "
        f"(cpu {cpu:.0f} s, wall {wall:.0f} s, peak resident {peak:.2f} GB)")
    if not ok or kstar is None:
        out("  => TP6 (both footings) is NO WORD by the frozen rule; BL proceeds alone.")
    return res


# ------------------------------------------------------------------ stage C: K7 on the old TC skies
def stage_C(nproc, cells, tau, Kstar):
    out("Stage C: K7's rule on the old TC skies (DR4PG2 k 0-29 + DR4PG3 k 30-59). " + L.HDR)
    res = {"c": None, "rows": {}}
    for c in L.C_GRID:
        ts = []
        for tm in cells:
            K = Kstar if tm.startswith("TP6") else 2048
            row_of(tm, tau, K, c)
            ts += task(f"C_{tm}_c{c:g}", "old", "TC_" + tm, tm, "LC", 60, tau, K=K, cfac=c)
        cpu, wall, peak = first_then_rest(ts, nproc)
        ok = True
        for tm in cells:
            d, _ = load([t for t in ts if t["tm"] == tm])
            s = summ(d, 1.0)
            p = abs(s["bias"]) <= 0.5 and 0.53 <= s["cover"] <= 0.84
            ok &= p
            res["rows"][f"{tm}_c{c:g}"] = dict(s, pass_=bool(p))
            out(f"  c = {c:g} {tm:5s}: mean A {s['mean']:+.4f} ({s['bias']:+.3f} sigma-bar from 1), cover {s['cover']:.3f}, "
                f"f median {s['f_med']:.3f}: {'PASS' if p else 'FAIL'}")
        out(f"  c = {c:g}: {'PASS' if ok else 'FAIL'} (cpu {cpu:.0f} s, wall {wall:.0f} s, peak {peak:.2f} GB)")
        if ok:
            res["c"] = c
            break
    if res["c"] is None:
        res["c"] = 1.0
        res["cells"] = [tm for tm in cells if res["rows"][f"{tm}_c1"]["pass_"]]
        out(f"No factor passes for every template: c = 1 kept; templates failing K7's rule there are NO WORD; proceeding: "
            f"{res['cells']}")
    else:
        res["cells"] = list(cells)
    out(f"FROZEN companion-shift factor c = {res['c']}" + (" (no refinement)" if res["c"] == 1.0 else ""))
    return res


# ------------------------------------------------------------------ fresh grading skies
def sky_job(arg):
    t, fam, ch = arg
    path = L.sky4_path(t, fam, ch)
    if os.path.exists(path):
        return str(arg), 0.0, L.rss_gb()
    t0 = time.time()
    GLs = L.gls(t)
    ks = range(ch * L.CHUNK, min(L.NSKY[fam], (ch + 1) * L.CHUNK))
    V = np.empty((len(ks), GLs["n"]), np.float32); C = np.empty_like(V, dtype=np.int8); B = np.empty_like(V, dtype=np.int8)
    for j, k in enumerate(ks):
        V[j], C[j], B[j], _ = L.make_sky4(GLs, t, fam, k)
    tmp = path[:-4] + ".tmp.npz"
    np.savez(tmp, vt=V, code=C, rb=B); os.replace(tmp, path)
    return str(arg), time.time() - t0, L.rss_gb()


def stage_sky(nproc, cells, cap=1.5, fams_only=None):
    fams = ["NR", "C", "HI", "LO"] + [p + tm for tm in cells for p in ("P_", "TC_", "K8m_", "K8f_")]
    if fams_only:
        fams = [f for f in fams if f in fams_only]
    jobs = [(t, f, ch) for t in L.TAGS for f in fams for ch in range((L.NSKY[f] + L.CHUNK - 1) // L.CHUNK)]
    os.makedirs(L.SKIES4, exist_ok=True)
    cpu, wall, peak = pool_run(sky_job, jobs[:1], 1)
    if peak > cap:
        raise SystemExit(f"peak resident {peak:.2f} GB > {cap} GB (C3 / C5)")
    c2, w2, p2 = pool_run(sky_job, jobs[1:], nproc)
    out(f"Fresh skies {fams}: cpu {cpu + c2:.0f} s, wall {wall + w2:.0f} s, peak resident {max(peak, p2):.2f} GB")


def save_frozen(upd):
    fn = os.path.join(L.HERE, "pg4_frozen.json")
    d = L.frozen(); d.update(upd)
    json.dump(d, open(fn, "w"), indent=1, default=L.jdump)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", required=True); ap.add_argument("--nproc", type=int, default=2)
    ap.add_argument("--K", default="1024,4096"); ap.add_argument("--cap", type=float, default=1.5)
    ap.add_argument("--fams", default=""); ap.add_argument("--tm", default="TP6c"); ap.add_argument("--Kmax", type=int, default=4096)
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, _term)
    os.makedirs(FITS, exist_ok=True)
    cfg = L.light_cfg()
    G["cfg"] = cfg; G["base"] = Q.Row(cfg)
    fz = L.frozen()
    if a.stage == "A":
        r = stage_A(a.nproc); save_frozen({"tau": r["tau"]})
    elif a.stage == "Bsky":
        stage_Bsky(a.nproc, a.Kmax, a.tm.split(","))
    elif a.stage == "Btab":
        r = {}
        for K in [int(k) for k in a.K.split(",")]:
            r[str(K)] = stage_Btab(K, a.tm, write_ncz=(K != 1024))
    elif a.stage == "Bfit":
        r = stage_Bfit(a.nproc, fz["tau"]); save_frozen({"noise": r["noise"], "Kstar": r["Kstar"]})
    elif a.stage == "C":
        cells = ["BLc", "BLa"] + (["TP6c", "TP6a"] if fz.get("Kstar") else [])
        r = stage_C(a.nproc, cells, fz["tau"], fz.get("Kstar"))
        save_frozen({"cfac": r["c"], "cells": r["cells"]})
    elif a.stage == "sky":
        stage_sky(a.nproc, fz.get("cells", []) if not a.tm or a.stage != "sky" else a.tm.split(","), a.cap,
                  a.fams.split(",") if a.fams else None)
    else:
        raise SystemExit("unknown stage")
    tag = a.stage + (f"_{a.tm}" if a.stage.startswith("B") and a.stage != "Bfit" else "")
    if lines:
        open(os.path.join(L.HERE, f"pg4_stage{tag}.out"), "a").write("\n".join(lines) + "\n")
    if a.stage in ("A", "Bfit", "C"):
        json.dump(r, open(os.path.join(L.HERE, f"pg4_stage{tag}.json"), "w"), indent=1, default=L.jdump)


if __name__ == "__main__":
    main()
