#!/usr/bin/env python3
"""DR4PG5 stage 1 (criteria FROZEN_CRITERIA.md, 69b5a256ff): the TP6c planted-sky bias against the number of node skies.
DR4PG4's estimator is used unchanged (pg4_lib / pg4_run / pg4_second / pg4_frozen.json copied byte for byte); this file adds
the node-sky histograms in 4,096-sky groups (combined into 16,384-sky sets), the tables of the ladder and of the disjoint
blocks, the known answer, the mutation twin, the fits of the three forms and the frozen words.  Mock skies only.
  caffeinate -i nice -n 17 python3 -I -B pg5_stage1.py --step hist|known|ladder|blocks16|report
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, signal, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg4_lib as L  # noqa: E402
import pg4_run as RUN  # noqa: E402
sys.path.pop(0)
R, Q, P = L.R, L.Q, L.P
TM = "TP6c"
NODES = L.NODES[TM]
GROUP = 4096
NGROUP = 16                       # 65,536 skies
HIST = os.path.join(L.WORK, "hist")
FAMS = (("P_TP6c", 1.0), ("K8f_TP6c", float(L.R.A_K8F["TP6c"])))
PG4_REF = {"P_TP6c": {1024: 0.716, 2048: 0.514, 4096: 0.362}, "K8f_TP6c": {1024: 1.361, 2048: 0.815, 4096: 0.471}}
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


# ------------------------------------------------------------------ machine guard (criteria section 4)
def guard_factory(nproc):
    need = 40 if nproc > 2 else 30

    def guarded(jobs):
        last = None
        for j in jobs:
            while True:
                free, used, disk = RUN.machine()
                rising = last is not None and used > last + 256
                last = used
                if free >= need and disk >= 156 and not rising:
                    break
                print(f"  [guard] memory free {free:.0f} % (need {need}), swap {used:.0f} MB{' rising' if rising else ''}, "
                      f"disk {disk:.1f} GB: waiting", flush=True)
                time.sleep(90)
            yield j
    return guarded


def nproc_now():
    free, used, disk = RUN.machine()
    return 6 if free >= 40 else 2


# ------------------------------------------------------------------ histograms
def gpath(kn, t, g):
    return os.path.join(HIST, f"g_{kn}_{t}_{g:02d}.npy")


def spath(kn, t, s):
    return os.path.join(HIST, f"s_{kn}_{t}_{s}.npy")


def ppath(kn, t, K):
    return os.path.join(HIST, f"p_{kn}_{t}_{K}.npy")


def hist_job(arg):
    kn, t, g = arg
    path = gpath(kn, t, g)
    s = g // 4
    if os.path.exists(path) or (s > 0 and os.path.exists(spath(kn, t, s))):
        return str(arg), 0.0, L.rss_gb()
    t0 = time.time()
    cfg = RUN.G["cfg"]; ix = cfg[t]["idx"]; GLs = L.gls(t)
    A = float(NODES[kn])
    cnt = np.zeros((len(ix), L.NG), np.int32)
    k = g * GROUP
    while k < (g + 1) * GROUP:
        if A == 0.0 and k < 2048:
            V = np.load(P.sky_path(t, "D", k // 64))[:, ix].astype(np.float64); k += 64
        else:
            V = np.stack([R.node_sky_N(GLs, t, TM, A, kk)[0] for kk in range(k, k + 8)])[:, ix].astype(np.float64); k += 8
        bb = np.clip(np.floor((np.log(np.maximum(V, 1e-30)) - (L.X0 - L.DX / 2)) / L.DX).astype(np.int64), 0, L.NG - 1)
        flat = (np.arange(len(ix))[None, :] * L.NG + bb).ravel()
        cnt += np.bincount(flat, minlength=len(ix) * L.NG).reshape(len(ix), L.NG).astype(np.int32)
        if g == 0 and k in (1024, 2048) and not os.path.exists(ppath(kn, t, k)):
            np.save(ppath(kn, t, k), cnt.astype(np.uint16))
    tmp = path[:-4] + ".tmp.npy"
    np.save(tmp, cnt.astype(np.uint16)); os.replace(tmp, path)
    return str(arg), time.time() - t0, L.rss_gb()


def combine(s):
    """set s = sum of groups 4s..4s+3 (uint16); groups of sets 1-3 deleted after."""
    for kn in range(len(NODES)):
        for t in L.TAGS:
            if os.path.exists(spath(kn, t, s)):
                continue
            c = sum(np.load(gpath(kn, t, g)).astype(np.int64) for g in range(4 * s, 4 * s + 4))
            assert c.max() < 65536
            tmp = spath(kn, t, s)[:-4] + ".tmp.npy"
            np.save(tmp, c.astype(np.uint16)); os.replace(tmp, spath(kn, t, s))
            if s > 0:
                for g in range(4 * s, 4 * s + 4):
                    os.remove(gpath(kn, t, g))


def step_hist():
    os.makedirs(HIST, exist_ok=True)
    jobs = [(kn, t, g) for g in range(NGROUP) for t in ("V", "U") for kn in range(len(NODES))]
    done = {s: 0 for s in range(4)}
    for (kn, t, g) in jobs:
        s = g // 4
        if os.path.exists(spath(kn, t, s)) or os.path.exists(gpath(kn, t, g)):
            done[s] += 1
    np_ = nproc_now()
    RUN.guarded = guard_factory(np_)
    cpu, wall, peak = RUN.pool_run(hist_job, jobs[:1], 1)
    if peak > 1.5:
        raise SystemExit(f"first histogram job's peak resident {peak:.2f} GB exceeds 1.5 GB: stage not run")
    t0 = time.time(); cpu2 = 0.0
    with mp.get_context("fork").Pool(np_) as Pp:
        for i, (arg, dt, rss) in enumerate(Pp.imap_unordered(hist_job, RUN.guarded(jobs[1:]), chunksize=1)):
            cpu2 += dt; peak = max(peak, rss)
            if dt > 0:
                print(f"  {i + 2}/{len(jobs)} {arg}: {dt:.0f} s, peak resident {rss:.2f} GB (wall {time.time() - t0:.0f} s)", flush=True)
            if rss > 1.5:
                raise SystemExit(f"a histogram job reached {rss:.2f} GB resident (> 1.5): stopped")
            for s in range(4):
                if all(os.path.exists(gpath(kn, t, g)) or os.path.exists(spath(kn, t, s))
                       for kn in range(len(NODES)) for t in L.TAGS for g in range(4 * s, 4 * s + 4)):
                    combine(s)
    out(f"histograms: {len(jobs)} jobs of {GROUP} skies per node and sample, {np_} processes; cpu {cpu + cpu2:.0f} s, "
        f"wall {wall + time.time() - t0:.0f} s, peak resident {peak:.2f} GB")


# ------------------------------------------------------------------ tables
SPEC = {1024: ("p", 1024), 20480: ("p", 2048), 4096: ("g", [0]), 40961: ("g", [1]), 40962: ("g", [2]), 40963: ("g", [3]),
        8192: ("g", [0, 1]), 16384: ("s", [0]), 32768: ("s", [0, 1]), 65536: ("s", [0, 1, 2, 3]),
        163841: ("s", [1]), 163842: ("s", [2]), 163843: ("s", [3])}
NSK = {1024: 1024, 20480: 2048, 4096: 4096, 40961: 4096, 40962: 4096, 40963: 4096, 8192: 8192, 16384: 16384,
       32768: 32768, 65536: 65536, 163841: 16384, 163842: 16384, 163843: 16384}


def counts(tag, kn, t):
    kind, which = SPEC[tag]
    if kind == "p":
        return np.load(ppath(kn, t, which)).astype(np.int64)
    if kind == "g":
        return sum(np.load(gpath(kn, t, g)).astype(np.int64) for g in which)
    return sum(np.load(spath(kn, t, s)).astype(np.int64) for s in which)


def table_path(tag):
    return L.tab4(TM, "NA", tag)


def _node_child(tag, src, t, part):
    """one node and sample: DR4PG1's smooth_tables on the counts, written to a part file (n_t, NG, 3) float32."""
    c = counts(tag, src, t)
    d0, d1, d2 = P.smooth_tables(c, NSK[tag], L.Q.HK / L.DX)
    del c
    np.save(part, np.stack([d0, d1, d2], -1).astype(np.float32))
    return L.rss_gb()


def _assemble_child(parts, path, n, Kn):
    """interleave the part files into NA (n, NG, Kn, 3), 2,000 rows at a time, maps reopened per block."""
    from numpy.lib.format import open_memmap
    tmp = path[:-4] + ".tmp.npy"
    mm = open_memmap(tmp, mode="w+", dtype=np.float32, shape=(n, L.NG, Kn, 3)); del mm
    for (o, nt, files) in parts:
        for i0 in range(0, nt, 2000):
            i1 = min(nt, i0 + 2000)
            blk = np.stack([np.load(f, mmap_mode="r")[i0:i1] for f in files], 2)
            mm = np.load(tmp, mmap_mode="r+")
            mm[o + i0:o + i1] = blk
            mm.flush(); del mm, blk
    os.replace(tmp, path)
    return L.rss_gb()


def build(tag, swap=None):
    """NA for the tag's skies (DR4PG1's smooth_tables), built in a child process that writes one node and sample at a time
    and exits (bounded resident memory); swap = (i, j) exchanges two nodes (the mutation twin)."""
    path = table_path(tag) if swap is None else os.path.join(L.TAB4, f"{TM}_twin_NA.npy")
    if os.path.exists(path):
        return path
    os.makedirs(L.TAB4, exist_ok=True)
    cfg = RUN.G["cfg"]
    n = sum(len(cfg[t]["idx"]) for t in L.TAGS)
    Kn = len(NODES)
    rss = 0.0
    parts = []
    o = 0
    for t in L.TAGS:
        nt = len(cfg[t]["idx"]); files = []
        for kn in range(Kn):
            src = kn if swap is None else (swap[1] if kn == swap[0] else swap[0] if kn == swap[1] else kn)
            part = os.path.join(L.TAB4, f"part_{tag}_{t}_{kn}.npy")
            with mp.get_context("fork").Pool(1) as Pp:
                rss = max(rss, Pp.apply(_node_child, (tag, src, t, part)))
            files.append(part)
        parts.append((o, nt, files)); o += nt
    with mp.get_context("fork").Pool(1) as Pp:
        rss = max(rss, Pp.apply(_assemble_child, (parts, path, n, Kn)))
    for _, _, files in parts:
        for f in files:
            os.remove(f)
    print(f"  table {tag} built; child peak resident {rss:.2f} GB", flush=True)
    if rss > 1.5:
        raise SystemExit(f"table build reached {rss:.2f} GB resident (> 1.5): stopped")
    return path


def same(a, b):
    A, B = L.LazyMap(a), L.LazyMap(b)
    worst = 0.0
    for i0 in range(0, A.shape[0], 4000):
        worst = max(worst, float(np.max(np.abs(A[i0:i0 + 4000] - B[i0:i0 + 4000]))))
    return worst


def fit_tag(tag, fams=FAMS, k1=100, cfac=None, prefix="S1"):
    """bias fits on both families with the table of `tag` (2048 = DR4PG3's table through pg4_lib, as DR4PG4)."""
    fz = L.frozen()
    cfac = fz["cfac"] if cfac is None else cfac
    RUN.row_of(TM, fz["tau"], tag, cfac)           # masses in the parent
    ts = []
    for fam, _ in fams:
        ts += RUN.task(f"{prefix}_{fam}_K{tag}", "old", fam, TM, "LC", k1, fz["tau"], K=tag, cfac=cfac)
    np_ = nproc_now()
    RUN.guarded = guard_factory(np_)
    cpu, wall, peak = RUN.first_then_rest(ts, np_)
    res = {}
    for fam, truth in fams:
        d, _ = RUN.load([t for t in ts if t["name"] == f"{prefix}_{fam}_K{tag}"])
        res[fam] = dict(mean=float(np.mean(d["A"])), se=float(np.std(d["A"], ddof=1) / math.sqrt(len(d["A"]))),
                        sbar=float(np.mean(d["sA"])), truth=truth, n=len(d["A"]))
    return res, dict(cpu=cpu, wall=wall, peak=peak, nproc=np_)


def save_json(name, obj):
    fn = os.path.join(L.HERE, name)
    d = json.load(open(fn)) if os.path.exists(fn) else {}
    d.update(obj)
    json.dump(d, open(fn, "w"), indent=1, default=L.jdump)


def bias_of(res, fam, sbar2048):
    return (res[fam]["mean"] - res[fam]["truth"]) / sbar2048


def step_known():
    out("Known answer and mutation twin (mock skies only). " + L.HDR)
    p2048 = build(20480)
    w2 = same(p2048, R.tab(TM, "NA"))
    out(f"  2,048-sky table vs DR4PG3's TP6c NA: max |difference| {w2:.3g}")
    p4096 = build(4096)
    w4 = same(p4096, os.path.join(L.ROOT, "closure_2026_12_05", "DR4PG4_per_pair_gamma_with_faults_fixed", "work", "tables",
                                  "TP6c_K4096_NA.npy"))
    out(f"  4,096-sky table vs DR4PG4's TP6c_K4096_NA: max |difference| {w4:.3g}")
    build(1024)
    res = {}
    comp = {}
    for tag in (2048, 1024, 4096):
        r, c = fit_tag(tag)
        res[tag] = r; comp[f"known_{tag}"] = c
    ok = w2 == 0.0 and w4 == 0.0
    for fam, _ in FAMS:
        sb = res[2048][fam]["sbar"]
        for K in (1024, 2048, 4096):
            b = bias_of(res[K], fam, sb)
            match = round(b, 3) == PG4_REF[fam][K]
            ok &= match
            out(f"  {fam} K = {K:5d}: b {b:+.4f} sigma-bar (DR4PG4 {PG4_REF[fam][K]:+.3f}): {'reproduced' if match else 'DIFFERENT'}")
    # mutation twin: nodes A = 0.75 (index 2) and A = 1.5 (index 3) swapped in the 4,096 table
    tw = build(4096, swap=(2, 3))
    wt = same(tw, p4096)
    import shutil
    shutil.move(tw, L.tab4(TM, "NA", 49999))
    r, c = fit_tag(49999, fams=(FAMS[0],), k1=10)
    ref = np.mean(RUN.load(RUN.task(f"S1_P_TP6c_K4096", "old", "P_TP6c", TM, "LC", 100, L.frozen()["tau"], K=4096,
                                    cfac=L.frozen()["cfac"])[:1])[0]["A"])
    dA = abs(r["P_TP6c"]["mean"] - ref)
    twin_fails = wt > 0 and dA > 1e-6
    out(f"  mutation twin (nodes 0.75 and 1.5 swapped): table differs by {wt:.3g}; mean A on P_TP6c 0-9 moves by {dA:.3g}: "
        f"{'FAILS the known answer, as it must' if twin_fails else 'DID NOT FAIL'}")
    os.remove(L.tab4(TM, "NA", 49999))
    ok &= twin_fails
    out(f"KNOWN ANSWER: {'PASS' if ok else 'FAIL'}")
    os.remove(L.tab4(TM, "NA", 20480))
    os.remove(table_path(1024))
    save_json("pg5_stage1.json", {"known": dict(pass_=bool(ok), w2048=w2, w4096=w4, twin_dtable=wt, twin_dA=dA,
                                              fits={str(k): v for k, v in res.items()}), "compute_known": comp})
    if not ok:
        raise SystemExit("known answer failed: stage 1 stops")


def step_known_c1():
    """D3: the known answer as DR4PG4 ran its stage B (c = 1): sky-by-sky equality with DR4PG4's fit files and its biases."""
    out("Known answer at c = 1 (DEPARTURES.md D3; mock skies only). " + L.HDR)
    import glob
    build(1024)
    pg4 = os.path.join(L.ROOT, "closure_2026_12_05", "DR4PG4_per_pair_gamma_with_faults_fixed", "work", "fits")
    res = {}; ok = True; comp = {}
    for tag in (2048, 1024, 4096):
        r, c = fit_tag(tag, cfac=1.0, prefix="S1c1")
        res[tag] = r; comp[str(tag)] = c
        for fam, _ in FAMS:
            mine = np.concatenate([np.load(f)["A"] for f in sorted(glob.glob(os.path.join(RUN.FITS, f"S1c1_{fam}_K{tag}_*.npz")))])
            theirs = np.concatenate([np.load(f)["A"] for f in sorted(glob.glob(os.path.join(pg4, f"B_{fam}_K{tag}_*.npz")))])
            dmax = float(np.max(np.abs(mine - theirs)))
            ok &= dmax == 0.0
            out(f"  c = 1, {fam} K = {tag}: max |A(DR4PG5) - A(DR4PG4)| over 100 skies = {dmax:.3g}")
    for fam, _ in FAMS:
        sb = res[2048][fam]["sbar"]
        for K in (1024, 2048, 4096):
            b = bias_of(res[K], fam, sb)
            m = round(b, 3) == PG4_REF[fam][K]
            ok &= m
            out(f"  c = 1, {fam} K = {K:5d}: b {b:+.4f} (DR4PG4 {PG4_REF[fam][K]:+.3f}): {'reproduced' if m else 'DIFFERENT'}")
    out(f"KNOWN ANSWER (c = 1, D3): {'PASS' if ok else 'FAIL'}")
    os.remove(table_path(1024))
    save_json("pg5_stage1.json", {"known_c1": dict(pass_=bool(ok), fits={str(k): v for k, v in res.items()}), "compute_known_c1": comp})
    if not ok:
        raise SystemExit("known answer (c = 1) failed: stage 1 stops")


def step_ladder(tags):
    allres = json.load(open(os.path.join(L.HERE, "pg5_stage1.json")))
    comp = allres.get("compute_ladder", {})
    fits = allres.get("fits", {})
    for tag in tags:
        if str(tag) in fits:
            continue
        t0 = time.time()
        build(tag)
        tb = time.time() - t0
        r, c = fit_tag(tag)
        c["build_wall"] = tb
        fits[str(tag)] = r; comp[str(tag)] = c
        out(f"  K tag {tag}: " + "; ".join(f"{fam} mean A {r[fam]['mean']:+.4f}" for fam, _ in FAMS) +
            f" (build {tb:.0f} s, fits cpu {c['cpu']:.0f} s, wall {c['wall']:.0f} s, peak {c['peak']:.2f} GB, {c['nproc']} proc)")
        if tag not in (4096,):
            os.remove(table_path(tag))
        save_json("pg5_stage1.json", {"fits": fits, "compute_ladder": comp})


def report():
    d = json.load(open(os.path.join(L.HERE, "pg5_stage1.json")))
    known = d["known"]["fits"]
    fits = d["fits"]
    out("")
    out("== Stage 1: TP6c planted-sky bias b(K) in units of the 2,048-sky sigma-bar (DR4PG4's unit) ==")
    words = {}
    tabout = {}
    for fam, truth in FAMS:
        sb = known["2048"][fam]["sbar"]
        bK = {1024: bias_of(known["1024"], fam, sb), 2048: bias_of(known["2048"], fam, sb), 4096: bias_of(known["4096"], fam, sb)}
        for tag in (8192, 16384, 32768, 65536):
            if str(tag) in fits:
                bK[tag] = bias_of(fits[str(tag)], fam, sb)
        blk4 = [bK[4096]] + [bias_of(fits[str(t)], fam, sb) for t in (40961, 40962, 40963) if str(t) in fits]
        s4096 = float(np.std(blk4, ddof=1)) if len(blk4) >= 2 else float("nan")
        blk16 = [bK.get(16384)] + [bias_of(fits[str(t)], fam, sb) for t in (163841, 163842, 163843) if str(t) in fits]
        blk16 = [b for b in blk16 if b is not None]
        s16m = float(np.std(blk16, ddof=1)) if len(blk16) >= 4 else None
        s16p = s4096 * math.sqrt(4096 / 16384)
        scaling = None
        if s16m is not None:
            scaling = 0.5 <= s16m / s16p <= 2.0

        def s(K):
            if s16m is not None and not scaling and K >= 16384:
                return s16m * math.sqrt(16384 / K)
            return s4096 * math.sqrt(4096 / K)
        Ks = sorted(bK)
        kmax = max(k for k in Ks if k >= 4096)
        se_sky = (known["2048"][fam]["se"]) / sb
        for K in Ks:
            out(f"  {fam:9s} K = {K:6d}: b {bK[K]:+.4f}, block scatter s(K) {s(K):.4f}  (sampling error of the mean over the "
                f"100 planted skies, common to every K: {se_sky:.3f})")
        out(f"  {fam:9s} disjoint 4,096 blocks: {', '.join(f'{b:+.4f}' for b in blk4)} -> s(4,096) {s4096:.4f}"
            + (f"; disjoint 16,384 blocks: {', '.join(f'{b:+.4f}' for b in blk16)} -> measured {s16m:.4f} vs scaled "
               f"{s16p:.4f} ({'scaling stands' if scaling else 'scaling does NOT stand; measured used'})" if s16m is not None else ""))
        # fits of the three forms
        x = np.array(Ks, float); y = np.array([bK[k] for k in Ks]); w = np.array([1 / s(k) ** 2 for k in Ks])
        forms = {}
        for name, f_ in (("b_inf + c/K", lambda K: 1 / K), ("b_inf + c/sqrt(K)", lambda K: 1 / np.sqrt(K))):
            X = np.stack([np.ones_like(x), f_(x)], 1)
            W = np.sqrt(w)
            coef = np.linalg.lstsq(X * W[:, None], y * W, rcond=None)[0]
            res = y - X @ coef
            forms[name] = dict(b_inf=float(coef[0]), c=float(coef[1]), rms=float(np.sqrt(np.mean(res ** 2))),
                               chi2=float(np.sum(w * res ** 2)))
        if np.all(y > 0):
            X = np.stack([np.ones_like(x), np.log(x)], 1)
            W = np.sqrt(w * y ** 2)            # weights for log y: sigma(log y) = s / y
            coef = np.linalg.lstsq(X * W[:, None], np.log(y) * W, rcond=None)[0]
            pred = np.exp(X @ coef); res = y - pred
            forms["a K^-p"] = dict(a=float(np.exp(coef[0])), p=float(-coef[1]), rms=float(np.sqrt(np.mean(res ** 2))),
                                   chi2=float(np.sum(w * res ** 2)))
        else:
            forms["a K^-p"] = dict(note="not fitted: b changes sign")
        for name, v in forms.items():
            out(f"  {fam:9s} fit {name:18s}: " + ", ".join(f"{k} {vv:+.4g}" if isinstance(vv, float) else f"{k} {vv}" for k, vv in v.items()))
        # word
        b_last = bK[kmax]
        if abs(b_last) <= 0.1 + s(kmax):
            wd = "FALLS THROUGH THE MARK"
        else:
            k2, k1_ = kmax // 2, kmax // 4
            lv = (k1_ in bK and k2 in bK and abs(bK[k1_] - bK[k2]) < s(k1_) and abs(bK[k2] - b_last) < s(k2))
            if lv:
                wd = "LEVELS OFF"
            elif k2 in bK and abs(bK[k2]) - abs(b_last) >= s(k2):
                wd = "STILL FALLING, MARK NOT REACHED"
            else:
                wd = "NO WORD"
        words[fam] = wd
        tabout[fam] = dict(b={str(k): v for k, v in bK.items()}, s={str(k): s(k) for k in Ks}, s4096=s4096, s16_measured=s16m,
                           s16_scaled=s16p, scaling_stands=scaling, blocks4096=blk4, blocks16384=blk16, forms=forms, word=wd,
                           kmax=kmax, se_sky=se_sky)
        out(f"  {fam:9s} WORD (largest K {kmax:,d}): {wd}")
    w = list(words.values())
    if all(x == "FALLS THROUGH THE MARK" for x in w):
        sw = "FALLS THROUGH THE MARK"
    elif "LEVELS OFF" in w:
        sw = "LEVELS OFF"
    elif "STILL FALLING, MARK NOT REACHED" in w:
        sw = "STILL FALLING, MARK NOT REACHED"
    else:
        sw = "NO WORD"
    out(f"STAGE 1 WORD: {sw}")
    save_json("pg5_stage1.json", {"report": tabout, "stage_word": sw, "words": words})


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--step", required=True); ap.add_argument("--tags", default="")
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, RUN._term)
    os.makedirs(RUN.FITS, exist_ok=True)
    cfg = L.light_cfg()
    RUN.G["cfg"] = cfg; RUN.G["base"] = Q.Row(cfg)
    t0 = time.time()
    if a.step == "hist":
        step_hist()
    elif a.step == "known":
        step_known()
    elif a.step == "known_c1":
        step_known_c1()
    elif a.step == "ladder":
        step_ladder([int(x) for x in a.tags.split(",")])
    elif a.step == "report":
        report()
    out(f"[{a.step}] wall {time.time() - t0:.0f} s. " + L.HDR)
    open(os.path.join(L.HERE, f"pg5_stage1_{a.step}.out"), "a").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
