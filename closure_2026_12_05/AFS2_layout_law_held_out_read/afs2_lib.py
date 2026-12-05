#!/usr/bin/env python3
"""AFS2 library: the incumbent check (section 4), the held-out statistics (section 3), the known answers (section 6).
A formula that holds out is a description of these data, not a theory and not a replacement of rules 5 and 6.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import contextlib, csv, io, json, math
import numpy as np
from afs2_common import *
POWERED = ("SPARC", "LT", "DSPH", "HUD"); NOPOWER = ("XCOP", "KIDS", "ELL")
def heldout(foot):
    p = os.path.join(AFS1, "work", "heldout", f"heldout_{foot}.npz")
    assert sha(p) == json.load(open(os.path.join(AFS1, "data_manifest.json")))[f"heldout_sha256_{foot}"]
    return dict(np.load(p, allow_pickle=True))
def allrows(foot):
    a = load(foot, (0, 1)); h = heldout(foot); return {k: np.concatenate([a[k], h[k]]) for k in a}

# ---------------- section 4: the incumbent check
def x1_iso(foot):
    out = {}
    for t in csv.DictReader(open(os.path.join(REPO, "rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv"))):
        if t["footing"] == foot:
            try: out[t["name"]] = float(t["Delta[iso AQUAL L*0]"])
            except ValueError: pass
    return out
_PD1 = {}
def pd1_sh(foot, gbar, Mb):
    """PD1's kids() per point (closure_2026_11_09/PD1_phantom_is_dust/pd1.py executed read-only up to its run block)."""
    if "ns" not in _PD1:
        p = os.path.join(REPO, "closure_2026_11_09/PD1_phantom_is_dust/pd1.py"); src = open(p).read(); a = sys.argv; sys.argv = [p]
        ns = {"__file__": p, "__name__": "pd1_lib"}
        try:
            with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index("# ---------------- run")], p, "exec"), ns)
        finally: sys.argv = a
        _PD1["ns"] = ns
    ns = _PD1["ns"]
    if foot not in _PD1:
        with contextlib.redirect_stdout(io.StringIO()): _PD1[foot] = ns["share_table"](ns["footing_bg"](foot), ns["A0"][foot], 0.0)
    T = _PD1[foot]; a0 = ns["A0"][foot]; G_ = ns["G"]; MS_ = ns["MS"]; out = []
    for gb, M in zip(np.atleast_1d(gbar), np.atleast_1d(Mb)):
        R = math.sqrt(G_ * M / gb); rt, rms, left = ns["halo_of"](T, M / MS_, True)
        Mt = M + ns["Mph"](min(R, rt), M, a0) + ns["m_left"](R, left, rms); out.append(math.log10(G_ * Mt / R ** 2 / float(ns["glaw"](gb, a0))))
    return np.array(out), ns
def incumbent_check(foot):
    """Returns (report, inc_used array over allrows order, decisions per class)."""
    d = allrows(foot); a0 = A0[foot]; cls = np.array([CLASSES[i] for i in d["cls"]]); rep = {}; inc = d["inc"].copy()
    K = json.load(open(os.path.join(AFS1, "gatecard_known.json")))[foot]
    a = K["G10"]["sub"]["G10a"]["full"]["rms"]; rep["SPARC"] = dict(record=dict(canonical=0.054087, alt=0.053718)[foot], afs1=a, reproduced=abs(a - dict(canonical=0.054087, alt=0.053718)[foot]) < 2e-4,
        note="AFS1's loss uses the law at fixed Upsilon 0.5 / 0.7; the record's form-B G10a 0.0563 / 0.0558 adds QX8's exact-field correction and a per-galaxy Upsilon fit")
    m = cls == "LT"; E = np.log10(d["gobs"][m] / inc[m]); rec = dict(canonical=-0.02515, alt=-0.06403)[foot]
    rep["LT"] = dict(record=rec, afs1=float(np.median(E)), n=int(m.sum()), reproduced=abs(np.median(E) - rec) <= 0.03, note="record: RQ3 A9 on 26 oh2015 galaxies; AFS1: SL1's 20")
    m = cls == "DSPH"; X = x1_iso(foot); names = d["sys"][m]; r_afs = np.log10(d["gobs"][m] / inc[m]); r_rec = np.array([X.get(n, np.nan) for n in names])
    ok = np.isfinite(r_rec); diff = r_afs[ok] - r_rec[ok]
    rep["DSPH"] = dict(median_abs_diff=float(np.median(np.abs(diff))), mean_diff=float(np.mean(diff)), n=int(ok.sum()), reproduced=bool(np.median(np.abs(diff)) <= 0.03), note="record: X1 Delta[iso AQUAL L*0] (EFR1's R0, form B as deposited)")
    if not rep["DSPH"]["reproduced"]:
        idx = np.nonzero(m)[0]
        for j, n in zip(idx, names):
            if n in X: inc[j] = d["gobs"][j] / 10 ** X[n]
        rep["DSPH"]["replaced_by"] = "X1 Delta[iso AQUAL L*0] per system"
    m = cls == "KIDS"; sh = np.log10(inc[m] / law(d["gN"][m], a0)); rec = dict(canonical=-0.133, alt=-0.150)[foot]
    rep["KIDS"] = dict(record_mean_sh=rec, record_worst=dict(canonical=-0.635, alt=-0.675)[foot], afs1_mean_sh=float(sh.mean()), afs1_worst=float(sh.min()), n=int(m.sum()), reproduced=abs(sh.mean() - rec) <= 0.03, note="AFS1: KRR1 M3_formB at z = 0 (D3); record: PD1 P2 share table at z = 0")
    if not rep["KIDS"]["reproduced"]:
        try:
            s2, ns = pd1_sh(foot, d["gN"][m], d["Msys"][m]); LE = ns["LE"]
            sref, _ = pd1_sh(foot, np.array([p["gbar"] for p in LE]), np.array([p["Mb"] for p in LE]))
            rep["KIDS"].update(pd1_mean_sh_on_its_59=float(sref.mean()), pd1_worst_on_its_59=float(sref.min()), pd1_mean_sh_on_afs1_rows=float(s2.mean()))
            if abs(sref.mean() - rec) <= 0.003:
                inc[np.nonzero(m)[0]] = law(d["gN"][m], a0) * 10 ** s2; rep["KIDS"]["replaced_by"] = "PD1 kids() per point (its z = 0 share table), reproduces the record"
            else: rep["KIDS"]["excluded"] = True
        except Exception as e: rep["KIDS"]["excluded"] = True; rep["KIDS"]["error"] = f"{type(e).__name__}: {e}"
    h = K["G10"]["sub"]["G10c"]["full"]; rep["HUD"] = dict(record=dict(canonical=-0.647, alt=-0.686)[foot], afs1=h["HUD_median"], reproduced=abs(h["HUD_median"] - dict(canonical=-0.647, alt=-0.686)[foot]) < 0.01)
    m = cls == "XCOP"; r = np.log10(d["gobs"][m] / inc[m]); rec = dict(canonical=0.0185, alt=0.0096)[foot]
    rep["XCOP"] = dict(record=rec, afs1=float(r.mean()), n=int(m.sum()), reproduced=abs(r.mean() - rec) <= 0.03, note="record: RB1 KA-1 on RB1's / PD1's X-COP points; AFS1: BF1's x = 0.1-0.7 R500 points")
    if not rep["XCOP"]["reproduced"]: rep["XCOP"]["excluded"] = True
    e = K["G10"]["sub"]["G10d"]["full"]["D"]; rep["ELL"] = dict(record=dict(canonical=0.210, alt=0.189)[foot], afs1=e, reproduced=abs(e - dict(canonical=0.210, alt=0.189)[foot]) < 0.005)
    return rep, d, inc

# ---------------- section 3: statistics on a held-out set
def sys_index(h, classes):
    keep = np.isin(np.array([CLASSES[i] for i in h["cls"]]), classes)
    keys = np.array([f"{CLASSES[c]}|{s}" for c, s in zip(h["cls"], h["sys"])]); return keep, keys
def leaves_from(h, Msys, ge, foot): return leaves(h["gN"], h["r"], Msys, ge, A0[foot], foot)
def class_loss_sys(res2, cls, keys, sel_sys=None):
    """Class-equal loss from squared residuals; optional resampled systems per class."""
    out = []
    for c in np.unique(cls):
        if sel_sys is None: m = cls == c; out.append(res2[m].mean())
        else:
            ss = 0.0; nn = 0
            for k in sel_sys[c]: m = keys == k; ss += res2[m].sum(); nn += m.sum()
            out.append(ss / nn)
    return float(np.mean(out))
def test(Efun, comp_logratio, h, foot, classes=POWERED, nboot=4000, nperm=2000, target_t=None):
    """Efun(L) -> E; comp_logratio: log10(g_comp/g_law) per point. Returns the frozen statistics."""
    keep, keys = sys_index(h, classes); H = {k: (v[keep] if getattr(v, "shape", ()) and len(v) == len(keep) else v) for k, v in h.items()}; keys = keys[keep]
    cls = H["cls"]; t = (np.log10(H["gobs"] / law(H["gN"], A0[foot])) if target_t is None else target_t[keep]); comp = comp_logratio[keep]
    E = Efun({k: H[k] for k in LEAVES}); rc2 = (t - E) ** 2; rk2 = (t - comp) ** 2
    Lc, Lk = class_loss_sys(rc2, cls, keys), class_loss_sys(rk2, cls, keys)
    per = {CLASSES[c]: dict(cand=float(rc2[cls == c].mean()), comp=float(rk2[cls == c].mean()), n_sys=len(set(keys[cls == c])), sep_rms=float(np.sqrt(np.mean((E - comp)[cls == c] ** 2)))) for c in np.unique(cls)}
    # system tables for the bootstrap
    S = {}
    for c in np.unique(cls):
        ks = sorted(set(keys[cls == c])); S[c] = [(rc2[keys == k].sum(), rk2[keys == k].sum(), (keys == k).sum()) for k in ks]
    r = np.random.default_rng(20261207); D = []
    for _ in range(nboot):
        lc, lk = [], []
        for c, rows in S.items():
            i = r.integers(0, len(rows), len(rows)); a = np.array(rows)[i]; lc.append(a[:, 0].sum() / a[:, 2].sum()); lk.append(a[:, 1].sum() / a[:, 2].sum())
        D.append(np.mean(lc) - np.mean(lk))
    D = np.array(D)
    # permutation of system-level inputs (M_sys, g_e)
    uk = np.array(sorted(set(keys))); first = {k: np.nonzero(keys == k)[0][0] for k in uk}; Ms = np.array([H["Msys"][first[k]] for k in uk]); ge = np.array([H["ge"][first[k]] for k in uk])
    ucls = np.array([H["cls"][first[k]] for k in uk]); pos = {k: i for i, k in enumerate(uk)}; pt = np.array([pos[k] for k in keys])
    Greal = Lk - Lc; perm = {}
    for mode in ("W", "X"):
        rr = np.random.default_rng(20261208); G = []
        for _ in range(nperm):
            p = np.arange(len(uk))
            if mode == "W":
                for c in np.unique(ucls): ii = np.nonzero(ucls == c)[0]; p[ii] = ii[rr.permutation(len(ii))]
            else: p = rr.permutation(len(uk))
            L = leaves_from(H, Ms[p][pt], ge[p][pt], foot); Ep = Efun(L); G.append(Lk - class_loss_sys((t - Ep) ** 2, cls, keys))
        G = np.array(G); perm[mode] = dict(q975=float(np.quantile(G, 0.975)), median=float(np.median(G)), PASS=bool(Greal > np.quantile(G, 0.975)))
    sep_none = all(v["sep_rms"] < 0.02 for v in per.values())
    return dict(L_cand=Lc, L_comp=Lk, D=Lc - Lk, boot_q025=float(np.quantile(D, 0.025)), boot_q975=float(np.quantile(D, 0.975)), BOOT_PASS=bool(np.quantile(D, 0.975) < 0),
                G_real=Greal, perm=perm, PERM_PASS=bool(perm["W"]["PASS"] and perm["X"]["PASS"]), NO_POWER=sep_none, per_class=per)
