"""FMX1 run (FROZEN_CRITERIA.md).  Usage: python3 -I -B fmx1_run.py <unit|k2|k2b|k1|k0|huds|grade> [MUTATE]
FM5 env selects the version (v5a / v5b / v5c).  Heavy steps checkpoint one JSON line per galaxy / mock in
fmx1_<step>_<version>.jsonl and exit cleanly on SIGTERM; a rerun skips what is done.  No network.
Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, csv, math, io, contextlib, signal, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import fm5, mock5
fm = fm5.fm
RHC1 = fm5.RHC1; REPO = fm5.REPO
with contextlib.redirect_stdout(io.StringIO()):
    sys.path.insert(0, RHC1); import rhc1_run as RR                         # RAW10 baryons, targets, prep_lt, lcdm (read-only)
VER = fm5.VERSION
MUT = "MUTATE" in sys.argv
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

STOP = False
def _term(*_):
    global STOP; STOP = True
signal.signal(signal.SIGTERM, _term)

def J(x):
    if isinstance(x, dict): return {k: J(v) for k, v in x.items() if k not in ("header", "data", "mask", "region")}
    if isinstance(x, (list, tuple)): return [J(v) for v in x]
    if isinstance(x, np.ndarray): return x.tolist()
    if isinstance(x, (np.floating, np.integer, np.bool_)): return x.item()
    return x

def ckpt(step):
    p = os.path.join(HERE, f"fmx1_{step}_{VER}.jsonl"); done = {}
    if os.path.exists(p):
        for line in open(p):
            try: r = json.loads(line); done[r["key"]] = r
            except Exception: pass
    return p, done

def run_pool(step, jobs, fn, nproc):
    path, done = ckpt(step); todo = [j for j in jobs if j[0] not in done]
    P(f"{step}: {len(done)} done, {len(todo)} to run ({VER})")
    if todo:
        with Pool(nproc, initializer=signal.signal, initargs=(signal.SIGTERM, signal.SIG_DFL)) as pool, open(path, "a") as fh:
            for r in pool.imap_unordered(fn, todo):
                fh.write(json.dumps(J(r)) + "\n"); fh.flush(); done[r["key"]] = r
                if STOP: P("SIGTERM: checkpointed, exiting"); pool.terminate(); sys.exit(0)
    return [done[j[0]] for j in jobs]

def summarize(F, an, q):
    k = F["mode"]; m = F["fits"][k]
    return dict(i_med=an["i_med"], i_lo=an["i_lo"], i_hi=an["i_hi"], i_mode=an["i_mode"], sigma=m["sigma"], pa=m["pa"],
                vnodes_kpc=F["vnodes_kpc"], Vc_med=an["Vc_med"], Vc_lo=an["Vc_lo"], Vc_hi=an["Vc_hi"], beam_kpc=F["beam_kpc"],
                R_last=float(F["vnodes_kpc"][-1]), flux_ratio=m["model_flux"] / max(F["mask_flux"], 1e-12),
                Delta={f: an[f] for f in fm.A0}, DeltaN=an["DeltaN"], quality=q, chi2=F["chi2"], w=F["w"], i_grid=F["i_grid"],
                Delta_grid={f: [r["Delta"][f] for r in an["rows"]] for f in fm.A0},
                gN_mode=an["rows"][k]["gN"], go_mode=an["rows"][k]["go"], sel=an["rows"][k]["sel"],
                Mgas_mode=float(fm.HE * np.sum(m["sig_hi"] * fm._ring_area_pix(F["snodes_pix"])) * (F["kpp"] * 1e3) ** 2))

# ------------------------------------------------------------------------------------------------ K-unit
def unit():
    R = np.linspace(0.5, 4.0, 8) * 2.0; Rp = np.linspace(0, 40, 2000); S = 1e9 / (2 * np.pi * (2.0e3) ** 2) * np.exp(-Rp / 2.0)
    a = fm.disc_gN(R, Rp, S); b = fm.expdisc_gN(R, 1e9, 2.0); e = float(np.max(np.abs(a / b - 1)))
    P(f"K-unit: max |disc_gN / expdisc_gN - 1| at 0.5-4 R_d = {e:.4f} -> {'PASS' if e <= 0.01 else 'FAIL'}")
    return dict(pass_=e <= 0.01, maxerr=e)

# ------------------------------------------------------------------------------------------------ K2
def prep(c, D, Rlast_kpc, frac):
    from scipy import fft as sfft
    T = Rlast_kpc / (D * 1e3) * 206265.0 / frac; bmaj, bmin, bpa = c["beam"]; pix = c["pix"]
    k = math.sqrt(max(T * T - bmaj * bmaj, 1.0)); sig = k / 2.3548 / pix
    d = c["data"]; nv, ny, nx = d.shape
    fy = np.fft.fftfreq(ny)[:, None]; fx = np.fft.rfftfreq(nx)[None, :]
    Kf = np.exp(-2 * (np.pi * sig) ** 2 * (fy ** 2 + fx ** 2))
    nb = (math.sqrt(k * k + bmaj * bmaj), math.sqrt(k * k + bmin * bmin), bpa); scale = (nb[0] * nb[1]) / (bmaj * bmin)
    out = np.empty_like(d)
    for j in range(nv): out[j] = sfft.irfft2(sfft.rfft2(d[j]) * Kf, s=(ny, nx)) * scale
    f = max(int(round(T / 5.0 / pix)), 1); m = 1
    while m * c["dv"] < 3.0: m += 1
    ny2, nx2, nv2 = ny // f, nx // f, nv // m
    out = out[:nv2 * m, :ny2 * f, :nx2 * f].reshape(nv2, m, ny2, f, nx2, f).mean(axis=(1, 3, 5))
    v = c["v"][:nv2 * m].reshape(nv2, m).mean(1)
    return dict(data=out, v=v, dv=float(abs(v[1] - v[0])), pix=pix * f, beam=nb, header=c["header"])

def _sparc():
    with contextlib.redirect_stdout(io.StringIO()):
        sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search")); import law2_core as C
    return C.LC["DATA"], C.LC["SP"]

def _k2_one(job):
    key, nm, path, frac = job
    fm.WORKERS = 1
    DATA, SP = _sparc(); s = SP[nm]; D = s["D"]
    a = np.loadtxt(os.path.join(DATA, "sparc_data", nm + "_rotmod.dat"), comments="#")
    c = prep(fm.load_cube(path), D, float(a[-1, 0]), frac)
    Ms = 0.5 * s["L36"] * 1e9; Rd = max(s["Reff"], 0.05) / 1.678
    t0 = time.time(); F = fm5.fit(c, D); an = fm5.analyse(F, Ms, Rd); q = fm5.quality(F)
    R = F["vnodes_kpc"]; inside = a[:, 0] <= R[-1]
    lr = np.log10(np.interp(a[inside, 0], R, an["Vc_med"]) / a[inside, 1])
    # information: V at SPARC's own inclination (grid point nearest)
    kk = int(np.argmin(np.abs(F["i_grid"] - s["inc"]))); Vs = an["rows"][kk]["Vc"]
    lrs = np.log10(np.interp(a[inside, 0], R, Vs) / a[inside, 1])
    return dict(key=key, name=nm, frac=frac, D=D, inc_sparc=s["inc"], abs_lr=np.abs(lr), med_abs=float(np.median(np.abs(lr))),
                med_signed=float(np.median(lr)), med_abs_at_sparc_i=float(np.median(np.abs(lrs))), n=int(inside.sum()),
                secs=time.time() - t0, beam=c["beam"][0], **summarize(F, an, q))

K2T = [("DDO154", "raw/lt/DDO154_NA_ICL001.FITS"), ("DDO168", "raw/lt/DDO168_NA_ICL001.FITS"), ("UGC05918", "raw/lt/DDO87_NA_ICL001.FITS")]
def k2(frac, tag):
    jobs = [(f"{nm}_{frac}", nm, os.path.join(RHC1, p), frac) for nm, p in K2T]
    res = run_pool(tag, jobs, _k2_one, 3); allr = []
    for r in res:
        allr += list(r["abs_lr"])
        P(f"{tag} {r['name']:9s} beam {r['beam']:.1f}\": i {r['i_med']:.1f} [{r['i_lo']:.1f}, {r['i_hi']:.1f}] (mode {r['i_mode']:.0f}; SPARC {r['inc_sparc']:.0f}), "
          f"sigma {r['sigma']:.1f}, {len(r['vnodes_kpc'])} V nodes, n {r['n']}, median |log V/V_SPARC| {r['med_abs']:.3f} (signed {r['med_signed']:+.3f}; "
          f"at SPARC's i {r['med_abs_at_sparc_i']:.3f}); quality {r['quality'] or 'ok'}; {r['secs']:.0f} s")
    med = float(np.median(allr)); ok = len(res) >= 3 and med <= 0.05 and all(r["med_abs"] <= 0.10 for r in res)
    P(f"{tag}: median |log ratio| {med:.3f}, worst galaxy {max(r['med_abs'] for r in res):.3f} -> {'PASS' if ok else 'FAIL'}")
    return dict(pass_=ok, median_abs=med, rows=res)

# ------------------------------------------------------------------------------------------------ Gault set-ups
def gault_targets():
    return [t for t in RR.targets() if t["kind"] == "hud"]

def baryons(t, D):
    nm = t["name"]
    if nm.replace(" ", "_") in RR.R10M and RR.R10M[nm.replace(" ", "_")]["img"].get("ok"): return RR.raw10_baryons(nm, D)
    return dict(Mst=float(t["Mst"]), Rd=float(t["Rd"]), gr=float("nan"), Mgas_raw10=float("nan"), ah_kpc=1.678 * float(t["Rd"]))

def dist(t): return float(RR.R10[t["name"]]["D"]) if t["name"] in RR.R10 else float(t["D_Mpc"])

def setups():
    """Per Gault cube: set-up for the mocks from its header, rms, mask extent and masked flux (no fit)."""
    p = os.path.join(HERE, "fmx1_setups.json")
    if os.path.exists(p): return json.load(open(p))
    out = []
    for t in gault_targets():
        c = fm.load_cube(os.path.join(RHC1, t["cube"])); D = dist(t); S = fm5.setup(c)
        bm = c["beam"][0] / c["pix"]; foot = S["mask"].any(0); yy, xx = np.nonzero(foot); pr = math.radians(S["pa0"])
        xm = -(xx - S["xc"]) * math.sin(pr) + (yy - S["yc"]) * math.cos(pr)
        r98 = float(np.percentile(np.abs(xm), 98)); rhi_pix = math.sqrt(max(r98 ** 2 - (bm / 2) ** 2, (bm / 2) ** 2))
        kpp = c["pix"] / 206265.0 * D * 1e3; b = baryons(t, D)
        out.append(dict(name=t["name"], cube=t["cube"], D=D, Mst=b["Mst"], Rd=b["Rd"], R_HI=rhi_pix * kpp,
                        MHI=S["mask_flux"] * 2.356e5 * D * D, rms=S["rms"], vsys=float(np.median(c["v"])), r98_kpc=r98 * kpp))
    json.dump(out, open(p, "w"), indent=1); return out

def snr_table():
    """D3: per Gault cube, peak / rms inside the v5b detection mask (rms = std of 80 line-free channels, central box)."""
    p = os.path.join(HERE, "fmx1_snr.json")
    if os.path.exists(p): return json.load(open(p))
    out = {}
    for s in setups():
        c = fm.load_cube(os.path.join(RHC1, s["cube"])); d = c["data"]; nv = d.shape[0]
        sd = float(d[list(range(40)) + list(range(nv - 40, nv)), 32:96, 32:96].std()); m = fm5.make_mask_b(c, fm.robust_rms(d))
        out[s["name"]] = float(np.where(m, d, 0).max() / sd)
    json.dump(out, open(p, "w"), indent=1); return out

def _mock_one(job):
    key, s, j, dlt = job[:4]; snr = job[4] if len(job) > 4 else None
    fm.WORKERS = 1
    tpl = fm.load_cube(os.path.join(RHC1, s["cube"])); rng = np.random.default_rng(20261210 + j)
    ci = rng.uniform(math.cos(math.radians(80)), math.cos(math.radians(20))); inc = math.degrees(math.acos(ci))
    pa = rng.uniform(0, 360); z0 = rng.uniform(0.1, 0.5); Rt = s["R_HI"]; Rg = Rt / 3.0
    c = mock5.make_mock(rng, tpl, s["D"], s["Mst"], s["Rd"], s["MHI"], Rg, Rt, inc, pa, 8.0, z0, s["vsys"], s["rms"], dlt=dlt, snr=snr)
    t0 = time.time(); F = fm5.fit(c, s["D"]); an = fm5.analyse(F, s["Mst"], s["Rd"]); q = fm5.quality(F)
    anM = fm5.analyse(F, s["Mst"], s["Rd"], {f: 10 * a for f, a in fm.A0.items()})
    sm = summarize(F, an, q)
    return dict(key=key, j=j, template=s["name"], dlt=dlt, snr_matched=snr is not None, rms_used=c["rms_used"], rms_tpl=s["rms"], inc_true=inc, z0=z0, Rt=Rt, in68=bool(sm["i_lo"] <= inc <= sm["i_hi"]),
                Delta_true=dlt, Delta_rec=an["canonical"]["med"], Delta_rec_alt=an["alt"]["med"], Delta_rec_MUT=anM["canonical"]["med"],
                secs=time.time() - t0, **{k: v for k, v in sm.items() if k in ("i_med", "i_lo", "i_hi", "i_mode", "sigma", "R_last", "flux_ratio", "quality", "beam_kpc", "Vc_med", "vnodes_kpc")})

def k1():
    S = setups()
    for s in S: P(f"set-up {s['name']:11s} D {s['D']:.1f} R_HI {s['R_HI']:.1f} kpc (mask r98 {s['r98_kpc']:.1f}) M_HI {s['MHI']:.2e} M* {s['Mst']:.2e} R_d {s['Rd']:.2f}")
    SN = snr_table()
    for s in S: P(f"data peak S/N {s['name']:11s} {SN[s['name']]:.1f}")
    jobs = ([(f"L{j}", S[j % len(S)], j, 0.0, SN[S[j % len(S)]["name"]]) for j in range(44)] +          # K1L graded (D3, S/N matched)
            [(f"V{j}", S[j % len(S)], 100 + j, -0.60) for j in range(22)] +                              # K1V as frozen
            [(f"F{j}", S[j % len(S)], j, 0.0) for j in range(44)])                                       # K1L as frozen (information, D3)
    res = run_pool("k1", jobs, _mock_one, 11)
    out = {}
    for tag, dl, pre in (("K1L", 0.0, "L"), ("K1V", -0.60, "V"), ("K1L_frozen_noise", 0.0, "F")):
        rs = [r for r in res if r["key"].startswith(pre)]; good = [r for r in rs if not r["quality"]]
        d = np.array([r["Delta_rec"] for r in good]); fr = len(good) / len(rs)
        out[tag] = dict(n=len(rs), n_ok=len(good), frac_ok=fr, mean=float(d.mean()) if d.size else float("nan"),
                        se=float(d.std(ddof=1) / math.sqrt(d.size)) if d.size > 1 else float("nan"), sd=float(d.std(ddof=1)) if d.size > 1 else float("nan"),
                        cover68=float(np.mean([r["in68"] for r in good])) if good else float("nan"),
                        mean_MUT=float(np.mean([r["Delta_rec_MUT"] for r in good])) if good else float("nan"))
        for r in sorted(rs, key=lambda r: r["j"]):
            P(f"  {r['key']:4s} {r['template']:11s} i {r['inc_true']:.1f} -> {r['i_med']:.1f} [{r['i_lo']:.0f},{r['i_hi']:.0f}] Delta {r['Delta_rec']:+.3f} "
              f"(true {dl:+.2f}) R_last {r['R_last']:.1f} flux {r['flux_ratio']:.2f} q {r['quality'] or 'ok'}")
        bins = [(20, 35), (35, 50), (50, 65), (65, 80)]; tab = []
        for lo, hi in bins:
            b = [r["Delta_rec"] - dl for r in good if lo <= r["inc_true"] < hi]
            tab.append(dict(lo=lo, hi=hi, n=len(b), mean=float(np.mean(b)) if b else None, sd=float(np.std(b)) if len(b) > 1 else None))
            P(f"  {tag} true i {lo}-{hi}: n {len(b)}, recovered - true {np.mean(b) if b else float('nan'):+.3f} (sd {np.std(b) if len(b) > 1 else float('nan'):.3f})")
        out[tag]["by_i"] = tab
    L = out["K1L"]; V = out["K1V"]; Fz = out["K1L_frozen_noise"]
    Fz["pass_"] = bool(Fz["frac_ok"] >= 0.75 and abs(Fz["mean"]) <= 0.10 and 0.45 <= Fz["cover68"] <= 0.95)
    P(f"K1L with frozen noise (information, D3): {Fz['n_ok']}/{Fz['n']} pass quality, mean {Fz['mean']:+.3f}, coverage {Fz['cover68']:.2f} -> would {'PASS' if Fz['pass_'] else 'FAIL'}")
    L["pass_"] = bool(L["frac_ok"] >= 0.75 and abs(L["mean"]) <= 0.10 and 0.45 <= L["cover68"] <= 0.95)
    V["pass_"] = bool(V["frac_ok"] >= 0.75 and abs(V["mean"] - L["mean"] - (-0.60)) <= 0.15)
    L["MUT_fails"] = bool(abs(L["mean_MUT"]) > 0.10)
    P(f"K1L: {L['n_ok']}/{L['n']} pass quality ({L['frac_ok']:.2f}), B = {L['mean']:+.3f} +- {L['se']:.3f} (sd {L['sd']:.3f}), coverage68 {L['cover68']:.2f} -> {'PASS' if L['pass_'] else 'FAIL'}")
    P(f"K1V: {V['n_ok']}/{V['n']} pass quality ({V['frac_ok']:.2f}), mean {V['mean']:+.3f}, minus B = {V['mean'] - L['mean']:+.3f} vs -0.60 -> {'PASS' if V['pass_'] else 'FAIL'}")
    P(f"MUTATE (a) K1L graded with a0 x 10: B = {L['mean_MUT']:+.3f} -> {'FAILS as it must' if L['MUT_fails'] else 'does NOT fail: VOID'}")
    out["mocks"] = res
    return out

# ------------------------------------------------------------------------------------------------ HUDs (only after FREEZE.md)
def _hud_one(job):
    key, t = job
    fm.WORKERS = 1
    path = t["cube"] if os.path.isabs(t["cube"]) else os.path.join(RHC1, t["cube"])
    D = float(t["D"]); b = t["b"]; c = fm.load_cube(path)
    t0 = time.time(); F = fm5.fit(c, D); an = fm5.analyse(F, b["Mst"], b["Rd"]); q = fm5.quality(F)
    anM = fm5.analyse(F, b["Mst"], b["Rd"], {f: 10 * a for f, a in fm.A0.items()})
    return dict(key=key, name=t["name"], src=t["src"], D=D, baryons=b, Delta_MUT={f: anM[f]["med"] for f in fm.A0}, secs=time.time() - t0,
                **summarize(F, an, q))

def huds():
    if not os.path.exists(os.path.join(HERE, "FREEZE.md")): sys.exit("FREEZE.md missing: no HUD cube may be fitted before the freeze")
    jobs = []
    for t in gault_targets():
        D = dist(t); jobs.append((t["name"], dict(name=t["name"], cube=t["cube"], D=D, b=baryons(t, D), src="Gault+2021 cube")))
    D = 78.7; b = RR.raw10_baryons("AGC 114905", D)
    jobs.append(("AGC 114905 C+D", dict(name="AGC 114905 C+D", cube=RR.CUBE114905, D=D, b=b, src="record C+D cube (K0, information)")))
    return run_pool("huds", jobs, _hud_one, 10)

if __name__ == "__main__":
    what = sys.argv[1]; res = {}
    if what == "unit": res = unit()
    elif what == "k2": res = k2(4.0, "K2")
    elif what == "k2b": res = k2(2.5, "K2b")
    elif what == "k1": res = k1()
    elif what == "huds": res = dict(rows=huds())
    tag = f"fmx1_{what}_{VER}"
    json.dump(J(res), open(os.path.join(HERE, tag + ".json"), "w"), indent=1)
    open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(OUT) + "\n")
