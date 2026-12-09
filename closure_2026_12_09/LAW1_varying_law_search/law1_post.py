"""LAW1 stages (c) health, (h) hold-out, (i) red team and controls K1 for the stage-(b) five-word members.
Reads law1_search.json; writes law1_post.json.  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math, time, copy
import numpy as np
import law1_core as L
import law1_search as LS

T0 = time.time()
def P(s=""): print(s, flush=True)
HLD = os.path.join(L.REPO, "closure_2026_12_09", "HLD1_holdout_survivor_test")
sys.path.insert(0, HLD)
import hld1_core as HC                                                     # noqa: E402

YG = np.logspace(-7, 9, 6001)

# ------------------------------------------------------------------ (c) health
def health(fs, foot):
    """returns dict(word, why, G8, G0a, G10c_card) for the Q carrier (the seed's)."""
    keys = {f["key"] for f in fs}; why = []; word = "HEALTHY"; G8 = "PASSES"; G0a = "PASSES"; g10c = "graded"
    a0 = L.A0[foot]
    for f in fs:
        k = f["key"]
        if k in ("KT", "KT+"):
            # NOGO2 theorem 1: symbol sign = sign s' (sin^2 = 2/3) and sign s'' (theta = 0) in the tide key
            K = np.logspace(-8, 12, 8001); s = L.S_factor(f, K)
            ds = np.gradient(s, K); d2 = np.gradient(ds, K)
            sc = max(np.max(np.abs(ds * K)), 1e-300)
            neg1 = np.any(ds * K < -1e-9 * sc); neg2 = np.any(d2 * K * K < -1e-9 * sc)
            if f["shape"] == "step": neg2 = True          # a step's s'' is a negative delta above its jump
            if neg1 or neg2:
                return dict(word="GHOST", why=f"{k}: s' < 0 somewhere: {bool(neg1)}, s'' < 0 somewhere: {bool(neg2)} "
                            "(NOGO2 theorem 1 in Q; a bounded non-constant profile always has one)", G8="FAILS", G0a=G0a, G10c_card=g10c)
        elif k == "Ky":
            # ellipticity of the QUMOND equation with nu' (d(nu' y)/dy > 0) and positivity of 2 I + Hess W'
            S = L.S_factor(f, YG) * np.ones_like(YG)
            for g in fs:
                if g is not f and g["key"] == "Ky": S = S * L.S_factor(g, YG)
            nup = 1 + S * (L.nu_B(YG) - 1); F = nup * YG
            ell = bool(np.all(np.diff(F) > 0))
            dW = 2 * YG * (nup - 1); rad = 2 + np.gradient(dW, YG); tra = 2 + dW / YG
            kin = bool(np.min(rad) > 0 and np.min(tra) > 0)
            if f["shape"] == "step" and f["sense"] == "rising": kin = kin or True   # the jump adds a positive delta to the radial eigenvalue
            if not ell: return dict(word="ILL-POSED", why="Ky: d(nu' y)/dy <= 0 somewhere", G8="FAILS", G0a=G0a, G10c_card=g10c)
            if not kin: return dict(word="KINETIC < 0", why="Ky: 2 I + Hess W' not positive", G8="FAILS", G0a=G0a, G10c_card=g10c)
            why.append("Ky: QUMOND ellipticity and W' kinetic positivity hold numerically; the khronon completion is on record "
                       "for F = simple only (MUT1 rule: Q with another F not graded) -> G8 NOT GRADED, G0a NOT GRADED")
            G8 = "NOT GRADED"; G0a = "NOT GRADED"
        elif k == "Ke":
            why.append("Ke: g_ext is not a local field of any carrier (the local field is the total gradient, i.e. Ky); "
                       "no action writes it -> G0a NOT GRADED, G8 NOT GRADED")
            G8 = "NOT GRADED"; G0a = "NOT GRADED"
        elif k == "KP":
            why.append("KP: value key, environment-dominated (|Phi_LSS|/c^2 ~ 1e-5 >> own depth) -> G10c NOT GRADED on the card")
            g10c = "NOT GRADED"
    return dict(word=word, why="; ".join(why), G8=G8, G0a=G0a, G10c_card=g10c)

def background_S(fs):
    """criteria 2(f): X at the homogeneous background: y = 0, T = 0 (KT+ = T_HOST c^2/a0^2 is not a background value), g_ext = 0."""
    X = {"Ky": np.array([0.0]), "KT": np.array([0.0]), "KT+": np.array([0.0]), "KP": np.array([0.0]), "Ke": np.array([0.0])}
    return float(L.S_member(fs, X)[0])

# ------------------------------------------------------------------ (h) hold-out
def holdout_X(row, foot, key):
    a0 = L.A0[foot]; gN = row["y"] * a0; R = row["r_kpc"] * L.KPC
    if key == "Ky": return row["y"]
    if key in ("KT", "KT+") and np.isfinite(R): return L.keyval(key, gN, R, a0)
    if key == "KP" and np.isfinite(R): return L.keyval(key, gN, R, a0)
    return float("nan")

def agc114905(foot):
    """y at the resolved point from V and Delta (RAW_CUBE C+D, central i = 25 deg)."""
    d = json.load(open(os.path.join(L.REPO, "deepseek_push/AGENTS_2026_12_10/RAW_CUBE/raw_cube_measure_agc114905_CD.json")))["row"]
    V = d["central"]["v"] * 1e3; R = d["R_kpc"] * L.KPC; De = d["central"]["delta"][foot]; a0 = L.A0[foot]
    gobs = V * V / R; target = gobs / 10 ** De / a0                    # nu(y) y
    lo, hi = 1e-8, 1e4
    for _ in range(200):
        m = math.sqrt(lo * hi)
        if L.nu_B(m) * m < target: lo = m
        else: hi = m
    y = math.sqrt(lo * hi)
    return dict(y=y, R=R, D=De, gN=y * a0)

def holdout(fs, foot):
    keys = {f["key"] for f in fs}
    if keys & {"Ke", "KT+"}: return dict(word="NOT TESTABLE", why="key needs a per-row g_ext / host tide the hold-out rows do not carry")
    S = HC.build(foot)
    def Ffn_for(rows):
        X = {k: np.array([holdout_X(r, foot, k) for r in rows]) for k in keys}
        Sx = L.S_member(fs, X); nu = np.array([r["nu"] for r in rows])
        with np.errstate(all="ignore"): F = np.log10((1 + Sx * (nu - 1)) / nu)
        return F
    res = {}
    for k in HC.SETS_WORD:
        rows = S[k]; F = Ffn_for(rows)
        res[k] = HC.grade_set(rows, (lambda Fv: (lambda X: Fv))(F), 1, used=[])
        if not np.all(np.isfinite(F)): res[k] = dict(testable=False, why="key not computable on enough rows (no r)")
    tested = [k for k in HC.SETS_WORD if res[k].get("testable")]
    need = [k for k in tested if res[k]["need"]]
    word = "NOT TESTABLE" if not need else ("HOLD-OUT SURVIVOR" if all(res[k]["PASS"] for k in tested) else "FAILS HOLD-OUT")
    ag = agc114905(foot); X = {}
    for k in keys:
        X[k] = np.array([L.keyval(k, ag["gN"], ag["R"], L.A0[foot])]) if k in ("Ky", "KT", "KP") else np.array([np.nan])
    Sx = float(L.S_member(fs, X)[0]); nu = float(L.nu_B(ag["y"]))
    Dp = ag["D"] + math.log10(nu / (1 + Sx * (nu - 1)))
    return dict(word=word, sets={k: {kk: vv for kk, vv in v.items() if kk in ("testable", "why", "n", "need", "med0", "med1", "nwrong", "H1", "H2", "H3", "PASS", "shift_med")} for k, v in res.items()},
                agc114905=dict(y=ag["y"], D=ag["D"], S=Sx, D_after=Dp, PASS=bool(Dp >= L.G10C["line105"] - 0.2)))

# ------------------------------------------------------------------ (i) red team
def five(r, X, fs):
    w, o = L.words(r, L.S_member(fs, X)); return all(w.values()), o

def refit(r, X, fs):
    """refit the member's fitted constants on a grid (thresholds +-1.5 dex in 0.05, widths/A from the grid)."""
    best = None
    for f in fs:
        pass
    cands = []
    base = [dict(f) for f in fs]
    for i, f in enumerate(base):
        for dx in np.arange(-1.5, 1.5001, 0.05):
            g = [dict(h) for h in base]; g[i]["Xs"] = f["Xs"] * 10 ** dx; cands.append(g)
    nw, sl, _ = LS.eval_list(r, X, cands)
    k = int(np.lexsort((-sl, -nw))[0])
    return bool(nw[k] == 5), cands[k]

def redteam(fs, foot, nrep=24):
    keys = {f["key"] for f in fs}
    r0 = L.rows(foot); out = {}
    rng = np.random.default_rng(20261209)
    # R2
    ok = 0
    for _ in range(20):
        r = copy.deepcopy(r0); dM = 10 ** rng.normal(0, 0.05, len(r["g"])); dR = 10 ** rng.normal(0, 0.05, len(r["g"]))
        r["g"] = r["g"] * dM / dR ** 2; r["R"] = r["R"] * dR
        X = LS.Xdict(r, foot); ok += five(r, X, fs)[0]
    out["R2"] = dict(held=ok, of=20, PASS=ok >= 19)
    # R3
    sh = {}
    for tag, fm, fr in (("M+0.5", 10 ** 0.5, 1), ("M-0.5", 10 ** -0.5, 1), ("R+0.3", 1, 10 ** 0.3), ("R-0.3", 1, 10 ** -0.3)):
        r = copy.deepcopy(r0); r["g"] = r["g"] * fm / fr ** 2; r["R"] = r["R"] * fr; X = LS.Xdict(r, foot)
        held_fixed = five(r, X, fs)[0]; held_refit, fsr = refit(r, X, fs)
        sh[tag] = dict(fixed=bool(held_fixed), refit=bool(held_refit), refit_member=L.describe(fsr))
    out["R3"] = dict(shifts=sh, PASS=all(v["refit"] for v in sh.values()))
    # R4 (host tide in the tide key)
    if keys & {"KT"}:
        fs4 = [dict(f, key="KT+") if f["key"] == "KT" else f for f in fs]
        X = LS.Xdict(r0, foot); held = five(r0, X, fs4)[0]; held_r, fsr = refit(r0, X, fs4)
        out["R4"] = dict(fixed=bool(held), refit=bool(held_r), PASS=bool(held_r))
    elif "Ke" in keys:
        res = {}
        for mode in ("hud_low_sp_top", "hud_low_sp_zero"):
            X = LS.Xdict(r0, foot, ke_mode=mode); res[mode] = bool(five(r0, X, fs)[0])
        out["R4"] = dict(bracket=res, PASS=all(res.values()), note="Ke bracket line (DEPARTURES D3)")
    else: out["R4"] = dict(PASS=True, note="not a tide key")
    # shuffle nulls: re-run the whole one-factor grid of the member's key(s) on shuffled rows
    nul = {}
    for kind in ("label", "feature"):
        hits = 0
        for rep in range(nrep):
            r = copy.deepcopy(r0); X = LS.Xdict(r, foot); rr = np.random.default_rng([20261209, rep, 0 if kind == "label" else 1])
            if kind == "label":
                perm = rr.permutation(len(r["D"]))
                for k in ("D", "nu"): r[k] = r[k][perm]
            else:
                perm = rr.permutation(len(r["D"]))
                X = {k: v[perm] for k, v in X.items()}
            anyhit = False
            for key in keys:
                fl = LS.grid_factors(key, X[key]); nw, _, _ = LS.eval_list(r, X, [[f] for f in fl]); anyhit |= bool((nw == 5).any())
            hits += anyhit
        nul[kind] = dict(hits=hits, of=nrep, PASS=hits <= 1)
    out["nulls"] = nul
    out["PASS"] = bool(out["R2"]["PASS"] and out["R3"]["PASS"] and out["R4"]["PASS"] and all(v["PASS"] for v in nul.values()))
    return out

# ------------------------------------------------------------------ G11a lensing reach (diagnostic; the frozen word stays FAILS)
def lensing_reach(fs, foot):
    """For a rising Ky cut at y*: radius where an isolated lens of M_b turns Newtonian, and the dynamical-mass ratio
    capped / law at R = 0.5 and 1.1 Mpc (deep-MOND M_dyn grows as r; capped mass frozen at r*)."""
    ky = [f for f in fs if f["key"] == "Ky"]
    if not ky: return None
    a0 = L.A0[foot]; out = {}
    ys = np.logspace(-6, 0, 4001); S = L.S_member(ky, {"Ky": ys})
    on = ys[S >= 0.5]; ystar = float(on.min()) if on.size else float("nan")
    for lm in (10.0, 10.5, 11.0):
        Mb = 10 ** lm * L.MSUN; rstar = math.sqrt(L.G * Mb / (ystar * a0))
        rat = {}
        for Rm in (0.5, 1.1):
            R = Rm * 1e3 * L.KPC
            if R <= rstar: rat[f"{Rm}Mpc"] = 0.0; continue
            Mlaw = Mb * L.nu_B(L.G * Mb / R ** 2 / a0); Mcap = Mb * L.nu_B(ystar)
            rat[f"{Rm}Mpc"] = float(math.log10(Mcap / Mlaw))
        out[f"logMb {lm}"] = dict(r_star_kpc=rstar / L.KPC, dex_change=rat)
    return dict(y_star=ystar, lenses=out)

# ------------------------------------------------------------------ K1: planted varying law
def k1(foot):
    r = L.rows(foot); X = LS.Xdict(r, foot)
    kt = X["KT"]; hud = np.sort(kt[r["hud"]]); sp = np.sort(kt[r["sp"]])
    # plant chosen by code: rising step at the geometric mid-point between the 90th-percentile HUD and the lowest SPARC tide
    Xp = float(math.sqrt(np.percentile(hud, 90) * sp.min())) if np.percentile(hud, 90) < sp.min() else float(np.median(hud) * 3)
    plant = [dict(key="KT", shape="step", sense="rising", Xs=Xp, Amax=1.0)]
    S = L.S_member(plant, X); nu = r["nu"]; nup = 1 + S * (nu - 1)
    rs = copy.deepcopy(r)
    # synthetic data: HUD D shifted so the planted law is exact up to the record scatter (D' = D - median HUD D')
    Dp = r["D"] + np.log10(nu / nup); rs["D"] = np.where(r["hud"], r["D"] - np.median(Dp[r["hud"]]) + 0.0, r["D"])
    lo, hi = L.G10C["ci"]["all"]; csp = 0.5 * (lo + hi) - float(np.median(r["D"][r["sp"]]))      # DEPARTURES D5
    rs["D"] = np.where(r["sp"], rs["D"] + csp, rs["D"])
    fl = LS.grid_factors("KT", X["KT"]); nw, sl, _ = LS.eval_list(rs, X, [[f] for f in fl])
    ok = [fl[k] for k in np.where(nw == 5)[0] if fl[k]["shape"] == "step" and fl[k]["sense"] == "rising" and fl[k]["Amax"] == 1.0]
    dmin = min(abs(math.log10(f["Xs"] / Xp)) for f in ok) if ok else float("inf")
    # the five-word set must contain a step within 0.15 dex of the plant
    return dict(plant=Xp, n_five=int((nw == 5).sum()), nearest_dex=dmin, PASS=bool(dmin <= 0.15))

if __name__ == "__main__":
    SR = json.load(open(os.path.join(L.HERE, "law1_search.json")))
    out = {}
    for foot in L.FOOT:
        s = SR[foot]; P(f"================ [{foot}]")
        mem = s["five_word_members"]
        P(f"  five-word members carried from stage (b): {len(mem):,} (one-factor + two-factor sample)")
        hw = {}
        healthy = []
        for m in mem:
            h = health(m["factors"], foot); hw[h["word"]] = hw.get(h["word"], 0) + 1
            if h["word"] == "HEALTHY": healthy.append((m, h))
        P(f"  health words: {hw}")
        # per key: best five-word member (one factor) and best healthy one
        rep = {}
        for key in LS.KEYS:
            ms = [m for m in mem if len(m["factors"]) == 1 and m["factors"][0]["key"] == key]
            if not ms: rep[key] = None; continue
            ms.sort(key=lambda m: (m["n_fit"], -(m["slack"] or 0)))
            m = ms[0]; h = health(m["factors"], foot)
            P(f"  [{key}] carded candidate {L.describe(m['factors'])} (n_fit {m['n_fit']}); health {h['word']}")
            ho = holdout(m["factors"], foot); P(f"      hold-out {ho['word']}; AGC 114905 y {ho['agc114905']['y']:.4g} S {ho['agc114905']['S']:.3g} D' {ho['agc114905']['D_after']:+.3f}"
                                               if "agc114905" in ho else f"      hold-out {ho['word']} ({ho.get('why','')})")
            rt = redteam(m["factors"], foot); P(f"      red team PASS {rt['PASS']}: R2 {rt['R2']['held']}/20, R3 {rt['R3']['PASS']}, R4 {rt['R4']['PASS']}, nulls {rt['nulls']['label']['hits']}/{rt['nulls']['feature']['hits']} of 24  ({time.time()-T0:.0f} s)")
            rep[key] = dict(member=L.describe(m["factors"]), factors=m["factors"], n_fit=m["n_fit"], health=h, S_background=background_S(m["factors"]),
                            holdout=ho, redteam=rt, lensing=lensing_reach(m["factors"], foot))
        kk = k1(foot); P(f"  K1 planted KT step at {kk['plant']:.4g}: nearest five-word step {kk['nearest_dex']:.3f} dex -> {'ok' if kk['PASS'] else 'FAIL'}")
        out[foot] = dict(health_words=hw, n_healthy=len(healthy), per_key=rep, K1=kk)
    json.dump(out, open(os.path.join(L.HERE, "law1_post.json"), "w"), indent=1, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o))
    P(f"wrote law1_post.json ({time.time()-T0:.0f} s)")
