# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA22 (CCB1) (FROZEN_CRITERIA.md, committed alone first): can the dark medium's own infall put more medium in the
cluster outskirts than JLS1's frozen budget, and does it close G13a with G11a graded at the same physics?

  Record pieces executed read-only (text cuts, sha256 printed): VG13's setup (record kernels, X2 / X7 stores, ZN4 cells,
  S1, r_ta / M_b recipe, its own projection shell_ds_own); G11R1's harness prefix (GLX1 / ISO1 / KRR1, counts W0 / W1,
  KRR1 grade).  PA14's self-similar cache (eps = 1, primary).  My own: the shell basis (VG13's projection vectorised over
  shells), the medium profile (E2 / E4), the S1 cold through the same projection, the galaxy layout (E7), the words.
    nice -n 15 python3 -I -B pa22.py           -> pa22.json / pa22.out
    nice -n 15 python3 -I -B pa22.py MUTATE    -> pa22_MUTATE.json / pa22_MUTATE.out (PA14's r_ta ~ t mutant solve; exit 1)
Information only: adopts nothing, changes no gate word.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled.
No network.  One thread."""
import hashlib, json, math, os, sys, time, resource, shutil
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)
MODE = sys.argv[1] if len(sys.argv) > 1 else "ALL"; MUT = MODE == "MUTATE"; TAG = "_MUTATE" if MUT else ""
BAN = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
T0 = time.time(); LOG = []
RES = dict(banner=BAN, lane="PA22 (CCB1)", mode=MODE, checks={}, profiles={}, budget={}, g13={}, cores={}, eps_family={}, null={},
           g11={}, mutate={}, side={}, words={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9          # macOS: bytes
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_gb"] = rss_gb()
    json.dump(RES, open(os.path.join(HERE, f"pa22{TAG}.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, f"pa22{TAG}.out"), "w").write(BAN + "\n" + "\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw)
    P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def watchdog(stage):
    """disk: pause below 15 GB free, resume above 20 GB; RSS must stay below 4 GB."""
    assert rss_gb() < 4.0, f"peak RSS {rss_gb():.2f} GB >= 4 GB at {stage}"
    free = shutil.disk_usage(HERE).free / 1e9
    if free < 15.0:
        P(f"  watchdog: {free:.1f} GB free at {stage}: paused")
        while shutil.disk_usage(HERE).free / 1e9 < 20.0: time.sleep(60)
        P("  watchdog: resumed")

P(BAN)
P("PA22 (CCB1): the dark medium's own infall in clusters; G13a and G11a graded jointly.")
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network.")

# =============================================================== VG13's setup (read-only text, executed without its save())
VGP = os.path.join(REPO, "closure_2026_12_10", "VG13_verify_g13a_flip", "vg13.py")
VS = open(VGP).read(); VCUT = VS[:VS.index("# =============================================================== K2: planted")]
assert VCUT.count("\nsave()\n") == 1
VNS = {"__file__": VGP, "__name__": "vg13_lib"}
exec(compile(VCUT.replace("\nsave()\n", "\n"), VGP, "exec"), VNS)
P(f"VG13 setup executed (sha256 {sha(VGP)[:16]}); its save() removed, nothing written outside this folder")
CL, SETS, ZN4, FOOT = VNS["CL"], VNS["SETS"], VNS["ZN4"], VNS["FOOT"]
Zcell, A_at = VNS["Zcell"], VNS["A_at"]
shell_ds_own, shell_ds_exact = VNS["shell_ds_own"], VNS["shell_ds_exact"]
GRID, PHI, WPHI = VNS["GRID_FULL"], VNS["PHI"], VNS["WPHI"]
KG_PC2, MPC, MSUN, RC, RG, CHG, DTA_REC = VNS["KG_PC2"], VNS["MPC"], VNS["MSUN"], VNS["RC"], VNS["RG"], VNS["CHG"], VNS["DTA"]
NCL = len(CL["h0672"]); OUTJ, MIDJ, INJ = [6, 7], [3, 4, 5], [0, 1, 2]
HK_OF = {"canonical": "h0672", "alt": "h0686"}
DTA = 9 * math.pi ** 2 / 16
assert CHG == 5.41 and DTA_REC == 5.55
P(f"clusters {NCL}; M3 {len(SETS['M3'])}; X_c = {CHG}; record r_ta recipe DTA {DTA_REC} (the cosmic mean term, D1); solution DTA 9 pi^2/16 = {DTA:.6f}")

# =============================================================== profiles (E2)
sys.path.insert(0, HERE)
import pa22_profiles as PR
PA14C = os.path.join(REPO, "particle_path_a", "PA14_medium_halo_formation", "cache", "ss_main_MUTATE.json" if MUT else "ss_main.json")
SS14 = json.load(open(PA14C)); P(f"PA14 self-similar cache {os.path.basename(PA14C)} sha256 {sha(PA14C)[:16]}")
LAMMAX = 30.0
OUTER = {}
def outer(eps):
    k = round(eps, 6)
    if k not in OUTER: OUTER[k] = PR.outer_branch(eps, lam_max=1000.0, n=6000)
    return OUTER[k]
def make_m(lg, M, inner, eps):
    """m(lambda): tabulated inside (log-log), inner power law below the table, analytic single-stream branch outside."""
    ll = np.log(np.asarray(lg, float)); lv = np.log(np.asarray(M, float)); lo, mo = outer(eps)
    def m(lam):
        lam = np.asarray(lam, float); x = np.log(np.maximum(lam, 1e-300))
        mi = np.exp(np.where(x < ll[0], lv[0] + inner * (x - ll[0]), np.interp(np.minimum(x, 0.0), ll, lv)))
        mo_ = np.exp(np.interp(np.log(np.maximum(lam, 1.0)), np.log(lo), np.log(mo)))
        return np.where(lam <= 1.0, mi, mo_)
    return m
def E_of(m):
    """excess over the cosmic mean (E4), in units of X_c M_b; the mean from the record's recipe (DTA 5.55, D1)."""
    return lambda lam: m(lam) - np.asarray(lam, float) ** 3 / DTA_REC
PROF = {}
def profiles_stage():
    global PROF
    PROF.clear()
    PROF["primary"] = dict(m=make_m(SS14["lg"], SS14["M"], 0.75, 1.0), eps=1.0, src="PA14 cache")
    EPSL = [1.0, 2 / 3, 0.5, 1 / 3, 0.25, 1 / 6]
    for e in EPSL:
        pth = os.path.join(CACHE, f"ss_eps{e:.4f}.json")
        if os.path.exists(pth):
            s = json.load(open(pth)); PROF[f"eps{e:.4f}"] = dict(m=make_m(s["lg"], s["M"], s["inner"], e), eps=e, src="own solver", ss=s)
    P("profiles: " + ", ".join(PROF))

    # ---- K1 (iii): the self-similar profile
    lgc = np.geomspace(0.01, 1.0, 60); m1 = PROF["primary"]["m"]
    k3 = {}
    k3["caustic1"] = SS14["caustic1"]; k3["caustic_ok"] = abs(SS14["caustic1"] - 0.364) <= 0.010
    k3["tail30"] = float(m1(np.array(30.0)) * DTA / 30.0 ** 3); k3["tail_ok"] = abs(k3["tail30"] - 1) <= 0.01
    k3["cont1"] = float(abs(m1(np.array(1.0)) - m1(np.array(1.0 + 1e-12)))); k3["cont_ok"] = k3["cont1"] <= 1e-9
    if "eps1.0000" in PROF:
        mm = PROF["eps1.0000"]["m"]; k3["own_vs_pa14_max_rel"] = float(np.max(np.abs(mm(lgc) / m1(lgc) - 1))); k3["own_ok"] = k3["own_vs_pa14_max_rel"] <= 0.02
        k3["own_caustic1"] = PROF["eps1.0000"]["ss"]["caustic1"]
    else:
        k3["own_ok"] = False; k3["note"] = "own eps = 1 solve missing"
    K1III = bool(k3["caustic_ok"] and k3["tail_ok"] and k3["cont_ok"] and (k3["own_ok"] or MUT))
    chk("K1iii_self_similar_profile", K1III, **k3)
    RES["profiles"]["K1iii"] = k3
    if MUT:
        P("MUTATE M2: PA14's r_ta ~ t^1 solve in place of the frozen one -> K1 (iii) " + ("PASSES (mutant NOT caught)" if K1III else "FAILS (caught): NOT READY"))
        RES["mutate"]["M2"] = dict(K1iii=K1III, caught=not K1III, word="NOT READY" if not K1III else "READY (mutant not caught)")
        save(); sys.exit(1 if not K1III else 0)

    # ---- the budget (E6)
    for nm, pr in PROF.items():
        m = pr["m"]; Bt = float(1 - m(np.array(0.3))); Be = float(Bt - (1 - 0.3 ** 3) / DTA_REC)
        RES["budget"][nm] = dict(B_tot=Bt, B_ex=Be, m03=float(m(np.array(0.3))), m01=float(m(np.array(0.1))), m_caustic=float(m(np.array(0.364))),
                                 E30=float(E_of(m)(np.array(30.0))), E1=float(E_of(m)(np.array(1.0))))
        P(f"  budget [{nm}] B_tot = 1 - m(0.3) = {Bt:.4f}; B_ex = {Be:.4f}; m(0.1) {RES['budget'][nm]['m01']:.4f}; E(1) {RES['budget'][nm]['E1']:.4f}; E(30) {RES['budget'][nm]['E30']:.4f}")
    save()



if MUT: profiles_stage()

# =============================================================== the shell basis (VG13's projection, vectorised over shells)
LAM = np.unique(np.r_[np.geomspace(1e-3, 60.0, 161), [0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 1.0, 30.0]])
NL = len(LAM); IDX_RC = np.searchsorted(GRID, RC); assert np.allclose(GRID[IDX_RC], RC)
def ds_shells(r1, r2, d, chunk=6, kind="uniform"):
    """signed miscentred DS at RC [Msun/pc^2 per kg] of shells [r1_k, r2_k] (Mpc) of unit mass: VG13's
    shell_ds_own, vectorised (same grid, same phi nodes, same trapezoid).  kind "uniform": constant density (VG13's
    shell); kind "r2" (D4): density ~ r^-2 inside the shell, Sigma(R) = 2A/R [atan(l2/R) - atan(l1/R)],
    l_i = sqrt(max(r_i^2 - R^2, 0)), A = M / (4 pi (r2 - r1))."""
    r1 = np.asarray(r1, float); r2 = np.asarray(r2, float); out = np.empty((len(r1), 8))
    if d > 1e-6:
        Rp = np.sqrt(GRID[:, None] ** 2 + d ** 2 + 2 * GRID[:, None] * d * np.cos(PHI[None, :])); Rp2 = Rp ** 2
    else:
        Rp2 = GRID[:, None] ** 2
    for a in range(0, len(r1), chunk):
        b1 = r1[a:a + chunk]; b2 = r2[a:a + chunk]
        C = 3.0 / (2 * math.pi * ((b2 * MPC) ** 3 - (b1 * MPC) ** 3))
        S = np.empty((len(b1), len(GRID)))
        if kind == "r2": Rp = np.sqrt(Rp2)
        for j in range(len(b1)):
            if kind == "r2":
                Aj = 1.0 / (4 * math.pi * (b2[j] - b1[j]) * MPC)
                sg = 2 * Aj / (Rp * MPC) * (np.arctan(np.sqrt(np.maximum(b2[j] ** 2 - Rp2, 0.0)) / Rp) - np.arctan(np.sqrt(np.maximum(b1[j] ** 2 - Rp2, 0.0)) / Rp))
            else:
                sg = (np.sqrt(np.maximum(b2[j] ** 2 - Rp2, 0.0)) - np.sqrt(np.maximum(b1[j] ** 2 - Rp2, 0.0))) * MPC * C[j]
            S[j] = (sg * WPHI[None, :]).sum(1) / math.pi if d > 1e-6 else sg[:, 0]
        y = S * GRID[None, :]
        c0 = 0.5 * S[:, :1] * GRID[0] ** 2
        cum = np.concatenate([c0, c0 + np.cumsum(0.5 * (y[:, 1:] + y[:, :-1]) * np.diff(GRID)[None, :], axis=1)], axis=1)
        ds = 2 * cum / GRID[None, :] ** 2 - S
        out[a:a + chunk] = ds[:, IDX_RC] / KG_PC2
    return out

# ---- K1 (i): planted uniform shell through the vectorised route
tru = shell_ds_exact(RC, 1.0, 3.0, 1.0) / KG_PC2; mine0 = ds_shells([1.0], [3.0], 0.0)[0]
own3 = shell_ds_own(1.0, 3.0, 1.0, 0.3) / KG_PC2; mine3 = ds_shells([1.0], [3.0], 0.3)[0]
e0 = float(np.max(np.abs(mine0 - tru)) / np.max(np.abs(tru))); e3 = float(np.max(np.abs(mine3 - own3)) / np.max(np.abs(own3)))
chk("K1i_planted_shell_d0_vs_analytic", e0 <= 1e-4, rel=e0); chk("K1i_planted_shell_d0.3_vs_VG13_own", e3 <= 1e-4, rel=e3)
# D4: the r^-2 shells on an exact SIS (rho ~ r^-2 to 1000 Mpc, M1 = 1e14 Msun inside 1 Mpc): DS = pi A / R = M1 / (4 R x 1 Mpc)
rn_ = np.geomspace(1e-4, 1000.0, 200); Ms_ = 1e14 * MSUN * rn_; dms_ = np.diff(np.r_[0.0, Ms_])
sis = dms_ @ ds_shells(np.r_[0.0, rn_[:-1]], rn_, 0.0, kind="r2"); sis_t = 1e14 * MSUN / (4 * RC * MPC * MPC) / KG_PC2
es = float(np.max(np.abs(sis / sis_t - 1))); chk("K1i_r2_shells_exact_SIS", es <= 1e-3, max_rel=es)
save()

def s1_nodes(rw):
    """S1 baryon mass on its own shells: geometric nodes 1e-3 .. 3 Mpc (n), closed at the first record node past the cut."""
    Ms = rw["Ms1"]; rend = float(RG[np.argmax(RG > 3.0)])
    return lambda n: np.unique(np.r_[np.geomspace(1e-3, 3.0, n), rend])
def basis(hk):
    p = os.path.join(CACHE, f"basis_{hk}.npz")
    if os.path.exists(p):
        z = np.load(p); assert np.array_equal(z["LAM"], LAM); return z["BL"], z["S1"], z["S1fine"]
    BL = np.empty((NCL, 8, NL)); S1 = np.empty((NCL, 8)); S1f = np.full((NCL, 8), np.nan)
    t = time.time()
    for i in range(NCL):
        rw = CL[hk][i]; rta, d = rw["rta"], rw["d"]
        r = LAM * rta; BL[i] = ds_shells(np.r_[0.0, r[:-1]], r, d, kind="r2").T
        for nn, tgt in ((241, S1), (481, S1f)):
            if nn == 481 and i not in SETS["M3"][:6]: continue
            rn = s1_nodes(rw)(nn); Mn = np.interp(rn, RG, rw["Ms1"]); dm = np.diff(np.r_[0.0, Mn])
            tgt[i] = dm @ ds_shells(np.r_[0.0, rn[:-1]], rn, d, kind="r2")
        if i % 25 == 0:
            P(f"  basis [{hk}] cluster {i}/{NCL}  [{time.time() - t:.0f} s]"); watchdog("basis")
    np.savez(p, LAM=LAM, BL=BL, S1=S1, S1fine=S1f)
    return BL, S1, S1f
BAS = {}
for f, hk in FOOT.items():
    BAS[hk] = basis(hk)
    BL, S1o, S1f = BAS[hk]; ok = ~np.isnan(S1f[:, 0])
    rel = float(np.max(np.abs(S1f[ok][:, OUTJ + MIDJ] / S1o[ok][:, OUTJ + MIDJ] - 1)))
    chk(f"K_S1_shell_resolution|{f}", rel <= 1e-3, max_rel_241_vs_481_bins3to7=rel, clusters=int(ok.sum()))
    P(f"  [{f}] basis ready  [{time.time() - T0:.0f} s]")
save()


# D2: the eps family finishes in its own process while the basis is built; wait for it, then load every profile
_RP = os.path.join(HERE, "run_profiles.txt")
while "ALLDONE" not in open(_RP).read():
    assert "Traceback" not in open(_RP).read(), "eps family failed"
    time.sleep(30)
profiles_stage()

# =============================================================== G13a grading (E4)
def shell_masses(Efun, lam_max=LAMMAX):
    """per unit X_c M_b: shell masses on LAM (inner sphere first); zero beyond lam_max."""
    Ev = Efun(LAM); dm = np.diff(np.r_[0.0, Ev]); dm[LAM > lam_max + 1e-12] = 0.0
    return dm
def deltas(hk, dm_unit, sign=1.0):
    """per-cluster delta (8,) = DS_own[medium] - DS_own[5.41 S1]."""
    BL, S1o, _ = BAS[hk]
    Mb = np.array([CL[hk][i]["Mb"] for i in range(NCL)])
    med = CHG * Mb[:, None] * np.einsum("ijk,k->ij", BL, dm_unit)
    return sign * (med - CHG * S1o)
def rel_band(hk, dl, ids, jj):
    rows = CL[hk]
    num = sum((rows[i]["W"][jj] * dl[i][jj]).sum() for i in ids); den = sum((rows[i]["W"][jj] * rows[i]["S1"][jj]).sum() for i in ids)
    return float(num / den)
PROXY = {"G-OUT-all": ("Mall", OUTJ), "G-OUT-T1": ("Mall", OUTJ), "G-OUT-T2": ("Mall", OUTJ), "G-OUT-T3": ("Mall", OUTJ), "G-OUT-b": ("Mall", OUTJ),
         "G-MID-T1": ("Mall", MIDJ), "G-MID-T2": ("Mall", MIDJ), "G-MID-T3": ("Mall", MIDJ), "G-MID-b": ("Mall", MIDJ), "G-IN-all": ("Mall", INJ)}
EXACT = {"G-OUT-M3": ("M3", OUTJ), "G-OUT-M2": ("M2", OUTJ), "G-OUT-M1": ("M1", OUTJ), "G-OUT-Mall": ("Mall", OUTJ), "G-IN-Mall": ("Mall", INJ)}
def grade13(dm_unit, sign=1.0, full=True):
    out = {}
    for f, hk in FOOT.items():
        dl = deltas(hk, dm_unit, sign); o = {}
        keys = dict(EXACT, **PROXY) if full else {"G-OUT-M3": EXACT["G-OUT-M3"]}
        for key, (st, jj) in keys.items():
            r = rel_band(hk, dl, SETS[st], jj); o[key] = dict(rel=r, Z=Zcell(hk, key, r, 1.0), Z0=ZN4[hk][key]["Z"], proxy=key in PROXY)
        if full:
            m3 = SETS["M3"]; rows = CL[hk]
            o["M3_per_bin_rel"] = [float(sum(rows[i]["W"][j] * dl[i][j] for i in m3) / sum(rows[i]["W"][j] * rows[i]["S1"][j] for i in m3)) for j in range(8)]
        out[f] = o
    return out
def zline(g):
    return " | ".join(f"{f}: Z_out(M3) {g[f]['G-OUT-M3']['Z']:+.3f} (rel {g[f]['G-OUT-M3']['rel']:+.4f})" for f in g)

# ---- K0 (a) no change, (b) VG13's e2 shells through the basis
P("\n===== K0 (a)(b)")
for f, hk in FOOT.items():
    z0 = Zcell(hk, "G-OUT-M3", 0.0, 1.0); chk(f"K0a_Z0|{f}", abs(z0 - ZN4[hk]["G-OUT-M3"]["Z"]) <= 1e-6, Z0=z0)
REFV = {"canonical": (0.390, 2.008716), "alt": (0.350, 1.962479)}
i1, i2, i3 = (int(np.argmin(np.abs(LAM - x))) for x in (0.1, 0.3, 1.0))
assert np.allclose(LAM[[i1, i2, i3]], [0.1, 0.3, 1.0])
for f, hk in FOOT.items():
    A_, zr = REFV[f]; U = np.zeros((NCL, 8))
    for i in SETS["M3"]:                                          # uniform shells (VG13's), not the r^-2 basis
        rw = CL[hk][i]; t = rw["rta"]; q = ds_shells([0.1 * t, 0.3 * t], [0.3 * t, 1.0 * t], rw["d"], kind="uniform")
        U[i] = CHG * rw["Mb"] * (q[0] - q[1])
    z = Zcell(hk, "G-OUT-M3", rel_band(hk, U, SETS["M3"], OUTJ), A_)
    chk(f"K0b_VG13_own_mis_e2|{f}", abs(z - zr) <= 2e-3, Z=z, ref=zr, d=z - zr)
save()

# ---- K1 (ii) planted medium recovered (eps = 1/2 profile at 0.7, written into synthetic M3 outer data)
if "eps0.5000" in PROF:
    for f, hk in FOOT.items():
        dl = deltas(hk, shell_masses(E_of(PROF["eps0.5000"]["m"]))); rows = CL[hk]; m3 = SETS["M3"]
        Dsyn = {i: rows[i]["S1"] + 0.7 * dl[i] for i in m3}
        Ab = sum((rows[i]["W"][OUTJ] * Dsyn[i][OUTJ]).sum() for i in m3) / sum((rows[i]["W"][OUTJ] * rows[i]["S1"][OUTJ]).sum() for i in m3)
        rec = float((Ab - 1) / rel_band(hk, dl, m3, OUTJ)); chk(f"K1ii_planted_amplitude|{f}", abs(rec - 0.7) <= 1e-6, recovered=rec)
save()

# ---- primary
P("\n===== G13a: primary (eps = 1, PA14 cache), lambda_max 30")
dm_p = shell_masses(E_of(PROF["primary"]["m"])); G13P = grade13(dm_p); RES["g13"]["primary"] = G13P
P("  " + zline(G13P))
for f in G13P:
    P(f"  [{f}] per-bin rel (M3, bins 0-7): " + " ".join(f"{x:+.3f}" for x in G13P[f]["M3_per_bin_rel"]))
    P(f"  [{f}] " + "  ".join(f"{k} {v['Z0']:+.2f}->{v['Z']:+.2f}{' (PROXY)' if v['proxy'] else ''}" for k, v in G13P[f].items() if k.startswith("G-")))
# D4: the medium basis resolution (doubled lambda nodes, r^-2 shells, 6 M3 clusters, primary profile)
LAM2 = np.unique(np.r_[np.geomspace(1e-3, 60.0, 321), [0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 1.0, 30.0]])
Ep = E_of(PROF["primary"]["m"])
for f, hk in FOOT.items():
    mx = 0.0
    for i in SETS["M3"][:6]:
        rw = CL[hk][i]; a = rw["rta"] * LAM2; ev = Ep(LAM2); dmm = np.diff(np.r_[0.0, ev]); dmm[LAM2 > LAMMAX + 1e-12] = 0.0
        fine = dmm @ ds_shells(np.r_[0.0, a[:-1]], a, rw["d"], kind="r2"); coarse = BAS[hk][0][i] @ dm_p
        mx = max(mx, float(np.max(np.abs(fine[3:] / coarse[3:] - 1))))
    chk(f"K_medium_basis_resolution|{f}", mx <= 1e-3, max_rel_161_vs_321_bins3to7=mx)
# K1 (iv) mean-subtraction convergence
g60 = grade13(shell_masses(E_of(PROF["primary"]["m"]), lam_max=60.0), full=False)
for f in FOOT:
    dz = abs(g60[f]["G-OUT-M3"]["Z"] - G13P[f]["G-OUT-M3"]["Z"]); chk(f"K1iv_lammax_30_vs_60|{f}", dz <= 0.01, dZ=dz, Z60=g60[f]["G-OUT-M3"]["Z"])
RES["g13"]["primary_lammax60"] = g60
# information: no mean subtraction inside 30 (what the frozen budget's "mean included" form would read), and r_ta-only truncation
gnm = grade13(shell_masses(lambda l: PROF["primary"]["m"](l)), full=False)
gta = grade13(shell_masses(E_of(PROF["primary"]["m"]), lam_max=1.0), full=False)
RES["g13"]["info_no_mean_subtraction"] = gnm; RES["g13"]["info_truncated_at_rta"] = gta
P("  info, mean NOT subtracted (to 30): " + zline(gnm)); P("  info, medium truncated at r_ta: " + zline(gta))
save()

# ---- MUTATE M1 (gas-tracing medium) and M3 (sign flip)
for f, hk in FOOT.items():
    rel0 = rel_band(hk, np.zeros((NCL, 8)), SETS["M3"], OUTJ)     # medium := 5.41 S1 gives delta = 0 identically
    z = Zcell(hk, "G-OUT-M3", rel0, 1.0); chk(f"MUTATE_M1_gas_tracing_returns_record|{f}", abs(z - ZN4[hk]["G-OUT-M3"]["Z"]) <= 1e-9, Z=z)
gm3 = grade13(dm_p, sign=-1.0, full=False)
for f in FOOT:
    chk(f"MUTATE_M3_sign_flip_rises|{f}", gm3[f]["G-OUT-M3"]["Z"] > ZN4[HK_OF[f]]["G-OUT-M3"]["Z"], Z=gm3[f]["G-OUT-M3"]["Z"])
RES["mutate"]["M3"] = gm3
save()

# ---- cores (E5)
P("\n===== E5 condensed cores (mass inside lambda_c conserved, uniform inside)")
for lc in (0.01, 0.02, 0.05, 0.1, 0.2):
    m = PROF["primary"]["m"]; mc = float(m(np.array(lc)))
    mcore = (lambda l, m=m, lc=lc, mc=mc: np.where(np.asarray(l) < lc, mc * (np.asarray(l, float) / lc) ** 3, m(l)))
    g = grade13(shell_masses(E_of(mcore)), full=True); RES["cores"][f"{lc}"] = {f: {k: g[f][k] for k in ("G-OUT-M3", "G-IN-Mall", "G-MID-T3")} for f in g}
    P(f"  lambda_c {lc}: " + " | ".join(f"{f}: dZ_out {g[f]['G-OUT-M3']['Z'] - G13P[f]['G-OUT-M3']['Z']:+.5f}, Z_in(Mall) {g[f]['G-IN-Mall']['Z']:+.3f}, Z_mid(T3, PROXY) {g[f]['G-MID-T3']['Z']:+.3f}" for f in g))
save()

# ---- eps family
P("\n===== eps family (look-elsewhere)")
for nm, pr in PROF.items():
    if nm == "primary": continue
    g = grade13(shell_masses(E_of(pr["m"])), full=True); g30 = g
    g60e = grade13(shell_masses(E_of(pr["m"]), lam_max=60.0), full=False)
    RES["eps_family"][nm] = dict(eps=pr["eps"], g13={f: {k: v for k, v in g[f].items()} for f in g}, Z60={f: g60e[f]["G-OUT-M3"]["Z"] for f in g60e},
                                 B_tot=RES["budget"][nm]["B_tot"])
    P(f"  [{nm}] B_tot {RES['budget'][nm]['B_tot']:.3f}  " + zline(g) + "  | lambda_max 60: " + ", ".join(f"{g60e[f]['G-OUT-M3']['Z']:+.3f}" for f in g60e))
save()

# ---- random-profile null (N = 500)
P("\n===== random-profile null (N 500, seed 20261210; eps = 1 tail beyond r_ta)")
rng = np.random.default_rng(20261210); N = 500
g1s = rng.uniform(1.0, 2.4, N); g2s = rng.uniform(1.8, 3.5, N); lbs = np.exp(rng.uniform(math.log(0.05), math.log(0.7), N))
mt = PROF["primary"]["m"]
def two_slope(g1, g2, lb):
    def mraw(l):
        l = np.asarray(l, float); a = np.minimum(l, lb); b = np.clip(l, lb, None)
        inner = a ** (3 - g1) / (3 - g1)
        outer = lb ** (g2 - g1) * ((b ** (3 - g2) - lb ** (3 - g2)) / (3 - g2) if abs(3 - g2) > 1e-9 else np.log(b / lb))
        return inner + np.where(l > lb, outer, 0.0)
    n1 = float(mraw(np.array(1.0)))
    return lambda l: np.where(np.asarray(l) <= 1.0, mraw(np.minimum(l, 1.0)) / n1, mt(l))
ZN = {f: [] for f in FOOT}
for k in range(N):
    g = grade13(shell_masses(E_of(two_slope(g1s[k], g2s[k], lbs[k]))), full=False)
    for f in FOOT: ZN[f].append(g[f]["G-OUT-M3"]["Z"])
ZN = {f: np.array(v) for f, v in ZN.items()}
both = (np.abs(ZN["canonical"]) <= 2) & (np.abs(ZN["alt"]) <= 2)
RES["null"] = dict(N=N, frac_close_both=float(both.mean()), frac_close_canonical=float((np.abs(ZN["canonical"]) <= 2).mean()),
                   frac_close_alt=float((np.abs(ZN["alt"]) <= 2).mean()),
                   Z_quantiles={f: np.quantile(ZN[f], [0.0, 0.05, 0.16, 0.5, 0.84, 0.95, 1.0]).tolist() for f in FOOT},
                   frac_below_primary={f: float((ZN[f] <= G13P[f]["G-OUT-M3"]["Z"]).mean()) for f in FOOT})
P(f"  closes G13a on both footings: {RES['null']['frac_close_both']:.3f}; canonical {RES['null']['frac_close_canonical']:.3f}, alt {RES['null']['frac_close_alt']:.3f}")
for f in FOOT: P(f"  [{f}] Z_out quantiles (0, 5, 16, 50, 84, 95, 100 %): " + " ".join(f"{x:+.2f}" for x in RES["null"]["Z_quantiles"][f]) + f"; fraction at or below the primary {RES['null']['frac_below_primary'][f]:.3f}")
save()
watchdog("before G11a")

# =============================================================== G11a (E7) on G11R1's harness
P("\n===== G11a: G11R1's harness (corrected chain W1, CENTRAL, a1, c_F 0.013, C0, KRR1 grade on B21)")
GRP = os.path.join(REPO, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation", "g11r1.py")
GS = open(GRP).read(); GCUT = GS[:GS.index("# ======================================================================== 1. THE WALK")]
assert "\nsave()" not in GCUT
GNS = {"__file__": GRP, "__name__": "g11r1_lib"}
_a = sys.argv; sys.argv = [GRP]; exec(compile(GCUT, GRP, "exec"), GNS); sys.argv = _a
P(f"G11R1 prefix executed (sha256 {sha(GRP)[:16]}); its save() never called")
NSG, node, model_full, g_krr, lin, gsum, gline, ISO_REF = GNS["NS"], GNS["node"], GNS["model_full"], GNS["g_krr"], GNS["lin"], GNS["gsum"], GNS["gline"], None
Emod = GNS["CC"]["E"]; M3_G11R1 = NSG["M3_formB"]                 # G11R1's M3_patched (wraps GLX1's C0 layout)
ISOJ = json.load(open(os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.json")))
REFW = {"W1": {f: ISOJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"] for f in ("canonical", "alt")},
        "W0": {"canonical": 319.0076962026908, "alt": 316.8995892535}}
PAL = dict(on=False, Efun=None, shells=None)
def cold_PA(p, x, Efun):
    X, xta, xset, Cin, mode = (float(p[k]) for k in ("X", "xta", "xset", "Cin", "mode"))
    lam = np.minimum(np.asarray(x, float) / xta, LAMMAX)
    law = np.minimum(np.sqrt(0.25 + np.asarray(x, float) ** 2) - 0.5, X)
    if mode == 0: return X * Efun(lam)
    return np.where(np.asarray(x, float) <= xset, law, Cin + X * (Efun(lam) - float(Efun(np.array(xset / xta)))))
def M3_PA(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if not PAL["on"] or not str(sup).startswith("R6"): return M3_G11R1(f, Mb, z, k, sup, mult, t1)
    lg = math.log10(Mb); p = node(f, "c", lg); rM = NSG["rM_Mpc"](Mb, NSG["A0"][f])
    if PAL["shells"] is not None:                                  # K0 (c): G11R1's planted shell through my patch
        a = PAL["shells"]; Ed = GNS["EDGES"]
        return lambda r, p=p, rM=rM: Mb * (1.0 + Emod.M3(p, np.asarray(r, float) / rM)) + Mb * sum(a[j] * GNS["shell_frac"](r, Ed[j], Ed[j + 1]) for j in range(6) if a[j])
    return lambda r, p=p, rM=rM: Mb * (1.0 + cold_PA(p, np.asarray(r, float) / rM, PAL["Efun"]))
NSG["M3_formB"] = M3_PA
def run_g11(f, counts, Efun=None, shells=None):
    PAL.update(on=(Efun is not None or shells is not None), Efun=Efun, shells=shells)
    try:
        v = model_full(f, counts)
    finally:
        PAL.update(on=False, Efun=None, shells=None)
    return v
for f in ("canonical", "alt"):
    for ch in ("W1", "W0"):
        g = g_krr(lin(run_g11(f, ch))); rel = abs(g["chi2"] / REFW[ch][f] - 1)
        chk(f"K0c_G11a_base_{ch}|{f}", rel <= 1e-6, chi2=g["chi2"], ref=REFW[ch][f], rel=rel)
        RES["g11"][f"base|{ch}|{f}"] = gsum(g); P(f"  [{f}] base {ch}: {gline(g)}")
    astar = np.array([0, 0, 0.5, 0, 1.0, 0])
    v1 = lin(model_full(f, "W1", a=astar, scale="L")); v2 = lin(run_g11(f, "W1", shells=astar))
    r = float(np.max(np.abs(v2 / v1 - 1))); chk(f"K0c_G11a_planted_shell_patch|{f}", r <= 1e-9, max_rel=r)
    save(); watchdog("G11a base")
P("  primary and eps family through the galaxy layout E7")
for nm, pr in PROF.items():
    Ef = E_of(pr["m"])
    for f in ("canonical", "alt"):
        chs = ("W1", "W0") if nm == "primary" else ("W1",)
        for ch in chs:
            g = g_krr(lin(run_g11(f, ch, Efun=Ef))); RES["g11"][f"{nm}|{ch}|{f}"] = gsum(g)
            P(f"  [{nm}|{ch}|{f}] {gline(g)}")
        save(); watchdog("G11a family")

# =============================================================== words
P("\n===== words (per footing; the lane word needs both)")
def word(Zo, B, g11pass):
    if B <= 0.175: return "NO"
    if abs(Zo) <= 2: return "CLOSES G13a AND G11a" if g11pass else "CLOSES G13a ONLY"
    return "BUDGET RAISED BUT INSUFFICIENT"
W = {}
Bp = RES["budget"]["primary"]["B_tot"]
for f in FOOT:
    Zo = G13P[f]["G-OUT-M3"]["Z"]; gp = RES["g11"][f"primary|W1|{f}"]; w = word(Zo, Bp, gp["row_pass"])
    fam = [k for k in RES["eps_family"]]; fam_close = [k for k in fam if abs(RES["eps_family"][k]["g13"][f]["G-OUT-M3"]["Z"]) <= 2]
    fam_word = [k for k in fam if word(RES["eps_family"][k]["g13"][f]["G-OUT-M3"]["Z"], RES["budget"][k]["B_tot"],
                                       RES["g11"].get(f"{k}|W1|{f}", {"row_pass": False})["row_pass"]) == w]
    margin = abs(2 - abs(Zo))
    fragile = bool(margin < 0.1 or (len(fam) > 0 and len(fam_word) < len(fam) / 2))
    W[f] = dict(word=w, Z_out=Zo, margin_to_line=margin, B_tot=Bp, G11a_row_pass=gp["row_pass"], G11a_chi2=gp["chi2"],
                G11a_chi2_base=RES["g11"][f"base|W1|{f}"]["chi2"], eps_family_close_G13a=fam_close, eps_family_same_word=fam_word, fragile=fragile)
    P(f"  [{f}] {w}{' (FRAGILE)' if fragile else ''}: Z_out {Zo:+.3f}, B_tot {Bp:.3f}, G11a chi2 {RES['g11'][f'base|W1|{f}']['chi2']:.1f} -> {gp['chi2']:.1f} "
      f"(row {'passes' if gp['row_pass'] else 'fails'}); eps family closing G13a {fam_close}; same word {len(fam_word)}/{len(fam)}")
RES["words"] = W
lw = W["canonical"]["word"] if W["canonical"]["word"] == W["alt"]["word"] else f"canonical {W['canonical']['word']} / alt {W['alt']['word']}"
RES["words"]["lane"] = lw; P(f"  LANE WORD: {lw}")
nfail = sum(1 for c in RES["checks"].values() if not c["pass_"])
P(f"\nchecks: {len(RES['checks']) - nfail} pass, {nfail} fail.  done [{time.time() - T0:.0f} s], peak RSS {rss_gb():.2f} GB.")
P("Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED.")
save()
