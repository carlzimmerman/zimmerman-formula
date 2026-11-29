#!/usr/bin/env python3
"""TRG1: archival redshift-independent distances for the HUD low (HIW1 rows), the Mirashi six, and AGC 242019.
Criteria: FROZEN_CRITERIA.md (sha256 in CRITERIA_SHA256.txt); amendments in AMENDMENTS.md.

    python3 trg1_fetch.py all     (look-ups -> _external_data/trg1/)
    python3 trg1.py               -> trg1.out, trg1.json, trg1_table.csv, trg1_MUTATE.out

HIW1's chain (hiw1.py), MIR1's evaluate() (mir1.py) and MIR1's AGC 242019 module (agc242019.py) are imported read-only.
Adopts nothing.  kappa = 1/2 FITTED; not theory closed.  Footings never pooled.  No particle."""
import os, sys, json, math, csv, time, importlib.util
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
RAW = os.path.join(REPO, "_external_data", "trg1")
OUT, MOUT = [], []
def P(s="", m=False):
    print(s, flush=True); (MOUT if m else OUT).append(str(s))

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod); return mod
argv = sys.argv; sys.argv = [argv[0]]          # the imported modules read sys.argv for their own mutate flags
HIW = load("hiw1", os.path.join(CL, "HIW1_udg_hi_width_red_team", "hiw1.py"))
MIR = load("mir1", os.path.join(CL, "MIR1_mirashi_udgs_and_agc242019_distance", "mir1.py"))
AGC = load("agc242019", os.path.join(CL, "MIR1_mirashi_udgs_and_agc242019_distance", "agc242019.py"))
sys.argv = argv
FEET = ("canonical", "alt")

# ------------------------------------------------------------- HIW1 chain with a replaced distance
CEN = dict(HIW.CENTRAL)
TARGET = HIW.target_frac()[0]
def prep(Pm):
    HIW.beta_for(Pm, TARGET)
HROWS = {h["name"]: h for h in HIW.HUD}
def delta_H(h, D, foot, law="B", Pm=None):
    Pm = dict(Pm or CEN); Pm["H0"] = Pm["H0"] * h["D"] / D      # masses x (D/D_cat)^2, radii x D/D_cat
    prep(Pm)
    V = HIW.hud_vc(h, Pm, HIW.BETAS)
    if V is None: return None
    g, R, _ = HIW.hud_pred(h, law, foot, Pm)
    return math.log10((V * 1e3) ** 2 / R / g)

# ------------------------------------------------------------- MIR1 chain with a replaced distance (dex in V)
def delta_M(nm, D, foot, c=None):
    D0 = MIR.T[nm][0]; k = (D / D0 - 1.0) * D0 / MIR.sigma_D(nm)
    d, _ = MIR.evaluate(nm, c or MIR.CEN, foot, {"D": k}); return d

# ------------------------------------------------------------- frozen words
def word_one(dfun, DT, sT):
    d0 = dfun(DT); sD = abs(dfun(DT + sT) - dfun(max(DT - sT, 0.1))) / 2
    if d0 + 2 * sD >= -0.10 and d0 - 2 * sD <= 0.10: w = "DISTANCE RESCUES"
    elif d0 + 2 * sD < -0.10: w = "DOES NOT RESCUE"
    else: w = "DOES NOT RESCUE (HIGH)"
    return w, d0, sD
def grade(dfun_by_foot, Dcat, DT, sT):
    res = {}
    for f in FEET:
        dcat = dfun_by_foot[f](Dcat)
        w, d0, sD = word_one(dfun_by_foot[f], DT, sT)
        if dcat >= -0.10: w = "NO VERDICT (NOT LOW)"
        res[f] = dict(word=w, delta_cat=dcat, delta_T=d0, s_D=sD)
    ws = {res[f]["word"] for f in FEET}
    res["word"] = ws.pop() if len(ws) == 1 else "NO VERDICT (FOOTING)"
    return res
def agc_rule(DT, sT):
    """MIR1's sealed grading rule (PREDICTION_AGC242019.md), windows read from agc242019.json."""
    js = json.load(open(os.path.join(CL, "MIR1_mirashi_udgs_and_agc242019_distance", "agc242019.json")))
    out = {}
    for f in FEET:
        lo, hi = js["seal"][f]["window"]
        if lo - sT <= DT <= hi + sT: w = "PASSES"
        elif DT > hi + 2 * sT or DT < lo - 2 * sT: w = "FAILS"
        else: w = "NO VERDICT"
        out[f] = w
    out["word"] = out["canonical"] if out["canonical"] == out["alt"] else "NO VERDICT (FOOTING)"
    return out

# ------------------------------------------------------------- look-up results
TG = json.load(open(os.path.join(RAW, "targets.json")))
S1 = json.load(open(os.path.join(RAW, "s1_nedd.json")))
S2 = json.load(open(os.path.join(RAW, "s2_vizier.json")))
S3 = json.load(open(os.path.join(RAW, "s3_mast.json")))
PRIMARY = ("TRGB", "Cepheid", "SBF", "Surface Brightness Fluctuation", "SNIa", "SN Ia", "Type Ia", "Maser", "RR Lyrae",
           "Eclipsing")
CIRC = ("Tully", "TF", "Fundamental Plane", "FP", "Faber", "Baryonic")
def klass(method):
    m = method.lower()
    if any(p.lower() in m for p in PRIMARY): return "PRIMARY"
    if "group" in m: return "GROUP"
    if any(c.lower() in m for c in CIRC): return "CIRCULAR"
    return "OTHER"

def cf4_primary(lines):
    """CF4 galaxy-table rows: header line then units, dashes, data. Return primary-method moduli if any."""
    if len(lines) < 4: return []
    hdr = [x.strip() for x in lines[0].split("\t")]; out = []
    for l in lines[3:]:
        r = dict(zip(hdr, [x.strip() for x in l.split("\t")]))
        for k in ("DMtrgb", "DMceph", "DMsbf", "DMsnIa", "DMmas"):
            if r.get(k): out.append((k, float(r[k]), float(r.get("e_" + k) or "nan"), r.get("PGC")))
        out.append(("row", r.get("PGC"), r.get("DM"), r.get("DMtf"), r.get("Vcmb")))
    return out

if __name__ == "__main__":
    P("TRG1: archival redshift-independent distances for the HUD low. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
    P("criteria sha256 " + open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0])
    # ---------------- known answers
    P("\n== Known answers ==")
    tab = {r["name"]: r for r in csv.DictReader(open(os.path.join(CL, "HIW1_udg_hi_width_red_team", "hiw1_table.csv")))}
    KA = {}
    for nm in ("AGC 322019", "AGC 103796", "AGC 113790"):
        h = HROWS[nm]; d = delta_H(h, h["D"], "canonical")
        KA[f"KA1 HIW1 D_B_can_central {nm}"] = (abs(d - float(tab[nm]["D_B_can_central"])), 2e-3)
    mt = {(r["model"], r["galaxy"]): r for r in csv.DictReader(open(os.path.join(CL, "MIR1_mirashi_udgs_and_agc242019_distance", "mir1_table.csv")))}
    KA["KA2 MIR1 Delta_central AGC 191707 canonical"] = (abs(delta_M("AGC 191707", MIR.T["AGC 191707"][0], "canonical")
                                                         - float(mt[("canonical", "AGC 191707")]["Delta_central"])), 2e-3)
    for nm in ("AGC 322019", "AGC 103796", "AGC 113790"):
        h = HROWS[nm]; s = delta_H(h, h["D"] / 2, "canonical") - delta_H(h, h["D"], "canonical")
        KA[f"KA3 Delta(D/2) - Delta(D) = +0.301 (g) {nm}"] = (abs(s - 0.30103), 0.01)
    D0 = MIR.T["AGC 191707"][0]
    s = delta_M("AGC 191707", D0 / 2, "canonical") - delta_M("AGC 191707", D0, "canonical")
    KA["KA3 MIR1 Delta(D/2) - Delta(D) = +0.151 (V) AGC 191707"] = (abs(s - 0.1505), 0.01)
    for k, (v, t) in KA.items(): P(f"  [{'PASS' if v <= t else 'FAIL'}] {k}: {v:.2e} (tol {t})")
    KA_OK = all(v <= t for v, t in KA.values())

    # ---------------- catalogue-distance residuals for the H rows (both footings) and per-row slope
    P("\n== H rows at catalogue distance (HIW1 central chain) ==")
    base = {f: {} for f in FEET}; slope = {}
    for h in HIW.HUD:
        for f in FEET: base[f][h["name"]] = delta_H(h, h["D"], f)
        slope[h["name"]] = (delta_H(h, h["D"] / 2, "canonical") - base["canonical"][h["name"]]) / math.log10(2.0)
    for f in FEET:
        v = np.array(list(base[f].values())); P(f"  {f}: median {np.median(v):+.3f} (n {len(v)})")
    sl = np.array(list(slope.values())); P(f"  dDelta / d(-log10 D): median {np.median(sl):.4f}, range [{sl.min():.4f}, {sl.max():.4f}]")

    # ---------------- census
    P("\n== Census (S1 NED-D, S2 VizieR, S3 MAST) ==")
    rows = []
    for t in TG:
        nm = t["name"]; s1 = S1.get(nm, {}); s2 = S2.get(nm, {}); s3 = S3.get(nm, {})
        ned = s1.get("rows", [])
        cls = sorted({klass(r["method"]) for r in ned})
        prim = [r for r in ned if klass(r["method"]) == "PRIMARY"]
        cf4 = cf4_primary(s2.get("CF4", []))
        cfp = [x for x in cf4 if x[0] != "row"]
        trgb_cat = len([l for l in s2.get("EDD_TRGB_Anand2021", [])[3:]])
        hst = [o for o in s3.get("hst_jwst", []) if o.get("intentType") == "science"]
        imgs = [o for o in hst if o.get("dataproduct_type") == "image"]
        progs = sorted({(o["obs_collection"], str(o["proposal_id"]), o["instrument_name"]) for o in imgs})
        rows.append(dict(name=nm, set=t["set"], Dcat=t.get("Dcat"), ned_n=s1.get("n"),
                         ned_methods=";".join(sorted({r["method"] for r in ned})), ned_classes=";".join(cls),
                         n_primary=len(prim) + len(cfp), cf4_rows=len([x for x in cf4 if x[0] == "row"]),
                         cf4_DM=";".join(f"{x[2]}/{x[3]}" for x in cf4 if x[0] == "row"),
                         anand_rows=trgb_cat, n_hst_jwst_img=len(imgs), programmes=";".join("/".join(p) for p in progs),
                         mast_error=s3.get("error", "")))
    for r in rows:
        if r["n_primary"] or r["n_hst_jwst_img"] or r["set"] != "H" or r["ned_n"] not in (0,):
            P(f"  {r['name']:11s} {r['set']} Dcat {r['Dcat']} NED-D n {r['ned_n']} [{r['ned_methods']}] CF4 {r['cf4_DM'] or '-'}"
              f" Anand {r['anand_rows']} primary {r['n_primary']} HST/JWST img {r['n_hst_jwst_img']} {r['programmes']}")
    nH = [r for r in rows if r["set"] == "H"]
    P(f"  H rows: {len(nH)}; with any NED-D entry {sum(1 for r in nH if (r['ned_n'] or 0) > 0)}; with a PRIMARY distance "
      f"{sum(1 for r in nH if r['n_primary'])}; in CF4 {sum(1 for r in nH if r['cf4_rows'])}; with HST/JWST science images "
      f"within 3' {sum(1 for r in nH if r['n_hst_jwst_img'])}; NED-D failures {sum(1 for r in nH if r['ned_n'] == -1)}; "
      f"MAST failures {sum(1 for r in nH if r['mast_error'])}")
    with open(os.path.join(HERE, "trg1_census.csv"), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); [w.writerow(r) for r in rows]

    RES = dict(lane="TRG1", KA_ok=KA_OK, census=dict(
        H=len(nH), H_ned_any=sum(1 for r in nH if (r["ned_n"] or 0) > 0), H_primary=sum(1 for r in nH if r["n_primary"]),
        H_cf4=sum(1 for r in nH if r["cf4_rows"]), H_hst_jwst=sum(1 for r in nH if r["n_hst_jwst_img"])), graded={}, population={})
    if not KA_OK:
        P("A KNOWN ANSWER FAILED -> NO WORD"); open(os.path.join(HERE, "trg1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)

    # ---------------- per-object grading: every PRIMARY entry (none expected) and TENTATIVE entries (A1), flagged
    P("\n== Per-object words (PRIMARY graded; TENTATIVE / CIRCULAR reported on flagged lines) ==")
    TENT = {"AGC 220901": (17.0, 0.20 * 17.0, "NED 'TRGB' 2014ApJ...782....4K: paper gives '~17', no determination (A1)")}
    rep = []
    for r in rows:
        nm = r["name"]; ned = S1.get(nm, {}).get("rows", [])
        for e in ned:
            k = klass(e["method"])
            if nm in TENT and k == "PRIMARY": k = "TENTATIVE"
            rep.append((nm, r["set"], e["method"], e["D"], e["ref"], k))
    for x in rep: P(f"  {x[0]:11s} [{x[1]}] {x[2]:14s} D {x[3]:6.2f} Mpc  {x[4]:20s} class {x[5]}")
    prim = [x for x in rep if x[5] == "PRIMARY"]
    P(f"  PRIMARY distances found: {len(prim)}")
    def dfuns(nm, setname, Pm=None):
        if setname == "H":
            h = HROWS[nm]; return {f: (lambda D, f=f: delta_H(h, D, f, Pm=Pm)) for f in FEET}, h["D"]
        if setname == "M":
            return {f: (lambda D, f=f: delta_M(nm, D, f)) for f in FEET}, MIR.T[nm][0]
        return None, None
    for x in prim + [x for x in rep if x[5] in ("TENTATIVE", "CIRCULAR")]:
        nm, st, meth, D, ref, k = x
        if nm == "AGC 242019":
            sT = 0.25 * D if k != "PRIMARY" else D * 0.1
            g = agc_rule(D, sT)
            res = {f: AGC.resid_at(f, D) for f in FEET}
            P(f"  AGC 242019 [{k}, not graded unless PRIMARY] {meth} {D} Mpc: MIR1 sealed rule would read {g['word']} "
              f"(sigma_T {sT:.1f} assumed); curve residual at D: can {res['canonical']:+.3f} / alt {res['alt']:+.3f} dex in V")
            RES["graded"][f"{nm} {meth} ({k})"] = dict(D=D, rule=g, curve_resid=res, graded=(k == "PRIMARY"))
            continue
        fd, Dc = dfuns(nm, st)
        if fd is None: P(f"  {nm} [{k}] {meth} {D}: no residual chain for set {st}"); continue
        sT = TENT[nm][1] if nm in TENT else (0.10 * D)
        g = grade(fd, Dc, D, sT)
        tag = "GRADED" if k == "PRIMARY" else f"FLAGGED ({k}, not graded)"
        P(f"  {nm} [{st}] {meth} D_T {D:.2f} +- {sT:.2f} (catalogue {Dc}): " +
          "; ".join(f"{f} Delta_cat {g[f]['delta_cat']:+.3f} -> Delta_T {g[f]['delta_T']:+.3f} +- {g[f]['s_D']:.3f} {g[f]['word']}" for f in FEET)
          + f" => {g['word']} [{tag}]")
        RES["graded"][f"{nm} {meth} ({k})"] = dict(D=D, sT=sT, Dcat=Dc, words=g, graded=(k == "PRIMARY"))

    # ---------------- population (H rows)
    P("\n== Population: flow-distance errors on the HUD median (H rows, HIW1 central chain) ==")
    names = [h["name"] for h in HIW.HUD]
    Dc = np.array([HROWS[n]["D"] for n in names]); Vf = 70.0 * Dc
    sl = np.array([slope[n] for n in names])
    rng = np.random.default_rng(19); NDR = 2000
    for f in FEET:
        b = np.array([base[f][n] for n in names]); med0 = float(np.median(b))
        fneed0 = 10 ** med0; fneed10 = 10 ** (med0 + 0.10)
        P(f"  {f}: catalogue median {med0:+.3f}; needed common factor D/D_cat: {fneed0:.3f} (to reach 0), {fneed10:.3f} (to reach -0.10)")
        variants = {}
        def shifted(Dnew):
            return np.median(b - sl * np.log10(Dnew / Dc), axis=-1)
        for sv in (200.0, 250.0, 300.0):
            Dn = np.maximum((Vf[None, :] - rng.normal(0, sv, (NDR, len(Dc)))) / 70.0, 1.0)
            variants[f"independent sigma_v {sv:.0f}"] = shifted(Dn)
        Dn = np.maximum((Vf[None, :] - rng.normal(0, 300.0, (NDR, 1))) / 70.0, 1.0)
        variants["coherent 300 km/s"] = shifted(Dn)
        Dn = Dc[None, :] * (1 + rng.normal(0, 0.05, (NDR, 1)))
        variants["common scale 5 %"] = shifted(Dn)
        Dn = np.maximum((Vf[None, :] - rng.normal(0, 250.0, (NDR, len(Dc))) - rng.normal(0, 300.0, (NDR, 1))) / 70.0, 1.0) * (1 + rng.normal(0, 0.05, (NDR, 1)))
        variants["all three (250 indep + 300 coherent + 5 %)"] = shifted(Dn)
        pw = {}
        for k, v in variants.items():
            lo, hi = np.percentile(v, [2.5, 97.5])
            w = "DISTANCE RESCUES" if lo >= -0.10 else ("DOES NOT RESCUE" if hi < -0.10 else "NO VERDICT")
            pw[k] = w
            P(f"    {k:42s}: shifted median {np.median(v):+.3f} [{lo:+.3f}, {hi:+.3f}] -> {w}")
        # sigma_v needed (independent) for the 97.5 percentile to reach -0.10
        need = None
        for sv in (500, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000):
            Dn = np.maximum((Vf[None, :] - rng.normal(0, sv, (500, len(Dc)))) / 70.0, 1.0)
            if np.percentile(shifted(Dn), 97.5) >= -0.10: need = sv; break
        P(f"    independent sigma_v needed for the 97.5 percentile to reach -0.10: {need if need else '> 8000'} km/s")
        # coherent offset needed
        cneed = None
        for dv in range(0, 8001, 100):
            if shifted(np.maximum((Vf - dv) / 70.0, 1.0)) >= -0.10: cneed = dv; break
        P(f"    coherent (all-row) velocity offset needed for the median to reach -0.10: {cneed} km/s (median cz 5409)")
        ws = set(pw.values())
        RES["population"][f] = dict(median_cat=med0, f_need_0=fneed0, f_need_m010=fneed10, words=pw, sigma_v_needed=need, coherent_needed=cneed,
                                    word=(ws.pop() if len(ws) == 1 else "MIXED"))
    wf = {RES["population"][f]["word"] for f in FEET}
    RES["population"]["word"] = wf.pop() if len(wf) == 1 else "NO VERDICT (FOOTING)"
    P(f"  POPULATION WORD (both footings, all frozen variants): {RES['population']['word']}")

    # ---------------- EDD CMDs/TRGB route (A4)
    S2B = json.load(open(os.path.join(RAW, "s2b_edd.json")))
    ka = S2B["KA KDG215 PGC44055"]
    P(f"\n== EDD CMDs/TRGB (A4) ==\n  KA KDG 215: {ka.get('status')} D814 {ka.get('D814')} DM_tip {ka.get('DM_tip')} "
      f"[{'PASS' if ka.get('D814') == 4.83 and ka.get('DM_tip', [0])[0] == 28.42 else 'FAIL'}]")
    wp = {k: v for k, v in S2B.items() if not k.startswith("KA") and v["pgc"]}
    st = {k: sorted({e.get("status") for e in v["edd"].values()}) for k, v in wp.items()}
    P(f"  rows with a PGC number: {len(wp)} of {len(S2B) - 1}; EDD TRGB entries: {[k for k, v in st.items() if 'TRGB' in v]}; "
      f"failed fetches: {[k for k, v in st.items() if 'FETCH_FAILED' in v]}")
    RES["edd"] = dict(ka=ka.get("D814"), with_pgc=len(wp), trgb=[k for k, v in st.items() if "TRGB" in v])
    tp = os.path.join(HERE, "trg1_trgb.json")
    if os.path.exists(tp):
        tj = json.load(open(tp)); RES["trgb_attempt"] = tj
        P("\n== TRGB attempt on HAP catalogues (trg1_trgb.py, A6) ==")
        P(f"  KA4 KDG 215 edge {tj['KDG 215 (KA)']['tip']:.2f} vs 24.33 -> {'PASS' if tj['KA4_pass'] else 'FAIL: no TRGB word from HAP catalogues'}")
        for k in ("UGC 7983", "KDG 177 = AGC 220901"):
            v = tj[k]; P(f"  {k}: depth {v['depth']:.2f}, edge {v['tip']}, RGB-colour stars inner {v['n_rgb_in']}; "
                         f"{'NOT EVALUABLE (KA4 failed)' if not tj['KA4_pass'] else ''}")

    # ---------------- TRGB depth (from trg1_depth.py if run)
    dp = os.path.join(HERE, "trg1_depth.json")
    if os.path.exists(dp):
        dj = json.load(open(dp)); RES["trgb"] = dj
        P("\n== TRGB depth check (trg1_depth.py) ==")
        for k, v in dj.items(): P(f"  {k}: {v}")

    # ---------------- MUTATE (M1-M3)
    P("TRG1 MUTATE checks", m=True)
    HIW.MUT = True
    mx = max(abs(delta_H(h, h["D"], "canonical") - delta_H(h, h["D"], "canonical", law="N")) for h in HIW.HUD)
    bN = np.array([delta_H(h, h["D"], "canonical") for h in HIW.HUD]); medN = float(np.median(bN))
    HIW.MUT = False
    wN = "NOT LOW (no low to rescue)" if medN >= -0.10 else "DOES NOT RESCUE"
    P(f"M1 nu = 1: max |Delta_B - Delta_N| = {mx:.2e}; mutated median {medN:+.3f} -> population word at catalogue distance would be "
      f"'{wN}' (unmutated {RES['population']['word']}) [{'BITES' if mx < 1e-9 and medN > 0 else 'DOES NOT BITE'}]", m=True)
    ok_r = ok_n = 0; n_low = 0; ok_r_elig = n_elig = 0
    for h in HIW.HUD:
        fd, Dcat = dfuns(h["name"], "H")
        DT = Dcat * 10 ** base["canonical"][h["name"]]
        g1 = grade(fd, Dcat, DT, 0.05 * DT)
        ok_r += g1["canonical"]["word"] == "DISTANCE RESCUES"
        if g1["canonical"]["delta_cat"] < -0.10:
            n_elig += 1; ok_r_elig += g1["canonical"]["word"] == "DISTANCE RESCUES"
        g2 = grade(fd, Dcat, Dcat, 0.05 * Dcat)
        if g2["canonical"]["delta_cat"] + 2 * g2["canonical"]["s_D"] < -0.10:
            n_low += 1; ok_n += g2["canonical"]["word"] == "DOES NOT RESCUE"
    P(f"M2 planted D_T = D_cat 10^Delta_cat: canonical RESCUES {ok_r_elig} / {n_elig} rows with Delta_cat < -0.10 (A5; raw {ok_r} / "
      f"{len(HIW.HUD)}, the other {len(HIW.HUD) - n_elig} are NOT LOW by rule); planted D_T = D_cat: DOES NOT RESCUE {ok_n} / {n_low} "
      f"eligible [{'BITES' if ok_r_elig == n_elig and ok_n == n_low else 'DOES NOT BITE'}]", m=True)
    a = agc_rule(14.5, 0.7); b2 = agc_rule(30.0, 1.5)
    P(f"M3 AGC 242019 planted 14.5 +- 0.7 -> {a['word']}; 30 +- 1.5 -> {b2['word']} "
      f"[{'BITES' if a['word'] == 'PASSES' and b2['word'] == 'FAILS' else 'DOES NOT BITE'}]", m=True)
    RES["mutate"] = MOUT[1:]
    P(f"\nruntime {time.time() - T0:.0f} s")
    json.dump(RES, open(os.path.join(HERE, "trg1.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, "trg1.out"), "w").write("\n".join(OUT) + "\n")
    open(os.path.join(HERE, "trg1_MUTATE.out"), "w").write("\n".join(MOUT) + "\n")
