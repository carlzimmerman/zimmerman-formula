#!/usr/bin/env python3
"""MWK3: G12 along the disc-scale-length family at fixed local column (MWH1 shape E, Sigma0 33.06), form B's law,
against RKZ5's vertical discs. Criteria: FROZEN_CRITERIA.md (committed alone, 89ebe61f43; sha256 pinned below).

  python3 -B mwk3.py build <bulge> <Rd>     bulge V or Li; MWK2's route (MWH1's tab route, form B's law) with shape E's
                                            R_d passed through MWC1's make_comp name -> build/tab_<tag>.json + side_<tag>.json
  python3 -B mwk3.py run                    the 36 builds (3 at a time, nice 10), then grade
  python3 -B mwk3.py grade                  controls C1-C4, twins, words -> mwk3.out / mwk3.json
  MWK3_MUTATE=1 python3 -B mwk3.py mutate   R_d override skipped for (V, 2.0) and (V, 3.0); C3 must FAIL -> mwk3_MUTATE.out

kappa = 1/2 and 5.41 FITTED; footings never pooled; rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import contextlib, hashlib, importlib.util, io, json, math, os, subprocess, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CRIT = os.path.join(HERE, "FROZEN_CRITERIA.md")
CRIT_SHA = "938ff308bf022be53944131f16ed194e15a9fe7de96c7b00f046a78d068156e7"
MWK2D = os.path.join(ROOT, "closure_2026_12_07/MWK2_census_corners_on_the_law")
BUILD = os.path.join(HERE, "build")
SIGMA0 = 33.062855103266195
MB = {"V": 15621044951.91019, "Li": 6980807453.416149}          # H3's and H1's Mb (mwh1_inputs.json)
GRID = [round(1.6 + 0.1 * i, 1) for i in range(17)]               # 1.6 .. 3.2
RDS = GRID + [2.64]
MCM = 5.43e10
FOOTS = ("canonical", "alt")
RKZ5_RMV_E1 = {("canonical", "V"): (2.10, 0.05), ("canonical", "Li"): (2.03, 0.03), ("alt", "V"): (2.16, 0.05), ("alt", "Li"): (2.06, 0.03)}
RKZ5_RMV_E2 = {("canonical", "V"): (2.12, 0.05), ("canonical", "Li"): (2.04, 0.03), ("alt", "V"): (2.17, 0.05), ("alt", "Li"): (2.07, 0.03)}
RKZ5_HALO_E1 = {"V": (2.22, 0.05), "Li": (2.08, 0.03)}
STARS = (2.64, 0.13)
RKZ5_MASS = {("V", 1.8): 7.70, ("V", 2.0): 6.38, ("V", 2.2): 5.60, ("V", 2.64): 4.70,
             ("Li", 1.8): 6.83, ("Li", 2.0): 5.52, ("Li", 2.4): 4.23, ("Li", 2.64): 3.84}
MUT = os.environ.get("MWK3_MUTATE") == "1"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def tag_of(b, rd, mut=False):
    return f"E{b}_{rd:.2f}" + ("_MUT" if mut else "")


def mwk2():
    spec = importlib.util.spec_from_file_location("mwk2_ro", os.path.join(MWK2D, "mwk2.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------------ build
def build(b, rd, mut=False):
    K2 = mwk2()
    sys.path.insert(0, K2.MWC1R)
    import mwc1_common as M
    sys.path.insert(0, K2.MWH1R)
    import mwh1_shapes as SH
    IN = json.load(open(os.path.join(K2.MWH1R, "mwh1_inputs.json")))["census"]
    M.CENSUS = {k: (v["M"], v["err"]) for k, v in IN.items()}
    M.SPEC = {k: v["spec"] for k, v in IN.items()}
    mass = SH.disc_mass("E", SIGMA0, Rd=rd) + MB[b]
    tag = tag_of(b, rd, mut)
    M.CENSUS[tag] = (mass, 0.001 * mass)
    M.SPEC[tag] = {"kind": "comp", "disc": "E", "Sigma0": SIGMA0, "Mb": MB[b]}
    if not mut:
        _mc = SH.make_comp
        M.make_comp = lambda disc, S0, Mb: _mc(disc, S0, Mb, Rd=rd)    # criteria section 1: R_d through the name
    os.makedirs(BUILD, exist_ok=True)
    M.HERE = M.HERE_RUN = BUILD
    M.set_tag(tag)
    sys.modules["mws1_common"] = M
    for k in ("MWS1_MUTATE", "CFG553_MUTATE", "CFG532_MUTATE", "KAP1_MUTATE", "MWB1_MUTATE", "LFL1_MUTATE"):
        os.environ.pop(k, None)
    M.PATCHES["cfg514_directional.py"] = (K2.OLD, K2.NEW)              # form B's law (MWK2's substitution)
    M.install()
    src = M._open(os.path.join(K2.MWS1R, "mws1_tab.py")).read()
    fake = os.path.join(BUILD, "mws1_tab.py")
    assert os.path.abspath(os.path.join(os.path.dirname(fake), "..", "..", "..")) == ROOT
    sys.argv = [os.path.basename(fake), tag]
    code = 0
    with contextlib.redirect_stdout(io.StringIO()):
        try:
            exec(compile(src, f"mws1_tab.py[MWK3 {tag}]", "exec"), {"__file__": fake, "__name__": "__main__"})
        except SystemExit as e:
            code = e.code or 0
    side = dict(tag=tag, bulge=b, Rd=rd, M=mass, mutate=mut, norm=M._CACHE.get("norm"), Mg_mcm=M._CACHE.get("Mg_mcm"),
                Mg_shape=M._CACHE.get("Mg_shape"), patched=list(M.PATCH_LOG))
    side["column_ratio"] = (mass / MCM) * side["Mg_mcm"] / side["Mg_shape"]
    json.dump(side, open(os.path.join(BUILD, f"side_{tag}.json"), "w"), indent=1)
    law = "cfg514_directional.py" in M.PATCH_LOG
    print(f"MWK3 build {tag}: M {mass:.4e}; column ratio {side['column_ratio']:.5f}; law {law}; patched {M.PATCH_LOG}; exit {code}", flush=True)
    if not law:
        raise SystemExit("build without form B's law")
    return 0


# ------------------------------------------------------------------ analysis helpers
def parabola(x, y):
    i = int(np.argmin(y))
    if i == 0 or i == len(y) - 1:
        return None
    h = x[i + 1] - x[i]; d2 = y[i + 1] - 2 * y[i] + y[i - 1]
    a = d2 / (2 * h * h)
    xv = x[i] - h * (y[i + 1] - y[i - 1]) / (2 * d2)
    return dict(R=float(xv), sigma=float(1 / math.sqrt(a)) if a > 0 else float("nan"), i_min=i, chi2_min=float(y[i]))


def disc_word(z):
    if abs(z) <= 2:
        return "SAME DISC"
    if abs(z) <= 3:
        return "TENSION"
    return "DIFFERENT DISC"


def g12_at(K2, x, deltas, excls, r):
    d = float(np.interp(r, x, deltas))
    j = int(np.argmin(np.abs(np.array(x) - r)))
    return K2.word({"excl": excls[j], "delta": d}), d


def grade():
    LOG = []

    def P(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

    K2 = mwk2()
    ok_c = sha(CRIT) == CRIT_SHA
    P("MWK3: G12 along the disc-scale-length family at fixed local column (shape E, Sigma0 33.06), form B's law, against RKZ5's vertical discs")
    P(f"criteria FROZEN_CRITERIA.md sha256 {sha(CRIT)[:16]} ({'matches' if ok_c else 'MISMATCH'}); mwk3.py sha256 {sha(os.path.abspath(__file__))[:16]}; mwk2.py sha256 {sha(os.path.join(MWK2D, 'mwk2.py'))[:16]}")
    P("kappa = 1/2 and 5.41 FITTED; footings never pooled; rule 6 and P9 stay ADOPTED. Self-built curve. Point convention. Adopts nothing; no gate word changes.")
    if not ok_c:
        raise SystemExit("criteria sha mismatch")
    for k in ("MWB1_MUTATE", "LFL1_MUTATE"):
        os.environ.pop(k, None)
    MW = K2.load("mwb1_score", K2.MWB1_PY); LF = K2.load("lfl1_score", K2.LFL1_PY)
    A = json.load(open(K2.SB1)); AD = json.load(open(K2.MWD1))
    tabs, sides = {}, {}
    for b in MB:
        for rd in RDS:
            t = tag_of(b, rd)
            tabs[t] = json.load(open(os.path.join(BUILD, f"tab_{t}.json"))); sides[t] = json.load(open(os.path.join(BUILD, f"side_{t}.json")))
    P("tables (sha256 prefix): " + ", ".join(f"{t} {sha(os.path.join(BUILD, f'tab_{t}.json'))[:8]}" for t in tabs))
    C = {}
    # C1
    ref = json.load(open(os.path.join(MWK2D, "law", "tab_QH3.json")))
    m1 = max(K2.maxrel(tabs["EV_2.64"]["predictions"], ref["predictions"])[0], K2.maxrel(tabs["EV_2.64"]["bands"], ref["bands"])[0])
    R = {t: K2.g12(MW, LF, tabs[t], A)[0] for t in tabs}
    k2j = json.load(open(os.path.join(MWK2D, "mwk2.json")))["scores"]["law"]["QH3"]
    dd = max(abs(R["EV_2.64"][f]["delta"] - k2j[f]["delta"]) for f in FOOTS)
    C["C1"] = m1 <= 1e-12 and dd <= 1e-9
    P(f"C1 (V, 2.64) = MWK2 law QH3: table max rel dev {m1:.1e}; Delta max |dev| {dd:.1e} -> {'PASS' if C['C1'] else 'FAIL'}")
    # C2
    c2 = max(abs(sides[tag_of(b, rd)]["M"] / 1e10 - m) for (b, rd), m in RKZ5_MASS.items())
    C["C2"] = c2 <= 0.0051
    P(f"C2 masses vs RKZ5 (8 points): max |dev| {c2:.4f}e10 (line 0.0051) -> {'PASS' if C['C2'] else 'FAIL'}   "
      + ", ".join(f"{b} {rd}: {sides[tag_of(b, rd)]['M'] / 1e10:.3f}" for (b, rd) in RKZ5_MASS))
    # C3
    cr = [sides[t]["column_ratio"] for t in tabs]
    C["C3"] = all(abs(c - 1) <= 0.01 for c in cr)
    P(f"C3 column held (M / 5.43e10 x Mg_mcm / Mg_shape): {min(cr):.5f} .. {max(cr):.5f} (line 1 %) -> {'PASS' if C['C3'] else 'FAIL'}")
    # C4
    c4 = True
    for b in MB:
        for f in FOOTS:
            v = [tabs[tag_of(b, rd)]["predictions"][f]["RMv"]["B1_s1"]["P2"]["Vc_R0"] for rd in GRID]
            c4 &= all(v[i] > v[i + 1] for i in range(len(v) - 1))
    C["C4"] = c4
    P(f"C4 RM-v Vc(R0) at s1 falls strictly with R_d (each bulge and footing) -> {'PASS' if c4 else 'FAIL'}")
    controls_ok = all(C.values())
    P("controls: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in C.items()) + f" -> {'ALL PASS' if controls_ok else 'NOT ALL PASS'}")

    # twins: truth from tag (V, 2.2)
    t22 = tag_of("V", 2.2)
    S22 = MW.Sealed(tabs[t22]); H22 = LF.Halo(S22); mid = len(S22.sg) // 2
    c = A["curve"]; Rm = np.array(c["R"], float); R0 = float(A["R0_kpc"]); Reff = Rm * 8.122 / R0
    keep = (Reff >= S22.Rc[0]) & (Reff <= S22.Rc[-1])
    iM = [round(m / 1e10) for m in LF.MASSES].index(101)
    twins = {}
    for name in ("T-R", "T-H"):
        res = {}
        for f in FOOTS:
            truth = (S22.curve("RMv", f, Reff[keep]) if name == "T-R" else H22.curve(str(iM), f, Reff[keep]))[mid]
            As = {"R0_kpc": R0, "curve": {"R": list(Rm[keep]), "V": list(truth), "sigma_stat": list(np.array(c["sigma_stat"], float)[keep]),
                                          "norm_frac": float(c.get("norm_frac", 0.0)), "R_stretch_frac": float(c.get("R_stretch_frac", 0.0))}}
            key = "chi2_F" if name == "T-R" else "chi2_L_best"
            y = [K2.g12(MW, LF, tabs[tag_of("V", rd)], As)[0][f][key] for rd in GRID]
            pb = parabola(np.array(GRID), np.array(y))
            ok = pb is not None and abs(pb["R"] - 2.2) <= 0.1
            res[f] = dict(parabola=pb, ok=bool(ok))
        twins[name] = res
        P(f"twin {name} (truth = {'form B RM-v' if name == 'T-R' else 'predicted halo 1.01e12'} of (V, 2.2), graded along V): "
          + "; ".join(f"[{f}] " + (f"R_rot {res[f]['parabola']['R']:.3f} +- {res[f]['parabola']['sigma']:.3f}" if res[f]["parabola"] else "UNBOUNDED") for f in FOOTS)
          + f" -> {'PASS' if all(r['ok'] for r in res.values()) else 'FAIL'}" + ("" if name == "T-R" else " (information)"))
    twins_ok = all(r["ok"] for r in twins["T-R"].values())

    # per-tag table
    P("")
    P("== G12 along the family (SB1, point convention). Delta = chi2_halo_best - chi2_formB")
    out = dict(controls=C, controls_ok=controls_ok, twins=twins, twins_ok=twins_ok, scores={t: R[t] for t in R}, sides=sides, words={})
    x = np.array(GRID)
    for b in MB:
        for f in FOOTS:
            rows = [R[tag_of(b, rd)][f] for rd in GRID]
            P(f"  [{f}] bulge {b}: " + "; ".join(f"{rd:.1f} M {sides[tag_of(b, rd)]['M'] / 1e10:.2f} chi2F {r['chi2_F']:.1f} halo {r['chi2_L_best']:.1f} D {r['delta']:+.1f} {r['word'][:4]}{'*' if r['excl'] else ''}"
                                                for rd, r in zip(GRID, rows)))
            r264 = R[tag_of(b, 2.64)][f]
            P(f"  [{f}] bulge {b}: at 2.64: chi2F {r264['chi2_F']:.2f}, halo {r264['chi2_L_best']:.2f}, Delta {r264['delta']:+.2f} {r264['word']} excluded {r264['excl']}")
    P("  (* = an MWB1 row EXCLUDED)")
    P("")
    P("== rotation discs and lane words")
    for f in FOOTS:
        for b in MB:
            rows = [R[tag_of(b, rd)][f] for rd in GRID]
            yF = np.array([r["chi2_F"] for r in rows]); yL = np.array([r["chi2_L_best"] for r in rows])
            dl = [r["delta"] for r in rows]; ex = [r["excl"] for r in rows]
            pF, pL = parabola(x, yF), parabola(x, yL)
            rv, sv = RKZ5_RMV_E1[(f, b)]
            wv, dv = g12_at(K2, list(x), dl, ex, rv)
            if pF is None:
                lane = "UNBOUNDED"; z = None
            else:
                z = (pF["R"] - rv) / math.hypot(pF["sigma"], sv); lane = disc_word(z)
            full = f"{lane}; G12 at the vertical disc ({rv:.2f} kpc): {wv} (Delta {dv:+.2f})"
            if not controls_ok:
                full = f"NO VERDICT (CONTROL); as computed: {full}"
            elif not twins_ok:
                full = f"NO VERDICT (TWIN); as computed: {full}"
            pas = [rd for rd, r in zip(GRID, rows) if r["word"] == "PASSES"]
            win = f"{min(pas):.1f}-{max(pas):.1f}" + ("" if len(pas) == round((max(pas) - min(pas)) / 0.1) + 1 else " (not contiguous)") if pas else "none"
            e2v, e2s = RKZ5_RMV_E2[(f, b)]; hv, hs = RKZ5_HALO_E1[b]
            zF2 = (pF["R"] - e2v) / math.hypot(pF["sigma"], e2s) if pF else None
            zS = (pF["R"] - STARS[0]) / math.hypot(pF["sigma"], STARS[1]) if pF else None
            zH = (pL["R"] - hv) / math.hypot(pL["sigma"], hs) if pL else None
            out["words"][f"{f}|{b}"] = dict(word=full, lane=lane, z=z, rot_F=pF, rot_L=pL, vert=(rv, sv), g12_at_vert=wv, delta_at_vert=dv,
                                           z_E2=zF2, z_stars=zS, z_halo=zH, pass_window=win)
            P(f"[{f}] bulge {b}: form B rotation disc " + (f"{pF['R']:.3f} +- {pF['sigma']:.3f} kpc (chi2 min {pF['chi2_min']:.2f})" if pF else "UNBOUNDED")
              + f"; RKZ5 RM-v vertical {rv:.2f} +- {sv:.2f}" + (f"; z {z:+.2f}" if z is not None else ""))
            P(f"[{f}] bulge {b}: LANE WORD: {full}")
            P(f"[{f}] bulge {b}:   beside: halo rotation disc " + (f"{pL['R']:.3f} +- {pL['sigma']:.3f} (chi2 min {pL['chi2_min']:.2f}); vs RKZ5 halo {hv:.2f} +- {hs:.2f}: z {zH:+.2f} ({disc_word(zH)})" if pL else "UNBOUNDED")
              + (f"; form B vs E2 {e2v:.2f}: z {zF2:+.2f} ({disc_word(zF2)}); form B vs star counts 2.64 +- 0.13: z {zS:+.2f}" if pF else "")
              + f"; G12 PASSES window {win}")
    # MWD1 beside
    P("")
    P("== information: MWD1's design-B curve along the family (its distance gates failed: no word)")
    md = {}
    RD1 = {(b, rd): K2.g12(MW, LF, tabs[tag_of(b, rd)], AD)[0] for b in MB for rd in GRID}
    for f in FOOTS:
        for b in MB:
            rows = [RD1[(b, rd)][f] for rd in GRID]
            pF = parabola(x, np.array([r["chi2_F"] for r in rows])); pL = parabola(x, np.array([r["chi2_L_best"] for r in rows]))
            rv = RKZ5_RMV_E1[(f, b)][0]
            wv, dv = g12_at(K2, list(x), [r["delta"] for r in rows], [r["excl"] for r in rows], rv)
            md[f"{f}|{b}"] = dict(rot_F=pF, rot_L=pL, g12_at_vert=wv, delta_at_vert=dv)
            P(f"  [{f}] bulge {b}: form B " + (f"{pF['R']:.3f} +- {pF['sigma']:.3f}" if pF else "UNBOUNDED") + "; halo "
              + (f"{pL['R']:.3f} +- {pL['sigma']:.3f}" if pL else "UNBOUNDED") + f"; G12 rule at {rv:.2f}: {wv} (Delta {dv:+.2f})")
    out["mwd1"] = md
    P("")
    P("Stated: RKZ5's vertical discs are taken from its RESULT (origin b3fe6004c9), E1 primary. The rows fix a combination of extra pull and"
      " scale length (RKZ5); a SAME DISC word says the rotation curve and the vertical rows ask form B for one disc, not that the data favour form B. Adopts nothing.")
    json.dump(out, open(os.path.join(HERE, "mwk3.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mwk3.out"), "w").write("\n".join(LOG) + "\n")
    return 0 if (controls_ok and twins_ok) else 2


def mutate():
    LOG = []
    for rd in (2.0, 3.0):
        p = subprocess.run([sys.executable, "-B", os.path.abspath(__file__), "build", "V", str(rd), "mut"], capture_output=True, text=True)
        LOG.append(p.stdout.strip() or p.stderr[-500:])
    cr = [json.load(open(os.path.join(BUILD, f"side_{tag_of('V', rd, True)}.json")))["column_ratio"] for rd in (2.0, 3.0)]
    c3 = all(abs(c - 1) <= 0.01 for c in cr)
    LOG.append(f"MUTATE (R_d override skipped; shape stays 2.64 while M follows R_d) at (V, 2.0), (V, 3.0): column ratios "
               f"{cr[0]:.4f}, {cr[1]:.4f} -> C3 {'PASS' if c3 else 'FAIL'} -> MUTATE {'DOES NOT BITE' if c3 else 'BITES'}")
    print("\n".join(LOG))
    open(os.path.join(HERE, "mwk3_MUTATE.out"), "w").write("\n".join(LOG) + "\n")
    return 1 if c3 else 0


def run_all():
    jobs = [(b, rd) for b in MB for rd in RDS]
    running = []
    while jobs or running:
        while jobs and len(running) < 3:
            b, rd = jobs.pop(0)
            running.append((b, rd, subprocess.Popen(["nice", "-n", "10", sys.executable, "-B", os.path.abspath(__file__), "build", b, str(rd)],
                                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)))
        b, rd, p = running.pop(0); o, _ = p.communicate()
        last = [l for l in o.splitlines() if l.startswith("MWK3 build")]
        print(last[-1] if last else f"MWK3 build {b} {rd}: NO STATUS LINE (rc {p.returncode})\n{o[-2000:]}", flush=True)
        if p.returncode != 0:
            raise SystemExit(f"build {b} {rd} failed")
    return grade()


if __name__ == "__main__":
    step = sys.argv[1]
    if step == "build":
        mut = len(sys.argv) > 4 and sys.argv[4] == "mut"
        if mut:
            assert MUT, "set MWK3_MUTATE=1"
        sys.exit(build(sys.argv[2], round(float(sys.argv[3]), 2), mut))
    if step == "run":
        sys.exit(run_all())
    if step == "grade":
        sys.exit(grade())
    if step == "mutate":
        assert MUT, "set MWK3_MUTATE=1"
        sys.exit(mutate())
    raise SystemExit(f"unknown step {step}")
