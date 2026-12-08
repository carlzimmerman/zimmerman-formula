#!/usr/bin/env python3
"""HSB1: G13a (G-OUT-M3, |Z| <= 2) like for like at the MEASURED hydrostatic bias (HSB1_CRITERIA.md).
Drives LFX1's G13a harness (closure_2026_12_08/LFX1_like_for_like_fail_ledger/lfx1_g13a.py, read-only, imported) with
its own cache here. Only LCDM's FGAS relation (Lovisari+2015, hydrostatic M500 and Mgas500 within hydrostatic R500)
carries hydrostatic masses into G-OUT-M3; form B's side carries none (criteria, section "Where hydrostatic masses
enter"), so form B's Z is read from the injection-off job and is the same at every b.
Conventions (frozen):
  MO (mass only, LFX1's): log M500 shifts by -log10(1-b): hse_eff = (1-b)
  RC (radius-consistent, primary): Lovisari's Mgas500 was measured inside the hydrostatic R500, so the true-R500 gas
     is larger by (1-b)^(-s/3), s = 1.19 (GS4's X-COP slope): hse_eff = (1-b)^(1 - slope*s/3)
  WLCAT (information): LCDM's M500 from eRASS1's own (WL-calibrated) R500, no hydrostatic mass anywhere.
    python3 hsb1.py          # every job (cached in cache_jobs/), then the report
    python3 hsb1.py report   # report from the cache only
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word."""
import json, math, os, sys, importlib.util, shutil
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
LFXD = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger")
_tmp_lfx = os.path.join(LFXD, "tmp_g13a"); _had = os.path.exists(_tmp_lfx)
spec = importlib.util.spec_from_file_location("lfx1_g13a", os.path.join(LFXD, "lfx1_g13a.py")); L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
if not _had and os.path.isdir(_tmp_lfx) and not os.listdir(_tmp_lfx): os.rmdir(_tmp_lfx)
os.environ["TMPDIR"] = os.path.join(HERE, "tmp"); os.makedirs(os.environ["TMPDIR"], exist_ok=True)
import tempfile; tempfile.tempdir = os.environ["TMPDIR"]
import numpy as np
MUTATE = os.environ.get("HSB1_MUTATE") == "1"
# the WLCAT mode: one text substitution in LFX1's injection, asserted once
_a = "R500 = math.exp(lR); M500 = 500 * rcz"
assert L.DEF.count(_a) == 1
L.DEF = L.DEF.replace(_a, 'R500 = (R5c if _LFX1.get("cat") else math.exp(lR)); M500 = 500 * rcz')
L.CJ = os.path.join(HERE, "cache_jobs"); os.makedirs(L.CJ, exist_ok=True)
CR = json.load(open(os.path.join(HERE, "hsb1_bias.json")))       # frozen literature compilation (criteria)
B0, BLO, BHI, BPL = CR["central"], CR["low"], CR["high"], CR["planted"]
SLOPE, S = L.FG["slope"], 1.19
P_RC = 1 - SLOPE * S / 3
def hse(omb, conv): return omb if conv == "MO" else omb ** P_RC
J = {
    "K0PRI": dict(L.BASE),                                  # = LFX1 PRI, reproduces (1-b) = 1
    "K0HSE": dict(L.BASE, hse=0.8),                          # = LFX1 HSE, reproduces (1-b) = 0.8 (MO)
    "RCC": dict(L.BASE, hse=hse(B0, "RC")), "RCL": dict(L.BASE, hse=hse(BLO, "RC")), "RCH": dict(L.BASE, hse=hse(BHI, "RC")),
    "MOC": dict(L.BASE, hse=hse(B0, "MO")),
    "PLT": dict(L.BASE, hse=hse(BPL, "RC")),                 # planted b (its pred becomes the planted A)
    "CAT": dict(L.BASE, cat=True),                           # WLCAT, information
    "MUTC": dict(L.BASE, hse=1 / hse(B0, "RC")),             # MUTATE: bias applied the wrong way
    # addendum A1: record-only central and the grid 1.0 (K0PRI), 0.9, 0.85 (RCL), 0.8, 0.7, all RC
    "RRC": dict(L.BASE, hse=hse(CR["record_only_A1"]["central"], "RC")),
    "G90": dict(L.BASE, hse=hse(0.9, "RC")), "G80": dict(L.BASE, hse=hse(0.8, "RC")), "G70": dict(L.BASE, hse=hse(0.7, "RC")),
}
L.JOBS.update(J); L.JOBS["OFF"] = dict(L.BASE, mode="off")
FSS, HH, FEET = L.FSS, L.HH, L.FEET2
OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)
if __name__ == "__main__":
    if sys.argv[1:] != ["report"]:
        for n in ["OFF"] + list(J):
            for fs in FSS:
                O = L.job(n, fs); print(f"[job {n} f* {fs}] canonical M3 Z " + " ".join(f"{O['cells']['canonical'][h]['G-OUT-M3']['Z']:+.4f}" for h in HH), flush=True)
    R = {(n, fs): L.job(n, fs, run_ok=False) for n in ["OFF"] + list(J) for fs in FSS}
    if any(v is None for v in R.values()): raise SystemExit("jobs missing")
    zc = lambda n, fs, ft, h: R[(n, fs)]["cells"][ft][h]["G-OUT-M3"]
    say("HSB1: G13a (G-OUT-M3, 109 eRASS1 clusters, KiDS-1000 shear) at the measured hydrostatic bias; LFX1's harness, read-only")
    say(f"kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word. (1-b): central {B0}, range {BLO}-{BHI}; RC exponent {P_RC:.4f} (slope {SLOPE:.5f}, s {S})")
    # ---- K0: LFX1 exactly
    LC = os.path.join(LFXD, "cache_g13a"); dev = 0.0
    for mine, theirs in (("K0PRI", "PRI"), ("K0HSE", "HSE"), ("OFF", "OFF")):
        for fs in FSS:
            T = json.load(open(os.path.join(LC, f"{theirs}_{fs}.json")))["cells"]
            for ft in FEET:
                for h in HH:
                    for k, v in T[ft][h].items(): dev = max(dev, abs(R[(mine, fs)]["cells"][ft][h][k]["Z"] - v["Z"]), abs(R[(mine, fs)]["cells"][ft][h][k]["pred"] - v["pred"]))
    K0 = dev <= 1e-9
    say(f"K0 reproduce LFX1 (PRI (1-b) 1, HSE (1-b) 0.8, OFF), every key/cell/foot: max |dZ|,|dpred| {dev:.1e} (line 1e-9): {'PASS' if K0 else 'FAIL'}")
    say("  LFX1's G-OUT-M3 Z reproduced: " + "; ".join(f"{n} {ft} " + "/".join(f"{zc(n, '0.034', ft, h)['Z']:+.3f}" for h in HH) for n in ("K0PRI", "K0HSE") for ft in FEET))
    def word(n, ft): return "PASSES" if any(all(abs(zc(n, fs, ft, h)["Z"]) <= 2 for h in HH) for fs in FSS) else "FAILS"
    W = {}; say(""); say("G-OUT-M3 Z, both h cells (h0672/h0686), f* 0.034 | f* 0.0615:")
    rows = [("OFF", "form B (no hydrostatic input; same at every b)"), ("K0PRI", "LCDM (1-b) 1"), ("K0HSE", "LCDM (1-b) 0.8 MO (LFX1)"),
            ("RCC", f"LCDM (1-b) {B0} RC central (PRIMARY)"), ("RCL", f"LCDM (1-b) {BLO} RC low end"), ("RCH", f"LCDM (1-b) {BHI} RC high end"),
            ("MOC", f"LCDM (1-b) {B0} MO (information)"), ("CAT", "LCDM M500 from eRASS1's WL-calibrated R500 (information)")]
    for n, lab in rows:
        W[n] = {}
        for ft in FEET:
            W[n][ft] = word(n, ft)
            say(f"  {lab:52s} {ft:9s}: " + " | ".join("/".join(f"{zc(n, fs, ft, h)['Z']:+.3f}" for h in HH) for fs in FSS) + f" -> {W[n][ft]}")
    # ---- words
    def lfl(ft):
        if W["OFF"][ft] == "PASSES": fb = "PASS"
        else: fb = "FAIL"
        ends = {W[n][ft] for n in ("RCC", "RCL", "RCH")}
        if len(ends) > 1: return "CANNOT BE DECIDED WITH DATA IN HAND"
        l = W["RCC"][ft]
        return {("FAIL", "FAILS"): "SHARED FAIL", ("FAIL", "PASSES"): "FORM B ONLY", ("PASS", "PASSES"): "BOTH PASS", ("PASS", "FAILS"): "LCDM ONLY"}[(fb, l)]
    LFL = {ft: lfl(ft) for ft in FEET}
    # ---- addendum A1: record-only set and the grid
    say(""); say("ADDENDUM A1 (record-only (1-b) set, central %s range %s-%s; grid RC):" % (CR["record_only_A1"]["central"], CR["record_only_A1"]["low"], CR["record_only_A1"]["high"]))
    for n, lab in (("K0PRI", "1.0"), ("G90", "0.9"), ("RCL", "0.85"), ("G80", "0.8"), ("G70", "0.7"), ("RRC", "0.925 record-only central")):
        W[n] = {ft: word(n, ft) for ft in FEET}
        say(f"  LCDM (1-b) {lab:28s} RC: " + "; ".join(f"{ft} " + " | ".join("/".join(f"{zc(n, fs, ft, h)['Z']:+.3f}" for h in HH) for fs in FSS) + f" -> {W[n][ft]}" for ft in FEET))
    say("  form B at every grid point: " + "; ".join(f"{ft} {W['OFF'][ft]}" for ft in FEET) + " (no hydrostatic input)")
    def lfl_rec(ft):
        if len({W[n][ft] for n in ("RRC", "RCL", "RCH")}) > 1: return "CANNOT BE DECIDED WITH DATA IN HAND"
        return {("FAILS", "FAILS"): "SHARED FAIL", ("FAILS", "PASSES"): "FORM B ONLY", ("PASSES", "PASSES"): "BOTH PASS", ("PASSES", "FAILS"): "LCDM ONLY"}[(W["OFF"][ft], W["RRC"][ft])]
    LFLR = {ft: lfl_rec(ft) for ft in FEET}
    say("  G13a like for like, record-only set (graded if no GO from Carl): " + "; ".join(f"{ft}: {LFLR[ft]}" for ft in FEET))
    # ---- planted b: A := LCDM pred at planted (1-b); the scan must read Z = 0 there and the word PASSES there
    Zp = lambda n: max(abs((zc(n, fs, ft, h)["pred"] - zc("PLT", fs, ft, h)["pred"]) / zc("PLT", fs, ft, h)["s"]) for fs in FSS for ft in FEET for h in HH)
    scan = {n: Zp(n) for n in ("K0PRI", "RCH", "RCC", "RCL", "K0HSE", "PLT")}
    best = min(scan, key=scan.get); PLOK = best == "PLT" and scan["PLT"] == 0 and min(v for n, v in scan.items() if n != "PLT") > 0.2
    say(""); say(f"PLANTED (1-b) {BPL} (A := its LCDM pred): max |Z| against the planted A per job " + ", ".join(f"{n} {v:.2f}" for n, v in scan.items()) + f"; recovered {best}: {'PASS' if PLOK else 'FAIL'}")
    mz = [(zc("MUTC", fs, ft, h)["Z"] - zc("K0PRI", fs, ft, h)["Z"]) * (zc("RCC", fs, ft, h)["Z"] - zc("K0PRI", fs, ft, h)["Z"]) for fs in FSS for ft in FEET for h in HH]
    MUOK = all(x < 0 for x in mz)  # restored (lost in a pre-freeze edit; the run of the frozen text stopped here, D1)
    say(f"MUTATE (bias applied the wrong way, hse 1/(1-b)): opposite shift in every cell: {'PASS (bites)' if MUOK else 'FAIL'}; MUTC canonical f* 0.034 Z " + "/".join(f"{zc('MUTC', '0.034', 'canonical', h)['Z']:+.3f}" for h in HH))
    ok = K0 and PLOK and MUOK
    if MUTATE:
        LFL = {ft: ("BOTH PASS" if v != "BOTH PASS" else "SHARED FAIL") for ft, v in LFL.items()}; LFLR = {ft: ("BOTH PASS" if v != "BOTH PASS" else "SHARED FAIL") for ft, v in LFLR.items()}
    say(""); say("ROW G13a like for like at the measured (1-b): " + "; ".join(f"{ft}: {LFL[ft]}" for ft in FEET) + ("" if ok else " [CONTROL FAIL: NOT COMPUTED]"))
    say("ROW G13a like for like, record-only set (A1): " + "; ".join(f"{ft}: {LFLR[ft]}" for ft in FEET) + ("" if ok else " [CONTROL FAIL: NOT COMPUTED]"))
    say("form B's own G13a word at the measured b: " + "; ".join(f"{ft}: {W['OFF'][ft]}" for ft in FEET) + " (no hydrostatic input; unchanged)")
    RJ = dict(like_for_like_record_only=LFLR, bias=CR, p_rc=P_RC, words=W, like_for_like=LFL, controls=dict(K0=dev, planted=scan, mutate=MUOK, ok=ok), mutate_env=MUTATE,
              cells={f"{n}|{fs}": R[(n, fs)]["cells"] for n in ["OFF"] + list(J) for fs in FSS}, cfg={n: L.JOBS[n] for n in ["OFF"] + list(J)})
    tag = "_MUTATE" if MUTATE else ""
    open(os.path.join(HERE, f"hsb1{tag}.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RJ, open(os.path.join(HERE, f"hsb1{tag}.json"), "w"), indent=1, default=float)
    shutil.rmtree(os.environ["TMPDIR"], ignore_errors=True)
    sys.exit(0 if ok else 1)
