#!/usr/bin/env python3
"""HSB1 addendum A2 (ADDENDUM_A2_CRITERIA.md): G13a's hydrostatic-free LCDM route, graded on eRASS1's weak-lensing
mass calibration. LCDM's M500 per cluster = eRASS1's catalogue M500 (from its R500 at 500 rho_c of h 0.70, Omega_m 0.30,
GS3), carried into each h cell as the harness carries R500 (x qd), times q, the WL mass-scale factor; q = 1 central,
1 -/+ sigma_M at the ends (hsb1_a2_calib.json, from the fetch Carl's GO allowed). Everything else as HSB1 / LFX1.
    python3 hsb1_a2.py          # jobs (cached in cache_jobs/), then the report
    python3 hsb1_a2.py report
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word."""
import json, math, os, sys, importlib.util, shutil
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
LFXD = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger")
_tmp_lfx = os.path.join(LFXD, "tmp_g13a"); _had = os.path.exists(_tmp_lfx)
spec = importlib.util.spec_from_file_location("lfx1_g13a", os.path.join(LFXD, "lfx1_g13a.py")); L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
if not _had and os.path.isdir(_tmp_lfx) and not os.listdir(_tmp_lfx): os.rmdir(_tmp_lfx)
os.environ["TMPDIR"] = os.path.join(HERE, "tmp"); os.makedirs(os.environ["TMPDIR"], exist_ok=True)
import tempfile; tempfile.tempdir = os.environ["TMPDIR"]
MUTATE = os.environ.get("HSB1_MUTATE") == "1"
_a = "R500 = math.exp(lR); M500 = 500 * rcz"
assert L.DEF.count(_a) == 1
# cat (A1, ZN1's rho_c convention) and cat2 (A2: catalogue convention h-cell, Omega_m 0.30, times q)
L.DEF = L.DEF.replace(_a, 'rcc = 3 * (100 * h * 1e3 / MPCE) ** 2 / (8 * math.pi * GE) * (0.30 * (1 + z) ** 3 + 0.70)\n'
                      '    R500 = (R5c * (rcc / rcz * _LFX1["q"]) ** (1 / 3) if _LFX1.get("cat2") else (R5c if _LFX1.get("cat") else math.exp(lR))); M500 = 500 * rcz')
L.CJ = os.path.join(HERE, "cache_a2"); os.makedirs(L.CJ, exist_ok=True)
C = json.load(open(os.path.join(HERE, "hsb1_a2_calib.json")))
SIG = C["sigma_M"]; QPL = 1 - SIG / 2
J = {"A2C": dict(L.BASE, cat2=True, q=1.0), "A2L": dict(L.BASE, cat2=True, q=1 - SIG), "A2H": dict(L.BASE, cat2=True, q=1 + SIG),
     "A2P": dict(L.BASE, cat2=True, q=QPL), "CAT": dict(L.BASE, cat=True)}
L.JOBS.update(J); L.JOBS["OFF"] = dict(L.BASE, mode="off"); L.JOBS["K0PRI"] = dict(L.BASE)
FSS, HH, FEET = L.FSS, L.HH, L.FEET2
OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)
if __name__ == "__main__":
    NJ = ["OFF", "K0PRI"] + list(J)
    if sys.argv[1:] != ["report"]:
        for n in NJ:
            for fs in FSS: L.job(n, fs)
    R = {(n, fs): L.job(n, fs, run_ok=False) for n in NJ for fs in FSS}
    if any(v is None for v in R.values()): raise SystemExit("jobs missing")
    zc = lambda n, fs, ft, h: R[(n, fs)]["cells"][ft][h]["G-OUT-M3"]
    say("HSB1 A2: G13a's hydrostatic-free LCDM route on eRASS1's weak-lensing mass calibration (Carl's GO, 2026-12-08)")
    say(f"kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word. sigma_M {SIG} (mass scale, 1 sigma); planted q {QPL}")
    # K0: LFX1's PRI and OFF, and A1's CAT, unchanged by the new substitution
    LC = os.path.join(LFXD, "cache_g13a"); dev = 0.0
    for mine, f in (("K0PRI", os.path.join(LC, "PRI_%s.json")), ("OFF", os.path.join(LC, "OFF_%s.json"))):
        for fs in FSS:
            T = json.load(open(f % fs))["cells"]
            for ft in FEET:
                for h in HH:
                    for k, v in T[ft][h].items(): dev = max(dev, abs(R[(mine, fs)]["cells"][ft][h][k]["Z"] - v["Z"]))
    for fs in FSS:
        T = json.load(open(os.path.join(HERE, "cache_jobs", f"CAT_{fs}.json")))["cells"]
        for ft in FEET:
            for h in HH:
                for k, v in T[ft][h].items(): dev = max(dev, abs(R[("CAT", fs)]["cells"][ft][h][k]["Z"] - v["Z"]))
    K0 = dev <= 1e-9
    say(f"K0 LFX1's PRI and OFF, and A1's CAT, reproduced under A2's substitution, every key/cell/foot: max |dZ| {dev:.1e}: {'PASS' if K0 else 'FAIL'}")
    def word(n, ft): return "PASSES" if any(all(abs(zc(n, fs, ft, h)["Z"]) <= 2 for h in HH) for fs in FSS) else "FAILS"
    W = {}; say(""); say("G-OUT-M3 Z, h0672/h0686, f* 0.034 | f* 0.0615:")
    for n, lab in (("OFF", "form B (no hydrostatic input)"), ("A2C", "LCDM eRASS1 WL M500, q 1 (central)"), ("A2L", f"LCDM q {1 - SIG:.4f} (low end)"),
                   ("A2H", f"LCDM q {1 + SIG:.4f} (high end)"), ("CAT", "A1 WLCAT, ZN1's rho_c (information; MUTATE base)")):
        W[n] = {}
        for ft in FEET:
            W[n][ft] = word(n, ft); say(f"  {lab:46s} {ft:9s}: " + " | ".join("/".join(f"{zc(n, fs, ft, h)['Z']:+.3f}" for h in HH) for fs in FSS) + f" -> {W[n][ft]}")
    def lfl(ft):
        if len({W[n][ft] for n in ("A2C", "A2L", "A2H")}) > 1: return "CANNOT BE DECIDED WITH DATA IN HAND"
        return {("FAILS", "FAILS"): "SHARED FAIL", ("FAILS", "PASSES"): "FORM B ONLY", ("PASSES", "PASSES"): "BOTH PASS", ("PASSES", "FAILS"): "LCDM ONLY"}[(W["OFF"][ft], W["A2C"][ft])]
    LFL = {ft: lfl(ft) for ft in FEET}
    # planted q: A := LCDM pred at q planted; the scan must recover it
    Zp = lambda n: max(abs((zc(n, fs, ft, h)["pred"] - zc("A2P", fs, ft, h)["pred"]) / zc("A2P", fs, ft, h)["s"]) for fs in FSS for ft in FEET for h in HH)
    scan = {n: Zp(n) for n in ("A2L", "A2C", "A2H", "A2P")}; best = min(scan, key=scan.get)
    PLOK = best == "A2P" and scan["A2P"] == 0 and min(v for n, v in scan.items() if n != "A2P") > 0.1
    say(""); say("PLANTED q: max |Z| against the planted A " + ", ".join(f"{n} {v:.2f}" for n, v in scan.items()) + f"; recovered {best}: {'PASS' if PLOK else 'FAIL'}")
    # MUTATE: the catalogue's rho_c convention dropped (= A1's CAT) must move Z in the h0686 cell by > 0.3
    mz = min(abs(zc("CAT", fs, ft, "h0686")["Z"] - zc("A2C", fs, ft, "h0686")["Z"]) for fs in FSS for ft in FEET)
    MUOK = mz > 0.3; say(f"MUTATE (catalogue convention dropped -> A1's CAT): min |dZ| at h0686 {mz:.3f} (> 0.3): {'PASS (bites)' if MUOK else 'FAIL'}")
    ok = K0 and PLOK and MUOK
    if MUTATE: LFL = {ft: ("BOTH PASS" if v != "BOTH PASS" else "SHARED FAIL") for ft, v in LFL.items()}
    say(""); say("ROW G13a like for like, hydrostatic-free route on eRASS1's WL calibration (A2, graded): " + "; ".join(f"{ft}: {LFL[ft]}" for ft in FEET) + ("" if ok else " [CONTROL FAIL: NOT COMPUTED]"))
    say("beside it, unchanged: record-only (A1) CANNOT BE DECIDED WITH DATA IN HAND; set D (information) the same; form B's own word " + "; ".join(f"{ft} {W['OFF'][ft]}" for ft in FEET))
    tag = "_MUTATE" if MUTATE else ""
    open(os.path.join(HERE, f"hsb1_a2{tag}.out"), "w").write("\n".join(OUT) + "\n")
    json.dump(dict(calib=C, words=W, like_for_like=LFL, controls=dict(K0=dev, planted=scan, mutate=mz, ok=ok), cells={f"{n}|{fs}": R[(n, fs)]["cells"] for n in NJ for fs in FSS}, cfg={n: L.JOBS[n] for n in NJ}),
              open(os.path.join(HERE, f"hsb1_a2{tag}.json"), "w"), indent=1, default=float)
    shutil.rmtree(os.environ["TMPDIR"], ignore_errors=True)
    sys.exit(0 if ok else 1)
