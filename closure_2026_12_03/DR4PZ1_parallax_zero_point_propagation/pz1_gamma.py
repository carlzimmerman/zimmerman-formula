#!/usr/bin/env python3
"""DR4PZ1 information row: gamma-hat of the registered 7,416-pair catalogue with shifted parallaxes (criteria eda2ff84b7, section 2).

Membership fixed.  Each pair's d, s, masses and v_perp are recomputed from the DR4 parallaxes of its two stars (stage A) under
p -> a p + b, with the builder's formulas; the catalogue is run through a byte copy of the frozen pipeline CLI (default seed) placed in
this lane folder (_run/, removed after the runs); catalogues and logs in scratch.  Information only; the registered labels (UNDECIDED both footings) are unchanged; footings never pooled.
kappa = 1/2 and 5.41 FITTED; adopts nothing.  No line here says data confirm, support or rule out a theory.
  caffeinate -i nice -n 17 python3 -I -B pz1_gamma.py --scr <scratch dir>
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, json, os, re, shutil, subprocess, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REG = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
PIPE = "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"
EXT = "real_research/data/widebinaries/dr4_extract/stage_A.npz"
FIT_RE = re.compile(r"^\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)\s+\(chi2/bin=([0-9.]+), bins=(\d+), kappa=([0-9.]+)\)")
COLS = ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "source_id1", "source_id2", "R_chance")
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); a_ = ap.parse_args()
    run = os.path.join(a_.scr, "pz1_gamma_run"); os.makedirs(run, exist_ok=True)
    sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep"))
    import wide_binary_pipeline as wbp  # noqa: E402  (read-only: mass_of_MG, constants)
    sys.path.pop(0)
    q1 = json.load(open(os.path.join(HERE, "pz1_q1.json")))
    c1, s1 = q1["M1"]["c1"], q1["M1"]["s1"]
    SCAN = {"S0": (1.0, 0.0), "S1": (1 / s1, -c1 / s1), "S4": (1.0, 0.044), "S5": (1.0, 0.048), "S6": (1 / 0.991, 0.044 / 0.991)}
    out, R = [], {"criteria_commit": "eda2ff84b7", "registered_sha256": sha(os.path.join(ROOT, REG))}
    P = lambda s="": (print(s, flush=True), out.append(s))
    P("DR4PZ1 gamma-hat of the registered catalogue under parallax shifts (information only; registered labels unchanged). " + HDR)
    assert R["registered_sha256"].startswith("43badf73ec687097")
    rows = list(csv.DictReader(open(os.path.join(ROOT, REG))))
    cat = {k: np.array([float(r[k]) for r in rows]) for k in COLS if not k.startswith("source")}
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    S = np.load(os.path.join(ROOT, EXT)); sid = S["source_id"]; o = np.argsort(sid)
    k1 = o[np.searchsorted(sid[o], sid1)]; k2 = o[np.searchsorted(sid[o], sid2)]
    assert np.all(sid[k1] == sid1) and np.all(sid[k2] == sid2)
    p1, p2 = S["parallax"][k1].astype(float), S["parallax"][k2].astype(float)
    g1, g2 = S["phot_g_mean_mag"][k1].astype(float), S["phot_g_mean_mag"][k2].astype(float)
    del S, sid, o
    dist0 = 0.5 * (1000 / p1 + 1000 / p2)
    th = cat["sep_kAU"] * p1                      # sep_au = 1000/p1 x theta  ->  theta = sep_kAU x p1 (arcsec)
    dpm = cat["v_perp_kms"] * 1000 / (4.74047 * dist0)
    k0 = float(np.max(np.abs(dist0 / cat["d_pc"] - 1)))
    P(f"  {len(rows):,d} pairs; K0 recomputed d_pc vs catalogue: max relative difference {k0:.2e}")
    assert k0 < 1e-9
    os.makedirs(os.path.join(HERE, "_run"), exist_ok=True)
    pipe_copy = os.path.join(HERE, "_run", "wide_binary_pipeline.py"); shutil.copyfile(os.path.join(ROOT, PIPE), pipe_copy)
    assert sha(pipe_copy) == sha(os.path.join(ROOT, PIPE))
    R["pipeline_sha256"] = sha(pipe_copy)
    P(f"  frozen pipeline copied byte for byte to the run folder (sha256 {R['pipeline_sha256'][:16]})")
    res = {}
    for name, (a, b) in SCAN.items():
        q1_, q2_ = a * p1 + b, a * p2 + b
        dist = 0.5 * (1000 / q1_ + 1000 / q2_)
        sep_au = 1000 / q1_ * th
        M1 = wbp.mass_of_MG(g1 - 5 * np.log10(dist / 10)); M2 = wbp.mass_of_MG(g2 - 5 * np.log10(dist / 10))
        vs = 4.74047 * dpm * dist / 1000
        if name == "S0":
            kk = max(float(np.max(np.abs(sep_au / 1e3 / cat["sep_kAU"] - 1))), float(np.max(np.abs(M1 / cat["M1_msun"] - 1))),
                     float(np.max(np.abs(vs / cat["v_perp_kms"] - 1))))
            P(f"  K0 at S0: sep, M1, v_perp max relative difference {kk:.2e}")
            assert kk < 1e-9
        cp = os.path.join(run, f"reg_{name}.csv")
        with open(cp, "w", newline="") as f:
            w = csv.writer(f); w.writerow(COLS)
            for i in range(len(rows)):
                w.writerow([repr(float(sep_au[i] / 1e3)), repr(float(vs[i])), repr(float(M1[i])), repr(float(M2[i])), repr(float(dist[i])),
                            rows[i]["l_gal"], rows[i]["b_gal"], rows[i]["pa_deg"], rows[i]["source_id1"], rows[i]["source_id2"], rows[i]["R_chance"]])
        t1 = time.time()
        r = subprocess.run([sys.executable, "-B", pipe_copy, "--catalog", cp], cwd=run, capture_output=True, text=True,
                           env=dict(os.environ, OMP_NUM_THREADS="1"))
        open(cp + ".log", "w").write(r.stdout)
        fit = {}
        for line in r.stdout.splitlines():
            m = FIT_RE.match(line)
            if m:
                f_ = "canonical" if m.group(1) == "canonical" else "alt"
                fit.setdefault(f_, dict(gamma=float(m.group(2)), sigma_fit=float(m.group(3))))
        if set(fit) != {"canonical", "alt"}:
            raise SystemExit(f"no fit line for {name}: {r.stderr[-400:]}")
        res[name] = dict(a=a, b=b, fit=fit, median_d=float(np.median(dist)))
        P(f"  {name} (a {a:.6f}, b {b:+.5f} mas): gamma-hat canonical {fit['canonical']['gamma']:.4f} +- {fit['canonical']['sigma_fit']:.4f}, "
          f"alt {fit['alt']['gamma']:.4f} +- {fit['alt']['sigma_fit']:.4f}; median d {np.median(dist):.1f} pc ({time.time() - t1:.0f} s)")
    s0 = res["S0"]["fit"]
    ok = abs(s0["canonical"]["gamma"] - 1.1375) < 1e-9 and abs(s0["alt"]["gamma"] - 1.1575) < 1e-9
    P(f"  check S0 reproduces the registered 1.1375 / 1.1575: {'PASS' if ok else 'FAIL'}")
    for name, x in res.items():
        if name != "S0":
            P(f"  shift {name}: delta gamma-hat canonical {x['fit']['canonical']['gamma'] - s0['canonical']['gamma']:+.4f}, "
              f"alt {x['fit']['alt']['gamma'] - s0['alt']['gamma']:+.4f} (membership fixed; information only)")
    R["results"] = res; R["S0_reproduces_registered"] = ok
    P("Registered labels unchanged (UNDECIDED both footings). " + HDR)
    os.remove(pipe_copy); os.rmdir(os.path.join(HERE, "_run"))
    json.dump(R, open(os.path.join(HERE, "pz1_gamma.json"), "w"), indent=1)
    open(os.path.join(HERE, "pz1_gamma.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
