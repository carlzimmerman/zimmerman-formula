"""CLF6 part A: mu(z) = mu_0 (1+z)^p, p 1.5 (frozen) and 2 (ADDENDUM_A1), against the early limits (FROZEN_CRITERIA.md section 3, DEPARTURES D1, D12, D14). Growth: CTS1's program and its three gates, read-only.  nice -n 10 python3 -B clf6_history.py"""
import sys, os, io, math, contextlib, json; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); CT = os.path.join(REPO, "closure_2026_12_10", "CTS1_clock_time_stiffness_regrade"); L = []
def P(s): L.append(s); print(s, flush=True)
src = open(os.path.join(CT, "cts1_a1.py")).read(); src = src[:src.index("ZS = [0.1, 0.25")]; N = {"__file__": os.path.join(CT, "cts1_a1.py"), "__name__": "cts1_setup"}; a0, sys.argv = sys.argv, [N["__file__"]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, N["__file__"], "exec"), N)
sys.argv = a0; grade = N["gradeA"]; LINE = N["LINE"]; H = N["G"]
J = json.load(open(os.path.join(CT, "cts1_a1.json"))); g = grade(H["mu_const_below"](0.912, 0.5)); r = J["E_host"]["W_canonical_lo"]; d = max(abs(g["S"][k] - r["S"][k]) for k in ("dchi2", "amp_shift", "T2_kh_z0")); P(f"{'PASS' if d < 1e-9 else 'FAIL'} known answer: CTS1's row 0.912 per Mpc comes back (largest difference {d:.1e})")
g = grade(H["mu_floor"](0.912, False)); P(f"{'PASS' if not g['S']['GH5c'] else 'FAIL'} known failure: 17.02 per Mpc held back to z 3400 fails the lensing gate (chi-square +{g['S']['dchi2']:.0f}; record 438)")
ZB = 4.3e8; P("light elements at z 4.3e8 (0.1 MeV)")
for p in (1.5, 2.0):
    good = []
    for m in (6.3, 8.0, 10.0):
        f = lambda z: m * (1 + z) ** p; bb = f(ZB); lo = f(2.0); g = grade(lambda a: min(f(1 / a - 1), 1e8)); s = g["S"]; rows = {"light elements": bb >= 8.890e6, "CMB lensing value": lo > 17.02, "growth, lensing chi-square": s["GH5c"], "growth, lensing amplitude": s["GH5a"], "growth, late power": s["GH6"]}
        P(f"power {p:g}, mu_0 {m:g}: light elements {bb:.2e} (needs 8.89e6); z 3400 {f(3400):.3g} (cold by then: 198, a gate without a vote); lowest from z 3400 to 2: {lo:.1f}, at z 2 (needs above 17.02)")
        P(f"      growth with the action's own law: lensing chi-square {s['dchi2']:+.3f} (line {LINE:g}), amplitude {100*s['amp_shift']:+.2f} per cent ({s['amp_pull']:+.2f} errors; line 3), late power T^2 at 1 h/Mpc today {s['T2_kh_z0']:.3f} (line 0.835); sigma8 lower by about {100*s['sigma8_loss_est']:.2f} per cent (estimate, no gate)")
        bad = [k for k, ok in rows.items() if not ok]; P("      " + ("meets all of these rows" if not bad else "FAILS: " + ", ".join(f"{k} by {'%.3f against 0.835' % s['T2_kh_z0'] if 'late' in k else 'its line'}" for k in bad)))
        if not bad: good.append(m)
    P(f"POWER {p:g}, ALL ROWS BUT THE FOREST: {'PASSES' if good else 'FAILS'} (mu_0 {good}). Forest: see clf6_forest_{p:g}.out (the lead's program)")
P("Canonical and alt read the same rows: none contains a0."); open(os.path.join(HERE, "clf6_history.out"), "w").write("\n".join(L) + "\n")
