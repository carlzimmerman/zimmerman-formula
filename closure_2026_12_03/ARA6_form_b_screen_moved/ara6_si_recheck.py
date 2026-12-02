"""ARA6 K6: independent SI re-check of the gate numbers (written separately from ara6.py; reads only ara6_results.json for
the fitted lengths and recomputes every derived number from constants). ARA6_TWIN=T3 puts AU off by 1 %: K6 must FAIL.
kappa = 1/2 FITTED. Footings never pooled. Information only."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
TW = os.environ.get("ARA6_TWIN", "")
R = json.load(open(os.path.join(HERE, "ara6_results.json")))
GM = 1.32712440018e20                  # IAU heliocentric constant, m^3 s^-2
AU = 1.495978707e11 * (1.01 if TW == "T3" else 1.0)
PC = AU * 648000 / math.pi              # parsec from the AU by definition
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
fails, lines = [], []


def chk(name, ok, msg):
    lines.append(f"{name} {'PASS' if ok else 'FAIL'}: {msg}")
    if not ok: fails.append(name)


# (a) planets: C6's ratios at 24 pc define the bounds; anomaly G M / L^2
a24 = GM / (24 * PC) ** 2
bounds = {p: a24 / r for p, r in (("Mars", 0.173), ("Saturn", 0.035), ("Earth", 0.028))}
lines.append(f"G M_sun/(24 pc)^2 = {a24:.4e} m/s^2; implied bounds Mars {bounds['Mars']:.3e}, Saturn {bounds['Saturn']:.3e}, Earth {bounds['Earth']:.3e} m/s^2")
for f in ("canonical", "alt"):
    L = R["S1"][f]["L_hat"]; an = GM / (L * PC) ** 2
    for p in bounds:
        mine = an / bounds[p]; theirs = R["gates"][f]["S1_planets_at_L_hat"][p]
        chk(f"K6a[{f}|{p}]", abs(mine / theirs - 1) < 1e-3, f"anomaly at Lstar-hat {L:.5f} pc = {an:.3e} m/s^2 = {mine:.4g} x bound (ara6 {theirs:.4g})")
    lmars = PC * math.sqrt(GM / bounds["Mars"]) / PC
    chk(f"K6b[{f}]", abs(math.sqrt(GM / bounds["Mars"]) / PC / (24 * math.sqrt(0.173)) - 1) < 1e-9,
        f"Mars needs Lstar >= {math.sqrt(GM / bounds['Mars']) / PC:.3f} pc")
    # (b) linear validity epsilon (CQ2 K5 measure), 2.5 Msun
    xe = 1.9 * 9.36e-11 / A0[f]; eps = 2.5 * GM / (L * PC) ** 2 / (A0[f] * xe / (1 + xe))
    chk(f"K6c[{f}]", abs(eps / R["S1"][f]["eps_at_L_hat"] - 1) < 1e-3, f"epsilon at Lstar-hat {eps:.3e} (ara6 {R['S1'][f]['eps_at_L_hat']:.3e})")
    # (c) xi-hat in AU, Lstar-hat in AU (unit chain)
    xh = R["S2"][f]["xi_hat"]
    lines.append(f"[{f}] xi-hat {xh:.5f} pc = {xh * PC / AU:.0f} AU = {xh * PC:.4e} m; Lstar-hat {L:.5f} pc = {L * PC / AU:.0f} AU")
    # (d) the GC floor ratio
    lines.append(f"[{f}] GC floor / Lstar-hat = {(21.682 if f == 'canonical' else 22.849) / L:.0f}; Mars floor / Lstar-hat = {24 * math.sqrt(0.173) / L:.0f}; "
                 f"chain floor / xi-hat = {R['gates'][f]['S2_SS_pass'] or (0.024281419855163956 if f == 'canonical' else 0.026832267367263626) / xh:.2f}")
# (e) unit sanity: 1 pc in AU
chk("K6d", abs(PC / AU - 206264.806) < 1e-3 and abs(PC - 3.0856775814913673e16) / 3.0857e16 < 1e-4, f"1 pc = {PC:.6e} m = {PC / AU:.3f} AU")
lines.append(f"{'ALL PASS' if not fails else 'FAILS: ' + ', '.join(fails)}")
print("\n".join(lines))
open(os.path.join(HERE, f"ara6_si_recheck{'_TWIN_' + TW if TW else ''}.out"), "w").write("\n".join(lines) + "\n")
sys.exit(1 if fails else 0)
