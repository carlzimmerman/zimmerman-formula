"""Scores sky2.py by SKIES2_CRITERIA.md, then reads the second program's words again with the skies' own extra scatter."""
import json, math, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); W = H + "/../../_external_data/hbm5"; K = [json.load(open(f"{W}/sky2_{k:02d}.json")) for k in range(16)]
T = np.array([k["truth"]["D"] for k in K]); Q = np.array([k["q"] for k in K]); h = np.array([k["half"] for k in K]); b = Q[:, 2] - T; i68 = np.mean((Q[:, 1] <= T) & (T <= Q[:, 3])); i95 = np.mean((Q[:, 0] <= T) & (T <= Q[:, 4])); x = math.sqrt(max(b.var(ddof=1) - np.mean(h ** 2), 0)); old = np.array([k["old"][2] for k in K]) - T
ok = all(k["rhat"] <= 1.015 and k["ess"] >= 700 for k in K); P = abs(b.mean()) <= .05 and .4 <= i68 <= .95 and ok
print(f"16 skies, repaired second program: mean off {b.mean():+.3f} +- {b.std(ddof=1)/4:.3f}, at D 0 {b[T == 0].mean():+.3f}, at -0.5 {b[T < 0].mean():+.3f}; scatter {b.std(ddof=1):.3f}, own error {np.sqrt(np.mean(h**2)):.3f}, extra {x:.3f}; truth in 68 {i68:.2f}, in 95 {i95:.2f}; all converged {ok}, largest rhat {max(k['rhat'] for k in K):.3f} -> {'PASS' if P else 'FAIL'}")
print(f"before the repair, same skies: mean off {old.mean():+.3f}, scatter {old.std(ddof=1):.3f}; repaired minus old {np.mean(b - old):+.3f}, spread {np.std(b - old, ddof=1):.3f}"); J = lambda f, s, r: json.load(open(f"{W}/re2_{f}_{s}_{r}.json")); out = {}
for ft in ("canonical", "alt"):
    for r in ["base", "f1", "q02", "q05", "nodet", "sig10", "noadc", "err0", "err6"]:
        a, c, j = (J(ft, s, r) for s in ("A", "C", "AC")); cal = max(.034, x); own = math.sqrt(cal ** 2 + .0125 ** 2 + .02 ** 2); com = math.hypot(.018, .025); ha, hc = a["half"], c["half"]; wa = hc ** 2 / (ha ** 2 + hc ** 2); g = math.hypot(wa, 1 - wa); o = math.sqrt(max(cal * g, x) ** 2 + (.0125 ** 2 + .02 ** 2) * g * g + com ** 2)
        z = abs(a["q"][2] - c["q"][2]) / math.sqrt(ha ** 2 + hc ** 2 + 2 * own ** 2); q = j["q"]; up = q[2] + math.hypot(q[4] - q[2], 1.96 * o); lo = q[2] - math.hypot(q[2] - q[0], 1.96 * o); w = "TWO ANSWERS" if z > 2 else "LOW" if up < -.1 else "REACHES THE LINE"; out[f"{ft}:{r}"] = [w, q[2], lo, up]; print(f"  {ft:9s} {r:6s} {w:16s} {q[2]:+.3f} [{lo:+.3f}, {up:+.3f}]")
json.dump(dict(passed=bool(P), extra=x, rows=out), open(H + "/out_score2.json", "w"), indent=1)
