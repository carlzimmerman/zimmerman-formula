"""TNG1B, second part: checks (g) and (h) and the shares not found again, before class P's mended speed is read. No mended speed of a satellite is printed here.
  python3 -W ignore -B tng1b_mend_checks.py      -> tng1b_mend_checks.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from tng1b_mend import *
LG, BAD = [], []
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); BAD.append(not ok)
for n1, n2 in ((84, 85), (78, 79)):
    F = tng(f"TNG300-1_{n1}"); O1, O = pair(n1, n2, centre="listed", one=True), pair(n1, n2, centre="listed"); P(f"\noutputs {n1} and {n2}: way over speed {O['T']:.4f} kpc per km/s; not found again: centres above 10.6 {100 * O['lost_c']:.2f} per cent, satellites {100 * O['lost_s']:.2f} per cent"); ck(O["lost_c"] < .05, "fewer than 5 per cent of the centres lost")
    m = float(np.median(O["g"])); ck(abs(m - 1) < .02, f"(g) satellites of class A beyond 0.35 r200c: speed of the core's way over the mean listed one, median {m:.4f}, 16 to 84 per cent {np.percentile(O['g'], 16):.3f} to {np.percentile(O['g'], 84):.3f} (n {len(O['g'])})")
    import tng1b_core as C
    for c in "PAF":
        k = cls(F, c); b = bins(F, k); f = np.sqrt(np.bincount(b, F["u2"][k], 4) / np.bincount(b, minlength=4)); y1, y2 = [np.exp(gas_side2(X, c)[0]) for X in (O1, O)]; ck(np.abs(y2 - f).max() < .05, f"(h) class {c}: first reading {f3(f)}; this program, listed centre, first output alone {f3(y1)}; both outputs {f3(y2)}")
P("\nthe centres' own motion against their halo's listed one, one direction, over V200 (no satellite in it)")
for n1, n2 in ((84, 85), (78, 79)):
    S = pair(n1, n2); q = S["slosh"]; v = np.sqrt((q ** 2).sum(1))
    for lo, hi in ((12., 12.7), (12.7, 13.2), (13.2, 13.7), (13.7, 15.)): g = (S["lMc"] >= lo) & (S["lMc"] < hi); P(f"   {n1}-{n2}, log M200 {lo} to {hi}: root mean square {math.sqrt((q[g] ** 2).mean()):.3f}, from the median {np.median(v[g]) / 1.538:.3f}; faster than V200 {100 * np.mean(v[g] > 1):.2f} per cent (n {g.sum()})")
P("ALL PASS" if not sum(BAD) else f"{sum(BAD)} FAIL"); P("TNG1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/tng1b_mend_checks.out", "w").write("\n".join(LG) + "\n")
