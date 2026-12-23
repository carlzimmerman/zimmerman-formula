"""OPR7 G3: CTS1's program (cts1_a1.py up to its first table, run read-only, kernel n = 4) with the growth law of this action added.
Cold part's pull on itself, from the action where the weak branch rules: (mu^2 - theta k^2)/(mu^2 + (1 - theta) k^2); theta = 0 is CTS1's split law.
python3 -B opr7_growth.py <mu_L> ...   (writes growth_<mu_L>.json parts in the scratch folder), then  python3 -B opr7_growth.py join"""
import os, sys, json, math, io, contextlib; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["OPR7_SCRATCH"]; os.makedirs(SC, exist_ok=True)
MUL, ZS, W, THS, MUE = (1, 2, 3, 4, 5, 6.3, 8, 10), (1.0, 1.5, 2.0), (0.05, 0.1), (0, 0.5, 0.8, 0.95), 8.9e6
if sys.argv[1] == "join":
    L = []; R = {}; ck = json.load(open(f"{SC}/growth_check.json")); L += ck["lines"]; wd = [0, 0, 9]
    for m in MUL:
        q = json.load(open(f"{SC}/growth_{m:g}.json")); R.update(q); v = [r for a in q.values() for r in a.values()]; wd = [max(wd[0], max(r["dchi2"] for r in v)), max(wd[1], max(abs(r["amp"]) for r in v)), min(wd[2], min(r["T2"] for r in v))]
        L.append(f"mu_L {m:4g}: over z_s, w: largest dchi2 {max(r['dchi2'] for r in v):+.4f}, largest amplitude shift {max(abs(r['amp']) for r in v)*100:.3f} %, T^2(1 h/Mpc, z 0) by theta " + ", ".join(f"{t:g}: {min(a[str(t)]['T2'] for a in q.values()):.3f}-{max(a[str(t)]['T2'] for a in q.values()):.3f}" for t in THS))
    P = {k: {str(t): all(a[s]["dchi2"] <= 4 and abs(a[s]["amp"]) <= 3 * ck["sig"] and a[s]["T2"] >= 0.835 for s in ("0", str(t))) for t in THS[1:]} for k, a in R.items()}
    n = sum(v for a in P.values() for v in a.values()); L.append(f"G3 passes: {n} of {sum(len(a) for a in P.values())} members (no footing enters). Lines: dchi2 <= 4, amplitude within {300*ck['sig']:.1f} %, T^2 >= 0.835"); print("\n".join(L)); json.dump(P, open(f"{HERE}/opr7_growth.json", "w"), indent=1); open(f"{HERE}/opr7_growth.out", "w").write("\n".join(L) + "\n"); sys.exit()
CT = os.path.abspath(os.path.join(HERE, "..", "..", "closure_2026_12_10", "CTS1_clock_time_stiffness_regrade")); src = open(CT + "/cts1_a1.py").read(); src = src[:src.index("if MUT:\n    # (a)")]
G = {"__file__": CT + "/cts1_a1.py", "__name__": "cts1_a1_setup"}; av, sys.argv = sys.argv, [CT + "/cts1_a1.py"]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, G["__file__"], "exec"), G)
sys.argv = av; NEW = "A[:, 1, 0] = 1.5 * Od * (1 - THETA * jeans) / (1 + (1 - THETA) * jeans)"; sol = {t: G["build"](G["SOLVE_S_SRC"].replace(G["LINE_S"], NEW.replace("THETA", repr(float(t))))) for t in THS}
def row(s, kJ): a = G["lens"](s, kJ, 4); return dict(dchi2=a["dchi2"], amp=a["amp_shift"], T2=G["T2_and_s8"](s, kJ)["T2_kh_z0"])
def hist(mL, zs, w): return lambda a: mL * math.exp(0.5 * math.log(MUE / mL) * (1 - math.tanh((math.log(a) + math.log(1 + zs)) / w)))
if sys.argv[1] == "check":
    st = json.load(open(CT + "/cts1_a1.json")); L = []; ref = {1.00: (0.0002, 0.972), 0.912: (0.0002, 0.969)}
    for m, (d, T) in ref.items():
        r = row(sol[0], G["mu_const_below"](m, 0.5)); r0 = row(G["solve_S"], G["mu_const_below"](m, 0.5)); ok = abs(r["dchi2"] - d) < 1e-4 and abs(r["T2"] - T) < 1e-3 and max(abs(r[k] - r0[k]) for k in r) < 1e-10; L.append(f"{'PASS' if ok else 'FAIL'} CTS1's E-host {m}: dchi2 {r['dchi2']:.4f} (stored {d}), T^2 {r['T2']:.4f} (stored {T}); theta 0 in the new line equals CTS1's own solver")
    print("\n".join(L)); json.dump(dict(lines=L, sig=G["SIGA"]), open(f"{SC}/growth_check.json", "w")); sys.exit()
for m in map(float, sys.argv[1:]):
    f = f"{SC}/growth_{m:g}.json"; R = {f"{m:g}|{zs}|{w}": {str(t): row(sol[t], hist(m, zs, w)) for t in THS} for zs in ZS for w in W}; json.dump(R, open(f, "w")); print(f, {k: {t: round(r["T2"], 4) for t, r in a.items()} for k, a in R.items()}, flush=True)
