#!/usr/bin/env python3
"""QW6 twins: each mutated protocol must FAIL on content (the check must catch it).
T1 NO-VETO, T2 NO-ANISO, T3 UNBOUNDED-PRIOR, T4 SIGN-FLIP.  A twin that does not bite is reported
TWIN DOES NOT BITE and the driver exits 1 (the criteria were wrong about what is load-bearing).
Run: python3 -B qw6_twins.py [--K 8]
"""
import sys
sys.dont_write_bytecode = True
import os, json, subprocess, argparse
import numpy as np
import qw6_common as C

OUT = []


def P(s=""):
    OUT.append(s); print(s, flush=True)


def run(args):
    r = subprocess.run([sys.executable, "-B", os.path.join(C.HERE, "qw6_run.py")] + args,
                       cwd=C.HERE, capture_output=True, text=True)
    if r.returncode != 0:
        P(r.stdout[-2000:]); P(r.stderr[-2000:]); raise SystemExit(f"run failed: {args}")


def means(path, variant):
    d = json.load(open(path))
    out = {}
    for r in d["records"]:
        ti, fi, k = int(r["seed"][3]), int(r["seed"][4]), int(r["seed"][5])
        out.setdefault((r["foot"], ti, fi), []).append(r)
    return d, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--K", type=int, default=8)
    ap.add_argument("--Kcal", type=int, default=10)
    a = ap.parse_args()
    P("QW6 twins — each mutated protocol must fail on content.  MOCK only.  kappa = 1/2 FITTED.")
    os.makedirs(os.path.join(C.HERE, "twins"), exist_ok=True)
    results = {}
    for variant in ("no_veto", "no_aniso", "unbounded", "signflip"):
        P("")
        P(f"### {variant}")
        run(["--stage", "calibration", "--variant", variant, "--K", str(a.Kcal),
             "--out", f"twins/cal_{variant}.json", "--tag", f"_{variant}"])
        run(["--stage", "twin", "--variant", variant, "--K", str(a.K),
             "--out", f"twins/twin_{variant}.json", "--tag", f"_{variant}"])
        cal = json.load(open(os.path.join(C.HERE, f"twins/cal_{variant}.json")))
        c = {}
        for foot in C.FOOTINGS:
            v = [r["gamma"] for r in cal["records"] if r["foot"] == foot]
            c[foot] = float(np.mean(v) - 1.0)
        d, cells = means(os.path.join(C.HERE, f"twins/twin_{variant}.json"), variant)
        def gm(foot, ti, fi):
            v = np.array([r["gamma"] for r in cells[(foot, ti, fi)]]) - c[foot]
            fh = np.array([r["f"] for r in cells[(foot, ti, fi)]])
            eg = np.array([r["edge_g"] for r in cells[(foot, ti, fi)]])
            ef = np.array([r["edge_f"] for r in cells[(foot, ti, fi)]])
            return dict(mean=float(np.mean(v)), sd=float(np.std(v, ddof=1)), bias=float(np.mean(v) - (1.0 if ti == 0 else C.GAMMA_INF[foot])),
                        fhat=float(np.mean(fh)), f_hi=float(np.mean(fh > 0.30)), edge_g=float(np.mean(eg)), edge_f=float(np.mean(ef)), n=len(v))
        rec = {}
        bites = []
        for foot in C.FOOTINGS:
            r18 = gm(foot, 0, 2); r05 = gm(foot, 0, 1); m05 = gm(foot, 1, 1)
            rec[foot] = dict(newton_f018=r18, newton_f005=r05, mond_f005=m05)
            if variant == "no_veto":
                ok = abs(r18["bias"]) <= 0.005
                bites.append(not ok)
                P(f"  {foot:9s} T1 Newton f=0.18 bias {r18['bias']:+.4f} (invariant |bias| <= 0.005): "
                  f"{'BITES' if not ok else 'DOES NOT BITE'}")
            elif variant == "no_aniso":
                ok = (abs(r05["fhat"] - 0.05) <= 0.10) and (abs(r05["bias"]) <= 0.005)
                bites.append(not ok)
                P(f"  {foot:9s} T2 Newton f=0.05 fhat {r05['fhat']:.3f} (invariant |fhat-0.05| <= 0.10), "
                  f"bias {r05['bias']:+.4f}: {'BITES' if not ok else 'DOES NOT BITE'}")
            elif variant == "unbounded":
                ok = (r05["f_hi"] <= 0.05) and (abs(r05["bias"]) <= 0.005)
                bites.append(not ok)
                P(f"  {foot:9s} T3 Newton f=0.05 fhat>0.30 share {r05['f_hi']:.2f} (invariant <= 0.05), "
                  f"bias {r05['bias']:+.4f}: {'BITES' if not ok else 'DOES NOT BITE'}")
            elif variant == "signflip":
                ok = (r05["edge_g"] <= 0.10) and (abs(r05["bias"]) <= 0.005)
                bites.append(not ok)
                P(f"  {foot:9s} T4 sign-flip edge_g share {r05['edge_g']:.2f} (invariant <= 0.10), "
                  f"bias {r05['bias']:+.4f}: {'BITES' if not ok else 'DOES NOT BITE'}")
        results[variant] = dict(by_foot=rec, bites=bites, all_bite=bool(all(bites)))
    P("")
    nb = [v for v in results if not results[v]["all_bite"]]
    P(f"TWINS: {len(results) - len(nb)}/{len(results)} bite. " +
      ("All twins bite." if not nb else f"DOES NOT BITE: {nb} — reported in DEPARTURES.md."))
    P("")
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    json.dump(results, open(os.path.join(C.HERE, "twins/twins_results.json"), "w"), indent=1, default=float)
    open(os.path.join(C.HERE, "QW6_TWINS.out"), "w").write("\n".join(OUT) + "\n")
    raise SystemExit(0 if not nb else 1)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
