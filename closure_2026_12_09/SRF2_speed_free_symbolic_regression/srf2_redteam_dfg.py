"""
SRF2 red team R1-R3 on the D1 diagnostic survivors (all 8 features incl. fg; DEPARTURES D1/D2).  Diagnostic only: never
sets a word.  lsigs is re-referenced with the other mass-type features in R3; fg is dimensionless and does not move.
Run:  python3 -B srf2_redteam_dfg.py [nproc]  -> srf2_redteam_dfg.out / .json
"""
import os, sys, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srf2_core as C          # noqa: E402
import srf2_redteam as R       # noqa: E402


def main():
    import multiprocessing as mp
    R.GD["D"] = C.Data()
    R.GD["cols"] = list(range(len(C.FEATS_ALL)))
    rows, seen = [], set()
    for fn in sorted(glob.glob(os.path.join(HERE, "work", "parts", "DFG_*.json"))):
        p = json.load(open(fn))
        for g in p["graded"]:
            k = (p["spec"]["foot"], p["spec"]["e"], g.get("expr"))
            if g.get("SURVIVES") and k not in seen:
                seen.add(k)
                rows.append(dict(foot=k[0], entry=k[1], expr=k[2], size=g["size"], nconst=g["nconst"]))
    with mp.get_context("fork").Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as pool:
        res = pool.map(R.check, rows, chunksize=1)
    out = ["SRF2 red team on the D1 diagnostic (with fg) survivors; diagnostic only, sets no word"]
    cnt = {}
    for f in C.FOOTS:
        rf = [r for r in res if r["foot"] == f]
        c = dict(n=len(rf), R1=sum(r["R1"] for r in rf), R2=sum(r["R2"] for r in rf), R3=sum(r["R3"] for r in rf),
                 RED=sum(r["RED"] for r in rf))
        cnt[f] = c
        out.append(f"[{f}] {c}")
        for r in sorted(rf, key=lambda r: (-r["RED"], -r["R2_n"], -sum(x["surv"] for x in r["R3_detail"])))[:12]:
            out.append(f"  E{r['entry']} R1 {'Y' if r['R1'] else '.'} R2 {r['R2_n']}/5 R3 "
                       f"{''.join('Y' if x['surv'] else '.' for x in r['R3_detail'])} HUD {r['hud']:+.3f} rms "
                       f"{r['rms']:.4f} :: {r['expr'][:90]}  R3 fails {[x['fails'] for x in r['R3_detail']]}"[:300])
    print("\n".join(out))
    open(os.path.join(HERE, "srf2_redteam_dfg.out"), "w").write("\n".join(out) + "\n")
    json.dump(dict(counts=cnt, rows=res), open(os.path.join(HERE, "srf2_redteam_dfg.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
