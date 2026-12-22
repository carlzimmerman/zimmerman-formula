"""NWT34 word and tables from the stage outputs.  python3 run34.py -> exit 0; python3 run34.py MUTATE -> compares with v_k/3, exit 1."""
import json, os, sys, glob
H = os.path.dirname(os.path.abspath(__file__)); J = lambda f: json.load(open(os.path.join(H, "cache", f)))
def region(tag):
    out = {}
    for k in ("K1", "K2", "K3"):
        for r in J(f"cosmo_{k}{tag}.json"):
            if r["survives"]: out.setdefault((r["rule"], k, r["par"]), []).append(int(r["vk"]))
    return out
NM = {"K1": "M_min", "K2": "z_k", "K3": "tau"}
def show(R):
    for ru, nm in (("E", "rule E (primary)"), ("B", "bracket B (CK4's 2.69)"), ("A", "bracket A (nothing held)")):
        print(nm); [print(f"   {k} {NM[k]} {p:g}: v_k {v}") for (r, k, p), v in R.items() if r == ru]
def load(tag): d = J(f"l388_E{tag}_rep2.json"); return d
R = region(""); d = load(""); worst = max(abs(a - b) for x, y in zip(d["lane"], d["L388"]) for a, b in zip(x, y)); n = sum(abs(a - b) <= .10 for x, y in zip(d["lane"], d["L388"]) for a, b in zip(x, y))
word = "NOT RELIABLE" if n < 16 else ("SURVIVING KICKS" if any(k[0] == "E" for k in R) else "NO KICK SURVIVES COSMOLOGY")
print(f"L388 bins (both repairs, graded): {n} of 16 within 0.10, worst {worst:.3f}"); show(R); print("WORD:", word)
if len(sys.argv) > 1:
    Rm = region("_MUTATE"); dm = load("_MUTATE"); mv = max(abs(a - b) for x, y in zip(d["lane"], dm["lane"]) for a, b in zip(x, y)); ch = R != Rm
    print(f"\nMUTATE v_k/3: kept shares move by up to {mv:.2f}; surviving region changes: {ch}"); show(Rm); ok = mv > .1 and ch; print("MUTATE", "BITES" if ok else "DOES NOT BITE"); sys.exit(1 if ok else 0)
allr = [r for k in ("K1", "K2", "K3") for r in J(f"cosmo_{k}.json")]; json.dump([{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in allr], open(os.path.join(H, "cosmo34.json"), "w"), default=str)
