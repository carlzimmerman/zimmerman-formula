#!/usr/bin/env python3
"""AFS2 held-out read, once (FROZEN_CRITERIA.md sections 3, 5; DEPARTURES D1, D2). Refuses unless CHECKS.md and
DEPARTURES.md are committed, and refuses a second run. Writes HELDOUT_READ.md, heldout_read.json.
A formula that holds out is a description of these data, not a theory and not a replacement of rules 5 and 6; the adopted
rules change only by the owner's dated decision. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, subprocess
import numpy as np
from afs2_lib import *
SEPLINE = dict(canonical=0.2405, alt=0.2211)   # D1
def committed(p):
    rel = os.path.relpath(p, REPO); a = subprocess.run(["git", "ls-files", "--error-unmatch", rel], cwd=REPO, capture_output=True); b = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", rel], cwd=REPO)
    return a.returncode == 0 and b.returncode == 0
def main():
    for p in ("CHECKS.md", "DEPARTURES.md", "candidates.json"):
        if not committed(os.path.join(HERE, p)): sys.exit(f"REFUSED: {p} is not committed")
    if os.path.exists(os.path.join(HERE, "HELDOUT_READ.md")) and committed(os.path.join(HERE, "HELDOUT_READ.md")): sys.exit("REFUSED: read once")
    C = json.load(open(os.path.join(HERE, "candidates.json")))["candidates"]; out = dict(header=HEADER, feet={}); md = ["# AFS2 held-out read (once)", "", "> " + HEADER, ""]
    res = {c["id"]: {} for c in C}
    for f in FEET:
        h = heldout(f); a0 = A0[f]; inc_all = np.load(os.path.join(HERE, "work", f"inc_used_{f}.npy")); inc = inc_all[len(inc_all) - len(h["cls"]):]
        t = np.log10(h["gobs"] / law(h["gN"], a0)); comp_inc = np.log10(inc / law(h["gN"], a0)); comp_bare = np.zeros(len(t)); cls = h["cls"]
        keep, _ = sys_index(h, POWERED)
        def sep(E, comp): return float(np.sqrt(np.mean([np.mean((E - comp)[keep & (cls == c)] ** 2) for c in np.unique(cls[keep])])))
        md += [f"## {f}", "", "Per-class held-out loss (mean squared log10 residual; n systems); classes with < 3 held-out systems read NO POWER:", "",
               "| model | " + " | ".join(f"{c} ({len(set(h['sys'][cls == i]))})" for i, c in enumerate(CLASSES)) + " | powered classes (SPARC, LT, DSPH, HUD) | all seven (info) |", "|---" * 10 + "|"]
        def row(name, r, skip=()):
            pcs = [float(np.mean(r[cls == i] ** 2)) for i in range(len(CLASSES))]
            pw = float(np.mean([pcs[CLASSES.index(c)] for c in POWERED])); al = float(np.mean([p for i, p in enumerate(pcs) if CLASSES[i] not in skip]))
            md.append(f"| {name} | " + " | ".join(("excl." if c in skip else f"{p:.4f}") for c, p in zip(CLASSES, pcs)) + f" | {pw:.4f} | {al:.4f}{' (X-COP excluded)' if skip else ''} |"); return dict(per_class=dict(zip(CLASSES, pcs)), powered=pw, all=al)
        F = out["feet"][f] = dict(incumbent=row("incumbent (form B, rules 5, 6; D2)", t - comp_inc, skip=("XCOP",)), bare=row("bare law", t), cands={})
        for c in C:
            e = c["feet"][f]; Ef = lambda L, e=e: e["c"] * eval_expr(e["expr"], L); E = Ef({k: h[k] for k in LEAVES})
            F["cands"][c["id"]] = dict(losses=row(f"{c['id']}", t - E))
            for nm, comp in (("incumbent", comp_inc), ("bare", comp_bare)):
                r = test(Ef, comp, h, f); r["separation"] = sep(E, comp); r["NO_POWER_D1"] = bool(r["separation"] < SEPLINE[f])
                F["cands"][c["id"]][nm] = r; res[c["id"]][(f, nm)] = r
        md.append("")
        for c in C:
            for nm in ("incumbent", "bare"):
                r = F["cands"][c["id"]][nm]
                md.append(f"- {c['id']} against the {nm if nm == 'incumbent' else 'bare law'} (powered classes): D = {r['D']:+.4f} (bootstrap 2.5-97.5 % {r['boot_q025']:+.4f} to {r['boot_q975']:+.4f}; BOOT-PASS {r['BOOT_PASS']}); gain {r['G_real']:+.4f} vs permutation 97.5 % W {r['perm']['W']['q975']:+.4f} / X {r['perm']['X']['q975']:+.4f} (PERM-PASS {r['PERM_PASS']}); separation {r['separation']:.4f} dex (NO POWER below {SEPLINE[f]}: {r['NO_POWER_D1']})")
        md.append("")
    md += ["## Words", ""]; words = {}
    for c in C:
        R = res[c["id"]]; beat = {nm: all(R[(f, nm)]["BOOT_PASS"] and R[(f, nm)]["PERM_PASS"] for f in FEET) for nm in ("incumbent", "bare")}
        nop = all(R[(f, nm)]["NO_POWER_D1"] for f in FEET for nm in ("incumbent", "bare"))
        w = ("HOLDS OUT, BEATS THE INCUMBENT AND THE BARE LAW" if beat["incumbent"] and beat["bare"] else "HOLDS OUT, BEATS THE INCUMBENT ONLY" if beat["incumbent"] else "NO POWER" if nop else "DOES NOT HOLD OUT")
        words[c["id"]] = w; md.append(f"- **{c['id']}** ({c['form']}): **{w}**; per footing and comparator: " + "; ".join(f"{f} vs {nm}: boot {R[(f, nm)]['BOOT_PASS']}, perm {R[(f, nm)]['PERM_PASS']}, sep {R[(f, nm)]['separation']:.3f}" for f in FEET for nm in ("incumbent", "bare")))
    held = [k for k, w in words.items() if w.startswith("HOLDS OUT")]
    lane = ("A LAYOUT LAW HOLDS OUT: " + ", ".join(held)) if held else ("NO POWER" if all(w == "NO POWER" for w in words.values()) else "NONE HOLDS OUT")
    out["words"] = words; out["lane_word"] = lane
    if held:
        import gatecard as GC
        hh = heldout("canonical"); hs = {cn: set(hh["sys"][hh["cls"] == i]) for i, cn in enumerate(CLASSES)}; out["cards"] = {}
        for k in held:
            c = [x for x in C if x["id"] == k][0]; out["cards"][k] = {f: {g: v["word"] for g, v in GC.card(dict(name=k, expr=c["feet"][f]["expr"], wrapper="W3", c=c["feet"][f]["c"]), f, held=hs).items() if not g.startswith("_")} for f in FEET}
            md.append(f"- gate card {k}: {json.dumps(out['cards'][k])}")
    md += ["", f"**Lane word: {lane}.**", "", "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."]
    json.dump(out, open(os.path.join(HERE, "heldout_read.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "HELDOUT_READ.md"), "w").write("\n".join(md) + "\n"); print("\n".join(md))
if __name__ == "__main__": main()
