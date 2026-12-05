#!/usr/bin/env python3
"""AFS2 section 4 (the incumbent checked against the record, class by class) and section 6 (known answers).
Reads the incumbent's residuals on every split (already seen) and synthetic held-out targets only; no candidate is
evaluated on a real held-out target here. Writes incumbent_check.json, known_answers.json, CHECKS.md.
A formula that holds out is a description of these data, not a theory. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json
import numpy as np
from afs2_lib import *
def main():
    out = dict(header=HEADER); md = ["# AFS2 checks: the incumbent against the record, and the known answers", "", "> " + HEADER, ""]; ok_all = True
    INC = {}
    for f in FEET:
        rep, d, inc = incumbent_check(f); INC[f] = rep
        np.save(os.path.join(HERE, "work", f"inc_used_{f}.npy"), inc)
        h = heldout(f); n_sv = len(d["cls"]) - len(h["cls"]); inc_h = inc[n_sv:]
        a0 = A0[f]; th = np.log10(h["gobs"] / law(h["gN"], a0))
        L_old = class_loss(np.log10(h["gobs"] / h["inc"]), h["cls"]); L_new = class_loss(np.log10(h["gobs"] / inc_h), h["cls"]); L_bare = class_loss(th, h["cls"])
        pc_new = {CLASSES[c]: float(np.mean(np.log10(h["gobs"] / inc_h)[h["cls"] == c] ** 2)) for c in np.unique(h["cls"])}
        rep["_heldout"] = dict(L_incumbent_afs1=L_old, L_incumbent_used=L_new, L_bare=L_bare, per_class_used=pc_new)
        want = dict(canonical=(0.2178, 0.1737), alt=(0.2178, 0.1681))[f]; ka = abs(L_old - want[0]) < 1e-4 and abs(L_bare - want[1]) < 1e-4; ok_all &= ka
        md += [f"## {f}", "", f"Known answer (a): incumbent (AFS1) {L_old:.4f}, bare law {L_bare:.4f} against {want} -> {'PASS' if ka else 'FAIL'}", "",
               "| class | record | AFS1's incumbent | reproduced | action |", "|---|---|---|---|---|"]
        for c in CLASSES:
            r = rep[c]; act = r.get("replaced_by") or ("EXCLUDED from the incumbent comparison" if r.get("excluded") else "kept")
            md.append(f"| {c} | {json.dumps({k: v for k, v in r.items() if k.startswith('record') or k.startswith('pd1')}, default=float)} | {json.dumps({k: v for k, v in r.items() if k.startswith('afs1') or k in ('median_abs_diff', 'mean_diff')}, default=float)} | {r['reproduced']} | {act} |")
        md += ["", f"Incumbent's held-out loss, all seven classes: AFS1's {L_old:.4f} -> as used here {L_new:.4f} (bare law {L_bare:.4f}); per class as used: {json.dumps({k: round(v, 4) for k, v in pc_new.items()})}", ""]
        # (b) planted class-level law on synthetic held-out targets; (c) noise twin
        Ef = lambda L: 0.2 * sw(2 * (L["lm"] + 1)); Lh = {k: h[k] for k in LEAVES}
        tsyn = Ef(Lh) + h["err"] * np.random.default_rng(20261209).standard_normal(len(h["cls"]))
        rb = test(Ef, np.zeros(len(tsyn)), h, f, target_t=tsyn, nboot=2000, nperm=1000)
        keys = np.array([f"{CLASSES[c]}|{s}" for c, s in zip(h["cls"], h["sys"])]); uk = sorted(set(keys)); lmh = h["lm"]
        rr = np.random.default_rng(20261210); noise = {k: v for k, v in zip(uk, rr.normal(lmh.mean(), lmh.std(), len(uk)))}; nz = np.array([noise[k] for k in keys])
        def Etw(L, nz=nz): return 0.2 * sw(2 * (nz[: len(L["lm"])] + 1)) if len(L["lm"]) == len(nz) else 0.2 * sw(2 * (nz + 1))
        keep, _ = sys_index(h, POWERED); nzk = nz[keep]
        rc = test(lambda L: 0.2 * sw(2 * (nzk + 1)), np.zeros(len(tsyn)), h, f, target_t=tsyn, nboot=2000, nperm=1000)
        kb = rb["BOOT_PASS"] and rb["PERM_PASS"]; kc = not (rc["BOOT_PASS"] and rc["PERM_PASS"]); ok_all &= kb and kc
        out[f] = dict(incumbent=rep, plant=rb, twin=rc)
        md += [f"Known answer (b), planted E = 0.2 sw(2 (lm + 1)) on synthetic held-out targets against the bare law: D {rb['D']:+.4f}, bootstrap 97.5 % {rb['boot_q975']:+.4f}, G {rb['G_real']:.4f} vs permutation 97.5 % W {rb['perm']['W']['q975']:.4f} / X {rb['perm']['X']['q975']:.4f} -> {'DETECTED' if kb else 'NOT DETECTED'}",
               f"Known answer (c), noise twin: D {rc['D']:+.4f}, bootstrap 97.5 % {rc['boot_q975']:+.4f}, G {rc['G_real']:.4f} vs W {rc['perm']['W']['q975']:.4f} / X {rc['perm']['X']['q975']:.4f} -> {'DOES NOT HOLD OUT (as required)' if kc else 'HOLDS OUT (FAIL)'}", ""]
    out["ALL"] = ok_all; md += [f"**Known answers: {'ALL PASS' if ok_all else 'SOME FAIL'}.**", "", "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."]
    json.dump(out, open(os.path.join(HERE, "checks.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "CHECKS.md"), "w").write("\n".join(md) + "\n"); print("\n".join(md))
if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "work"), exist_ok=True); main()
