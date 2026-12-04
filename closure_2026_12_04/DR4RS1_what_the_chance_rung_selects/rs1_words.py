#!/usr/bin/env python3
"""DR4RS1 words (criteria 73fb611c49, section 7), per sample, from rs1_results.json and rs1_check.json.  Never pooled.
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B rs1_words.py
"""
import sys
sys.dont_write_bytecode = True
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
Z_LEE = 2.77
FEATS = ["theta", "dist", "abs_b", "sigma18", "vperp1", "G_faint", "sig_dplx", "dplx_rel"]
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. POST HOC, information only."


def main():
    R = json.load(open(os.path.join(HERE, "rs1_results.json")))
    C = json.load(open(os.path.join(HERE, "rs1_check.json")))
    out, lines = {}, []
    for t in ("U", "V"):
        h = R["headline"][t]; tw = R["twins"]["passed"][t]; v = R["velocity"][t]; md = R["mediation"][t]; ft = R["features"][t]
        why = []
        if not R["G0"][t]["ok"]:
            why.append("G0 failed")
        if not C[t]["agree"]:
            why.append("second path disagrees")
        for k in ("TN", "TP", "TS"):
            if not tw[k]:
                why.append(f"twin {k} failed ({R['twins']['score'][t][k]}/10)")
        zD = h["z"]
        if abs(zD) < 2:
            rule = "THE RUNG IS A SEPARATION TRIM"
            if abs(h["raw"]["diff"] / h["raw"]["sig"]) < 2:
                rule += " (raw difference also below 2 sigma)"
        else:
            va_ok = v["eg"] and tw["TV"] and abs(v["z_va"]) < 2 and abs(v["D_va"]) <= 0.5 * abs(v["D_emu"])
            cands = [f for f in FEATS if abs(ft[f]["z"]) >= Z_LEE and abs(md[f]["rho"]) <= 0.5]
            if va_ok:
                rule = "A FEATURE OTHER THAN SEPARATION CARRIES IT: R'S OWN VELOCITY TERM (the rung selects on the measured velocity)"
            elif cands:
                best = min(cands, key=lambda f: abs(md[f]["rho"]))
                rule = f"A FEATURE OTHER THAN SEPARATION CARRIES IT: {best}" + (f" (also meeting the rule: {', '.join(c for c in cands if c != best)})" if len(cands) > 1 else "")
            else:
                rule = "NO FEATURE STANDS OUT"
        word = f"NO WORD ({'; '.join(why)}); the rule alone gives {rule}" if why else rule
        out[t] = dict(word=word, rule_alone=rule, reasons=why, z_D=zD)
        ln = f"WORD ({t}): {word}"
        print(ln); lines.append(ln)
    json.dump(out, open(os.path.join(HERE, "rs1_words.json"), "w"), indent=1)
    open(os.path.join(HERE, "rs1_words.out"), "w").write("DR4RS1 words. " + HDR + "\n" + "\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
