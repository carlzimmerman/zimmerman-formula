#!/usr/bin/env python3
"""DR4FA1 words (criteria e08b30c962, section 7) from fa1_power.json, fa1_results.json and fa1_check.json.
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B fa1_words.py
"""
import sys
sys.dont_write_bytecode = True
import json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fa1_common as C  # noqa: E402
sys.path.pop(0)


def main():
    pw = json.load(open(os.path.join(C.HERE, "fa1_power.json")))
    rs = json.load(open(os.path.join(C.HERE, "fa1_results.json")))
    ck = json.load(open(os.path.join(C.HERE, "fa1_check.json")))
    out = {}; L = ["DR4FA1 words. " + C.HDR]
    E = pw["expectations"]
    for t in C.TAGS:
        R = rs["rows"][t]; c1, g = R["C1"], R["G_m"]
        sp = ck[t]
        agree = abs(c1["val"] - sp["C1_2"]) <= c1["sig"] and not (
            (abs(c1["z"]) >= 2 or abs(sp["z"]) >= 2) and (c1["val"] * sp["C1_2"] < 0))
        L.append(f"{t}: second path C1_2 {sp['C1_2']:+.4f} +- {sp['sig']:.4f} vs C1 {c1['val']:+.4f} +- {c1['sig']:.4f}: "
                 f"|diff| {abs(c1['val'] - sp['C1_2']):.4f} vs tol {c1['sig']:.4f} -> {'AGREE' if agree else 'DISAGREE'}")
        out[t] = {"second_path_agree": bool(agree)}
        for f in C.FOOTS:
            tw = pw["twins"][t][f]["ok"]; p = pw["power"][t][f]
            kA = E[t]["A*_" + f]["C1"]["val"]; kB = E[t]["B*"]["C1"]["val"]; gB = E[t]["B*"]["G_m"]["val"]
            rule, zF, zB, zG = C.word(c1["val"], c1["sig"], g["val"], g["sig"], kA, kB, gB, p["C1"], p["G_m"], pw["E1"][t]["factor"])
            fails = [k for k, v in tw.items() if not v]
            if not rs["G0"][t]["ok"]:
                w = "NO WORD (G0 failed)"
            elif not agree:
                w = "NO WORD (second path disagrees)"
            elif fails:
                w = "NO WORD (twin failed: " + ", ".join(fails) + ")"
            else:
                w = rule
            out[t][f] = dict(word=w, rule_alone=rule, zF=zF, zB=zB, zG=zG, kA=kA, kB=kB, gB=gB, power_C1=p["C1"], power_G=p["G_m"],
                             twins_failed=fails)
            L.append(f"  {t} {f:9s}: {w}   [rule alone: {rule}; zF {zF:+.2f}, zB {zB:+.2f}, zG {zG:+.2f}; k_A {kA:+.4f}, k_B {kB:+.4f}, "
                     f"g_B {gB:+.4f}; power C1 {p['C1']:.2f}, G_m {p['G_m']:.2f}]")
    uv = rs["UV"]["2d"]; bUV = pw["expectations_UV"]["B*"]["val"]
    out["UV"] = {}
    for f in C.FOOTS:
        pu = pw["power_UV"][f]["power"]
        rule = C.uv_word(uv["val"], uv["sig"], bUV, pu)
        w = rule if pw["twins"]["UV_N"]["ok"] else "NO WORD (T-UV-N failed)"
        out["UV"][f] = dict(word=w, rule_alone=rule, D=uv["val"], sig=uv["sig"], bUV=bUV, power=pu)
        L.append(f"  U vs V {f:9s}: {w}   [D_UV {uv['val']:+.4f} +- {uv['sig']:.4f}; B* expects {bUV:+.4f}; power {pu:.2f}]")
    json.dump(out, open(os.path.join(C.HERE, "fa1_words.json"), "w"), indent=1, default=C.jdump)
    open(os.path.join(C.HERE, "fa1_words.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
