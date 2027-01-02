#!/usr/bin/env python3
"""STC1 grader: the words of FROZEN_CRITERIA.md section 4 from the outputs of stc1.py and stc1_p1.py.

    python3 -I -B stc1_grade.py      -> stc1_grade.out, stc1_grade.json

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__))
PLINE = (289.8, 313.8); LOG = []


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def J(name):
    return json.load(open(os.path.join(HERE, name)))


def main():
    ck = J("stc1_checks_none.json"); ck4 = J("stc1_checks_SB4.json"); ck5 = J("stc1_checks_SB5.json")
    out = {}
    for f in ("canonical", "alt"):
        rows = J(f"stc1_main_{f}_none.json"); p1 = J(f"stc1_p1_{f}.json"); c5 = J(f"stc1_c5_{f}.json")
        s1, s2, s3, s5 = (J(f"stc1_main_{f}_{s}.json") for s in ("SB1", "SB2", "SB3", "SB5"))
        known = dict(C1=ck[f"C1_{f}"], C2=ck["C2"], C3=ck["C3"], C4=ck[f"C4_{f}"], C5=c5["ok"], C6=ck["C6"],
                     C7=all(r["C7"] is True for r in rows))
        bites = dict(SB1=all(not (PLINE[0] <= r["M"]["Phi400"] <= PLINE[1]) for r in s1),
                     SB2=all(not r["AGREE"] for r in s2),
                     SB3=all((not r["conv"]) or (not r["AGREE"]) for r in s3),
                     SB4=not ck4[f"C1_{f}"],
                     SB5=(not ck5["C6"]) and all(not r["kz11"]["holds"] for r in s5))
        say(f"== {f}")
        say("   known answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in known.items()))
        say("   sabotages: " + ", ".join(f"{k} {'bites' if v else 'DOES NOT BITE'}" for k, v in bites.items()))
        table = []
        for r, q in zip(rows, p1):
            assert tuple(r["layout"]) == tuple(q["layout"])
            dk = r["M"]["KZ1.1"] / q["M"]["KZ1.1"] - 1
            ag = r["AGREE"] and abs(dk) <= 0.02
            table.append(dict(layout=r["layout"], agree=ag, dkz11=dk, windows=r["all_windows"], holds=r["kz11"]["holds"],
                              nagree=len(r["kz11"]["agree"]), tension=r["kz11"]["tension"]))
            a = r["agree"]
            say(f"   {tuple(r['layout'])}: AQUAL dPhi400 {a['aq_p']:+.4f} dKZ {a['aq_k']:+.4f} dvc {a['aq_v']:+.4f} | M dPhi400 {a['p']:+.4f} "
                f"dKZ {a['k']:+.4f} dvc {a['v0']:+.4f} {a['v12']:+.4f} {a['v16']:+.4f} | KZ1.1 {r['M']['KZ1.1']:.2f} vs P1 {q['M']['KZ1.1']:.2f} ({dk:+.4f}) "
                f"| AGREE {ag} tight {r['tight']} | windows {'ALL' if r['all_windows'] else 'no'} | 1.1: agree {len(r['kz11']['agree'])} of 6, tension {r['kz11']['tension']} "
                f"(P1: agree {len(q['kz11']['agree'])}, tension {q['kz11']['tension']})")
        agree = all(t["agree"] for t in table) and any(t["windows"] for t in table)
        win = [t for t in table if t["windows"]]
        if not (all(known.values()) and all(bites.values())):
            w = "NOT EVALUABLE (" + ", ".join([k for k, v in known.items() if not v] + [k for k, v in bites.items() if not v]) + ")"
        elif not agree:
            w = "PROGRAMS DISAGREE"
        elif any(t["holds"] for t in win):
            w = f"CONFIRMED (1.1-kpc line holds on {sum(t['holds'] for t in win)} of {len(win)} layouts inside all windows)"
        elif all(len(t["tension"]) >= 2 for t in win):
            w = "BROKEN AT 1.1 kpc"
        else:
            w = "CONFIRMED NEAR 0.4 ONLY"
        say(f"   WORD {f}: {w}")
        out[f] = dict(known=known, bites=bites, table=table, word=w)
    json.dump(out, open(os.path.join(HERE, "stc1_grade.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, "stc1_grade.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
