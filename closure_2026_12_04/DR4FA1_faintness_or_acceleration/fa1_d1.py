#!/usr/bin/env python3
"""DR4FA1 D-FA1-01: information-only amended reading (existence condition F_s / sigma >= 2, amended twins).

  caffeinate -i nice -n 17 python3 -I -B fa1_d1.py twins   (mock skies only; before any data Delta)
  caffeinate -i nice -n 17 python3 -I -B fa1_d1.py data    (after fa1_run.py, fa1_check.py, fa1_words.py)
No word; the frozen words are unchanged.  POST HOC, information only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fa1_common as C  # noqa: E402
sys.path.pop(0)


def amended(x, kA, kB, gB, pc, pg, fe):
    if x["F_s"]["val"] / (x["F_s"]["sig"] * fe) < 2:
        return "NO ROW"
    return C.word(x["C1"]["val"], x["C1"]["sig"], x["G_m"]["val"], x["G_m"]["sig"], kA, kB, gB, pc, pg, fe)[0]


def twins():
    pw = json.load(open(os.path.join(C.HERE, "fa1_power.json")))
    amp, beta = pw["calibration"]["A_amp"], pw["calibration"]["beta"]
    E = pw["expectations"]; L = ["D-FA1-01 amended twins (information only; mock skies 0-9). " + C.HDR]; out = {}
    for t in C.TAGS:
        Pl = C.load_pool(t, with_data_vt=False)
        sp = C.build_specs(Pl, rows=["F_s", "C1", "G_m"])
        fe = pw["E1"][t]["factor"]; out[t] = {}

        def reads(fac_fn, tag):
            res = []
            for i in C.TWIN_SKIES:
                v = Pl.sky_v[i] if fac_fn is None else Pl.sky_v[i] * fac_fn(i)
                res.append({r: sp[r].sky(i, v, bkey=(tag,) if fac_fn is not None else ("base",)) for r in ("F_s", "C1", "G_m")})
            return res
        rN = reads(None, "base"); rB = reads(lambda i: C.faint_factor(Pl, beta), "tw_B*")
        for f in C.FOOTS:
            rA = reads(lambda i, f=f: C.law_factor(Pl, i, amp[f], f), "tw_A*_" + f)
            kA = E[t]["A*_" + f]["C1"]["val"]; kB = E[t]["B*"]["C1"]["val"]; gB = E[t]["B*"]["G_m"]["val"]
            pc, pg = pw["power"][t][f]["C1"], pw["power"][t][f]["G_m"]
            wA = [amended(x, kA, kB, gB, pc, pg, fe) for x in rA]
            wB = [amended(x, kA, kB, gB, pc, pg, fe) for x in rB]
            wN = [amended(x, kA, kB, gB, pc, pg, fe) for x in rN]
            TA = sum(w.startswith("ACCELERATION CARRIES IT") for w in wA)
            TB = sum(w.startswith("FAINTNESS CARRIES IT") for w in wB)
            TN = sum(w == "NO ROW" or w.startswith("NOT SEPARATED") for w in wN)
            ts = pw["twins"][t][f]["T_S"]; sr = pw["twins"][t][f]["sigma_red"]
            red_scr = np.array([x["red_scr_z"] * sr for x in ts])
            TSa = sum(x["red_true_z"] >= 2 for x in ts)
            sem = red_scr.std(ddof=1) / np.sqrt(len(red_scr))
            TSb = abs(red_scr.mean()) < 2 * sem
            ok = dict(T_A=TA >= 8, T_B=TB >= 8, T_N=TN >= 9, T_S=bool(TSa >= 8 and TSb))
            out[t][f] = dict(T_A=TA, T_B=TB, T_N=TN, T_S_true=TSa, red_scr_mean=float(red_scr.mean()), red_scr_sem=float(sem),
                             ok=ok, all_ok=bool(all(ok.values())), words_A=wA, words_B=wB, words_N=wN,
                             Fs_z_newton=[x["F_s"]["z"] for x in rN])
            L.append(f"  {t} {f:9s}: T-A' {TA}/10, T-B' {TB}/10, T-N' {TN}/10, T-S' true {TSa}/10, scrambled mean Red "
                     f"{red_scr.mean():+.4f} +- {sem:.4f} (SEM) -> " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ok.items()))
            L.append(f"      words A*: {sorted(set(wA))}; B*: {sorted(set(wB))}; N: {sorted(set(wN))}")
    json.dump(out, open(os.path.join(C.HERE, "fa1_d1_twins.json"), "w"), indent=1, default=C.jdump)
    open(os.path.join(C.HERE, "fa1_d1_twins.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def data():
    pw = json.load(open(os.path.join(C.HERE, "fa1_power.json")))
    tw = json.load(open(os.path.join(C.HERE, "fa1_d1_twins.json")))
    rs = json.load(open(os.path.join(C.HERE, "fa1_results.json")))
    wd = json.load(open(os.path.join(C.HERE, "fa1_words.json")))
    E = pw["expectations"]; L = ["D-FA1-01 amended reading on the data (information only, no word). " + C.HDR]; out = {}
    for t in C.TAGS:
        R = rs["rows"][t]; out[t] = {}
        x = {r: R[r] for r in ("F_s", "C1", "G_m")}
        for f in C.FOOTS:
            kA = E[t]["A*_" + f]["C1"]["val"]; kB = E[t]["B*"]["C1"]["val"]; gB = E[t]["B*"]["G_m"]["val"]
            a = amended(x, kA, kB, gB, pw["power"][t][f]["C1"], pw["power"][t][f]["G_m"], pw["E1"][t]["factor"])
            ok = tw[t][f]["all_ok"] and wd[t]["second_path_agree"] and rs["G0"][t]["ok"]
            out[t][f] = dict(amended=a if ok else "NOT GIVEN (an amended twin, G0 or the second path failed)", rule=a, frozen=wd[t][f]["word"])
            L.append(f"  {t} {f:9s}: frozen {wd[t][f]['word']} | amended (information) {out[t][f]['amended']}")
    json.dump(out, open(os.path.join(C.HERE, "fa1_d1_data.json"), "w"), indent=1, default=C.jdump)
    open(os.path.join(C.HERE, "fa1_d1_data.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    {"twins": twins, "data": data}[sys.argv[1]]()
