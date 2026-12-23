#!/usr/bin/env python3
"""MBF7 nphi 16 check (FROZEN_LINES.md, POST HOC): grade the nphi 16 reruns by N1 and N2 and compare with nphi 8.

Reads runs/*np16*.json (this folder), MBF7's production nphi 8 runs (../MBF7_circular_numerics/runs, read only) and
MBF8's single-stream stream-on circular runs (../MBF8_circular_blind/out, read only, information). Writes COMPARE.md
and compare.json here. word() is MBF7's own rule (../MBF7_circular_numerics/mbf7_aggregate.py), copied unchanged.
Information only; adopts nothing; moves no gate word; footings never pooled.
"""
import glob, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
LANE7 = os.path.join(HERE, "..", "MBF7_circular_numerics", "runs")
LANE8 = os.path.join(HERE, "..", "MBF8_circular_blind", "out")
AU = 1.495978707e11
TEND = 1.5
LATE = 0.05     # t_M: "within 0.05 t_M of nphi 8's time"


def word(fs, settled, long_enough):
    if all(f is not None and f < 0.5 for f in fs):
        return "STRIPPED"
    if all(f is not None and f >= 0.9 for f in fs) and all(settled) and long_enough:
        return "KEPT"
    return "PARTIAL"


def one(pat):
    fs = glob.glob(pat)
    if len(fs) != 1:
        raise SystemExit(f"{pat}: {fs}")
    return json.load(open(fs[0]))


def series_f(d):
    out = {}
    for rec in d["series"]:
        out[round(rec["t"], 6)] = {r: v["avg"] for r, v in rec["f_efe"].items()}
    return out


def main():
    res, L = {}, []
    L.append("# MBF7 nphi 16 check: comparison (written by compare_nphi16.py)")
    L.append("")
    L.append("POST HOC (FROZEN_LINES.md). Wide binary, single-stream reading with the host's charge streaming past, MBF7's "
             "solver unchanged, nphi 16 against MBF7's production nphi 8. Information only; adopts nothing; no gate word "
             "moves; footings never pooled.")
    L.append("")
    L.append("| footing | nphi | stop | hold solve lost at (t_M) | residual at the loss | largest monopole flux / host flux (a0) | "
             "last printed t | f_EFE then, 5 / 10 / 20 kAU | runtime (s) |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for fo in ("canonical", "alt"):
        d16 = one(os.path.join(HERE, "runs", f"WB_{fo}_SS_P1C1K1_*_stcirc_*_xlo_np16_rout2000_corepass.json"))
        d8 = one(os.path.join(LANE7, f"WB_{fo}_SS_P1C1K1_*_stcirc_*_xlo_np8_rout2000_corepass.json"))
        radii = sorted(d16["series"][0]["f_efe"].keys(), key=float)
        e = {}
        for nphi, d in ((16, d16), (8, d8)):
            bd = d["breakdown"]
            last = d["final"]
            fl = [last["f_efe"][r]["avg"] for r in radii]
            e[nphi] = dict(stop=d["stop_reason"], loss_t=(bd["t"] if bd else None), loss_error=(bd["error"] if bd else None),
                           loss_flux=(bd.get("max_monopole_flux") if bd else None), host_flux=(bd.get("host_flux") if bd else None),
                           loss_f=([bd["f_efe_last"][r]["avg"] for r in radii] if bd else None),
                           t_last=last["t"], f_last=fl, runtime=d["runtime_s"], max_hold_residual=d["max_hold_residual"],
                           settled=[d["settled"][r]["settled"] for r in radii])
            res_txt = "-"
            if bd and "residual" in bd["error"]:
                res_txt = bd["error"].split("residual")[-1].strip(" )")
            fl_txt = (f"{bd.get('max_monopole_flux', float('nan')):.3f} / {bd.get('host_flux', float('nan')):.3f}" if bd else "-")
            L.append(f"| {fo} | {nphi} | {d['stop_reason']} | {('%.4f' % bd['t']) if bd else '-'} | {res_txt} | {fl_txt} | "
                     f"{last['t']:.3f} | {' / '.join('%.4f' % x for x in fl)} | {d['runtime_s']:.0f} |")
        t8 = e[8]["loss_t"]
        lost16 = e[16]["loss_t"]
        n1 = lost16 is None or lost16 > t8
        reached = e[16]["stop"] == "tend"
        n2 = None
        if n1 and reached:
            n2 = word(e[16]["f_last"], e[16]["settled"], False)
        if lost16 is None and reached:
            outcome = "N1 MET, reached 1.5 t_M: the nphi 8 loss was a limit of the azimuthal grid"
        elif lost16 is not None and abs(lost16 - t8) <= LATE:
            outcome = "lost within 0.05 t_M of nphi 8: no sign of an azimuthal grid limit"
        elif lost16 is not None and lost16 > t8 + LATE:
            fs = e[16]["loss_f"]
            if any(x >= 0.5 for x in fs):
                outcome = "lost more than 0.05 t_M later with f_EFE >= 0.5 at a graded radius: grid matters, not settled"
            else:
                outcome = "lost more than 0.05 t_M later with f_EFE < 0.5 at every graded radius (case not named in the frozen lines)"
        elif lost16 is not None and lost16 < t8 - LATE:
            outcome = "lost more than 0.05 t_M EARLIER than nphi 8 (case not named in the frozen lines)"
        else:
            outcome = f"stopped: {e[16]['stop']} at t = {e[16]['t_last']:.3f} (N2 NOT EVALUABLE if N1 met)"
        s16, s8 = series_f(d16), series_f(d8)
        common = sorted(set(s16) & set(s8))
        dmax = [max((abs(s16[t][r] - s8[t][r]) for t in common), default=None) for r in radii]
        e8_tag = "can" if fo == "canonical" else "alt"
        m8f = os.path.join(LANE8, f"C_WB_{e8_tag}_SSon.json")
        m8 = json.load(open(m8f))["f_efe_final"] if os.path.exists(m8f) else None
        res[fo] = dict(nphi16=e[16], nphi8=e[8], N1=bool(n1), N2_word=n2, outcome=outcome,
                       max_abs_df_common=dmax, common_t=[common[0], common[-1]] if common else None,
                       mbf8_SSon_end=m8)
    L.append("")
    L.append("| footing | N1 (passes nphi 8's loss time without a loss) | N2 word (MBF7's rule, if N1 met and 1.5 t_M reached) | "
             "outcome (frozen lines) | largest abs(f16 - f8) over shared times, 5 / 10 / 20 kAU | MBF8 stream-on end (0.25 r_M core) |")
    L.append("|---|---|---|---|---|---|")
    for fo in ("canonical", "alt"):
        r = res[fo]
        dm = " / ".join("%.4f" % x for x in r["max_abs_df_common"]) if r["max_abs_df_common"][0] is not None else "-"
        ct = (" (t %.2f to %.2f)" % tuple(r["common_t"])) if r["common_t"] else ""
        m8 = " / ".join("%.3f" % x for x in r["mbf8_SSon_end"]) if r["mbf8_SSon_end"] else "-"
        L.append(f"| {fo} | {'MET' if r['N1'] else 'MISSED'} | {r['N2_word'] or '-'} | {r['outcome']} | {dm}{ct} | {m8} |")
    open(os.path.join(HERE, "COMPARE.md"), "w").write("\n".join(L) + "\n")
    json.dump(res, open(os.path.join(HERE, "compare.json"), "w"), indent=1)
    print("\n".join(L))


if __name__ == "__main__":
    main()
