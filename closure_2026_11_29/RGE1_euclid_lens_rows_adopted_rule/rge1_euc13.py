#!/usr/bin/env python3
"""RGE1 gate G3 (FROZEN_CRITERIA.md dad9ec1087): EUC18's population gate with the adopted layout.
EUC13's committed euc13.py runs UNMODIFIED under its own path, EUC1's loader wrapped as EUC18's driver does
(lm - log10 f, masks from EUC17's table; R_e x 1.25 in the F1b modes) and EUC1's engine wrapped by rge1_layout.
Every file EUC13 writes into its own folder goes to runs/euc13_<mode>/ here.
  nice -n 19 python3 -I -B rge1_euc13.py --mode law|adopted|Mm|Mp|F1b_law|F1b_adopted
  nice -n 19 python3 -I -B rge1_euc13.py --collect      -> rge1_euc13.json / .out (KA6 for G3, words, labels)
The tables come from rge1_run.py's cache (built there; not committed). kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, io, csv, json, math, time, builtins, runpy, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import rge1_layout as RL
D12 = os.path.join(REPO, "closure_2026_11_12"); SRC_DIR = os.path.join(D12, "EUC13_population_source_gate"); SRC = os.path.join(SRC_DIR, "euc13.py")
DATA = os.path.join(REPO, "_external_data", "euclid_dr1_eclipse"); LIT = os.path.join(REPO, "_external_data", "euc10_published_source_z", "lit")
MASKS = os.path.join(REPO, "closure_2026_11_13", "EUC17_mask_aperture_mass_reread", "euc17_masks.csv")
EUC18R = os.path.join(REPO, "closure_2026_11_14", "EUC18_mask_mass_population_gate_reread", "runs")
MODES = dict(law=("law", 0.0, 1.0), adopted=("adopted", 0.0, 1.0), Mm=("adopted", -0.3, 1.0), Mp=("adopted", 0.3, 1.0),
             F1b_law=("law", 0.0, 1.25), F1b_adopted=("adopted", 0.0, 1.25))
FOOTS = RL.FOOTS

def run(mode):
    lay, shift, scale = MODES[mode]; out_dir = os.path.join(HERE, "runs", "euc13_" + mode); os.makedirs(out_dir, exist_ok=True); t0 = time.time()
    E = RL.import_euc1(); RL.install(E)
    cache = os.path.join(HERE, "rge1_tables.npz")
    if lay != "law":
        if not os.path.exists(cache): sys.exit("table cache missing: run rge1_run.py first")
        RL.CFG["tables"] = RL.tables(cache=cache)
    RL.CFG.update(mode=lay, shift=shift, fast=True, fast_ids=RL.membership())
    R = {r["unique_identifier"]: float(r["mask_radius_arcsec"]) for r in csv.DictReader(open(MASKS, newline="")) if r["has_mask"] == "1"}
    orig_load = E.load; info = dict(mode=mode, layout=lay, shift=shift, re_scale=scale, source=os.path.relpath(SRC, REPO))
    def load(data_dir):
        rows, n = orig_load(data_dir); nshift = 0
        for r in rows:
            rm = R.get(r["id"])
            if rm is None or not (r["te"] > 0.0) or not (r["n"] > 0.0): continue
            r["lm"] = r["lm"] - math.log10(float(E.M2D_frac(rm, r["te"] * scale, r["n"]))); nshift += 1
        Pm, _ = E.select(rows, ("A",)); miss = [r["id"] for r in Pm if r["id"] not in R]
        info.update(shifted=nshift, P=len(Pm), P_without_mask=len(miss))
        if miss: print("RGE1 driver: lenses of P without a mask; stopping."); sys.exit(4)
        return rows, n
    E.load = load
    real_open = builtins.open; sreal = os.path.realpath(SRC_DIR); red = []
    def open_(file, m="r", *a, **k):
        if isinstance(file, (str, os.PathLike)) and any(c in m for c in "wax+"):
            p = os.path.realpath(os.fspath(file))
            if os.path.dirname(p) == sreal: red.append(os.path.basename(p)); file = os.path.join(out_dir, os.path.basename(p))
        return real_open(file, m, *a, **k)
    for k in ("EUC13_MUTATE", "EUC1_MUTATE"): os.environ.pop(k, None)
    builtins.open = open_; sys.argv = [SRC, "--data-dir", DATA, "--lit", LIT]; code = 0; buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf): runpy.run_path(SRC, run_name="__main__")
    except SystemExit as ex: code = ex.code if isinstance(ex.code, int) else (0 if ex.code is None else 9)
    finally: builtins.open = real_open; E.load = orig_load
    info.update(source_exit_code=code, redirected=sorted(set(red)), wall_s=round(time.time() - t0, 1), cpu_s=round(time.process_time(), 1), engines=dict(RL.STAT))
    json.dump(info, open(os.path.join(out_dir, "driver.json"), "w"), indent=1)
    print(f"RGE1 EUC13 driver: mode {mode}; source exit {code}; {info.get('shifted', 0)} lenses shifted; {time.time() - t0:.0f} s")

def collect():
    OUT = []
    def P(s=""): print(s); OUT.append(s)
    def rd(mode): return json.load(open(os.path.join(HERE, "runs", "euc13_" + mode, "euc13_results.json")))
    def same(a, b, tol=1e-9):
        if isinstance(a, dict): return isinstance(b, dict) and sorted(a) == sorted(b) and all(same(a[k], b[k], tol) for k in a)
        if isinstance(a, list): return isinstance(b, list) and len(a) == len(b) and all(same(x, y, tol) for x, y in zip(a, b))
        if isinstance(a, float) or isinstance(b, float): return abs(float(a) - float(b)) <= tol
        return a == b
    have = {m: os.path.exists(os.path.join(HERE, "runs", "euc13_" + m, "euc13_results.json")) for m in MODES}
    P("RGE1 gate G3 (EUC18's population gate through EUC13) with the adopted layout. Criteria dad9ec1087.")
    P("runs present: " + ", ".join(f"{m} {'yes' if v else 'NO'}" for m, v in have.items()))
    R18 = {m: json.load(open(os.path.join(EUC18R, m, "euc13_results.json"))) for m in ("primary", "F1b")}
    RUN = {m: rd(m) for m in MODES if have[m]}
    ka = {}
    for mine, theirs in (("law", "primary"), ("F1b_law", "F1b")):
        if mine in RUN: ka[mine] = same(RUN[mine]["gate"], R18[theirs]["gate"]) and same(RUN[mine]["members"], R18[theirs]["members"])
        else: ka[mine] = False
        P(f"{'PASS' if ka[mine] else 'FAIL'} KA6 G3 {mine}: gate block and members equal EUC18's runs/{theirs}/euc13_results.json to 1e-9")
    RES = dict(lane="RGE1", gate="G3", KA6=ka, runs={m: RUN[m]["gate"] for m in RUN})
    if not all(ka.values()) or "adopted" not in RUN:
        P("A known answer fails or the primary run is missing: G3 prints no label.")
    else:
        COM = R18["primary"]["gate"]; RES["labels"] = {}
        P("\n| gate | footing | members, b_med intervals (law mode -> adopted) | f25 intervals (law mode -> adopted) | Q1 committed -> adopted | Q2 committed -> adopted |")
        P("|---|---|---|---|---|---|")
        for nm in FOOTS:
            a, l_ = RUN["adopted"]["gate"][nm], RUN["law"]["gate"][nm]
            bm = "; ".join(f"{mm} [{x['lo']:+.4f}, {x['hi']:+.4f}] -> [{y['lo']:+.4f}, {y['hi']:+.4f}]" for mm, x, y in zip(a["members"], l_["b_med"], a["b_med"]))
            ff = "; ".join(f"[{x['lo']:.4f}, {x['hi']:.4f}] -> [{y['lo']:.4f}, {y['hi']:.4f}]" for x, y in zip(l_["f25"], a["f25"]))
            P(f"| G3 | {nm} | {bm} | {ff} | {COM[nm]['word']} -> {a['word']} | {COM[nm]['f25_word']} -> {a['f25_word']} |")
        for q, key in (("Q1", "word"), ("Q2", "f25_word")):
            RES["labels"][q] = {}
            for nm in FOOTS:
                w = RUN["adopted"]["gate"][nm][key]; br = [m for m in ("Mm", "Mp", "F1b_adopted") if m in RUN]
                diff = [m for m in br if RUN[m]["gate"][nm][key] != w]; missing = [m for m in ("Mm", "Mp", "F1b_adopted") if m not in RUN]
                lab = ("READING UNCHANGED" if w == COM[nm][key] else "READING CHANGED") + (", FRAGILE" if diff else ", ROBUST")
                RES["labels"][q][nm] = dict(committed=COM[nm][key], adopted=w, label=lab, flips=diff, brackets_missing=missing,
                                             brackets={m: RUN[m]["gate"][nm][key] for m in br})
                P(f"  {q} {nm}: committed {COM[nm][key]}; adopted {w}; brackets " + ", ".join(f"{m} {RUN[m]['gate'][nm][key]}" for m in br) + f" -> {lab}" + (f" (brackets not run: {missing})" if missing else ""))
        P("\nBrackets, f25 lowest lower bound over members / largest b_med upper bound:")
        for m in RUN:
            P(f"  {m:12s} " + " | ".join(f"{nm} f25 lo min {min(x['lo'] for x in RUN[m]['gate'][nm]['f25']):.4f}, b_med hi max {max(x['hi'] for x in RUN[m]['gate'][nm]['b_med']):+.4f}" for nm in FOOTS))
        P("\nMembers (point b_med, f25), law mode -> adopted:")
        for mm in RUN["adopted"]["members"]:
            for nm in FOOTS:
                x, y = RUN["law"]["members"][mm][nm], RUN["adopted"]["members"][mm][nm]
                P(f"  {mm} {nm}: b_med {x['med']['point']:+.4f} -> {y['med']['point']:+.4f}; f25 {x['f25']['point']:.4f} -> {y['f25']['point']:.4f}")
    P("kappa = 1/2 and 5.41 FITTED. Adopts nothing, relabels nothing.")
    json.dump(RES, open(os.path.join(HERE, "rge1_euc13.json"), "w"), indent=1)
    open(os.path.join(HERE, "rge1_euc13.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    if "--collect" in sys.argv: collect()
    else: run(sys.argv[sys.argv.index("--mode") + 1])
