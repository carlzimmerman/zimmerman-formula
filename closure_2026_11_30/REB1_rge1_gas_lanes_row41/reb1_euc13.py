#!/usr/bin/env python3
"""REB1 G3 driver (CRITERIA.md sections 3 and 4): RGE1's rge1_euc13.run re-stated with outputs in this folder.
EUC13's committed euc13.py runs UNMODIFIED; EUC1's loader wrapped as EUC18's driver does (lm - log10 f, EUC17's masks,
R_e x scale); EUC1's engine wrapped by RGE1's rge1_layout.
  nice -n 19 python3 -I -B reb1_euc13.py --mode F1a_law|F1a_adopted|memb_P|memb_F|memb_S [--mutate]
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, io, csv, json, math, time, builtins, runpy, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import reb1_common as C                                               # noqa: E402
RL = C.RL; REPO = C.REPO
SRC_DIR = os.path.join(REPO, "closure_2026_11_12", "EUC13_population_source_gate"); SRC = os.path.join(SRC_DIR, "euc13.py")
LIT = os.path.join(REPO, "_external_data", "euc10_published_source_z", "lit")
MASKS = os.path.join(REPO, "closure_2026_11_13", "EUC17_mask_aperture_mass_reread", "euc17_masks.csv")
# mode: (layout, shift, R_e scale, membership)
MODES = dict(F1a_law=("law", 0.0, 0.80, "EUC20"), F1a_adopted=("adopted", 0.0, 0.80, "EUC20"),
             memb_P=("adopted", 0.0, 1.0, "P"), memb_F=("adopted", 0.0, 1.0, "F"), memb_S=("adopted", 0.0, 1.0, "S"))

def run(mode):
    lay, shift, scale, memb = MODES[mode]; tag = mode + ("_MUTATE" if C.MUT else "")
    out_dir = os.path.join(HERE, "runs", "euc13_" + tag); os.makedirs(out_dir, exist_ok=True); t0 = time.time()
    E = RL.import_euc1(); RL.install(E)
    if lay != "law": RL.CFG["tables"] = C.tables()
    RL.CFG.update(mode=lay, shift=shift, fast=True, fast_ids=C.membership(memb))
    R = {r["unique_identifier"]: float(r["mask_radius_arcsec"]) for r in csv.DictReader(open(MASKS, newline="")) if r["has_mask"] == "1"}
    orig_load = E.load; info = dict(mode=mode, layout=lay, shift=shift, re_scale=scale, membership=memb, mutate=C.MUT,
                                    n_fast={ft: len(RL.CFG["fast_ids"][ft]) for ft in C.FOOTS}, source=C.rel(SRC))
    def load(data_dir):
        rows, n = orig_load(data_dir); nshift = 0
        for r in rows:
            rm = R.get(r["id"])
            if rm is None or not (r["te"] > 0.0) or not (r["n"] > 0.0): continue
            r["lm"] = r["lm"] - math.log10(float(E.M2D_frac(rm, r["te"] * scale, r["n"]))); nshift += 1
        Pm, _ = E.select(rows, ("A",)); miss = [r["id"] for r in Pm if r["id"] not in R]
        info.update(shifted=nshift, P=len(Pm), P_without_mask=len(miss))
        if miss: print("REB1 driver: lenses of P without a mask; stopping."); sys.exit(4)
        return rows, n
    E.load = load
    real_open = builtins.open; sreal = os.path.realpath(SRC_DIR); red = []
    def open_(file, m="r", *a, **k):
        if isinstance(file, (str, os.PathLike)) and any(c in m for c in "wax+"):
            p = os.path.realpath(os.fspath(file))
            if os.path.dirname(p) == sreal: red.append(os.path.basename(p)); file = os.path.join(out_dir, os.path.basename(p))
        return real_open(file, m, *a, **k)
    for k in ("EUC13_MUTATE", "EUC1_MUTATE"): os.environ.pop(k, None)
    builtins.open = open_; sys.argv = [SRC, "--data-dir", C.DATA, "--lit", LIT]; code = 0; buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf): runpy.run_path(SRC, run_name="__main__")
    except SystemExit as ex: code = ex.code if isinstance(ex.code, int) else (0 if ex.code is None else 9)
    finally: builtins.open = real_open; E.load = orig_load
    info.update(source_exit_code=code, redirected=sorted(set(red)), wall_s=round(time.time() - t0, 1), engines=dict(RL.STAT))
    json.dump(info, open(os.path.join(out_dir, "driver.json"), "w"), indent=1)
    print(f"REB1 EUC13 driver: mode {tag}; source exit {code}; {info.get('shifted', 0)} lenses shifted; {time.time() - t0:.0f} s")

if __name__ == "__main__":
    run(sys.argv[sys.argv.index("--mode") + 1])
