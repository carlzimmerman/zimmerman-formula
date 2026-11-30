#!/usr/bin/env python3
"""REB1 Part A / C, EXR2 (CRITERIA.md section 2; AMENDMENTS.md A2): exr2.py's main() run in full (EXR2_AMEND=A1),
writes redirected to runs/exr2_<mode>/, with
 - Cusp.__init__ wrapped to keep the lens ids, Cusp.solve (exr2.py:100-107) replaced by the adopted body of reb1_gas
   (law mode: the same code with the layout term off),
 - apec (exr2.py:74-83) rebuilt from EXR1's direct AtomDB 3.1.3 reader (A2), in every mode,
 - in every mode but law, one exact substitution: K5 (ESZ1's law-mode numbers) left out of the checks that gate words.
  nice -n 19 python3 -I -B reb1_exr2.py --mode law|adopted|Mm|Mp|memb_P|memb_F|memb_S|inmask_adopted [--mutate]
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json, math, time, builtins, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import reb1_gas as RG                                                 # noqa: E402
C, E, Z = RG.C, RG.E, RG.Z
SRC_DIR = os.path.join(RG.D12, "EXR2_wide_lens_xray_cusp_second"); SRC = os.path.join(SRC_DIR, "exr2.py")
ATOMDB = os.path.join(C.REPO, "_external_data", "exr1_erass1", "atomdb", "atomdb_v3.1.3")
CACHE = os.path.join(C.REPO, "_external_data", "exr2_erodat")
OLD = 'need = ["K1", "K2", "K3", "K4", "K6"] + ([] if MUT else ["K5"])'
NEW = 'need = ["K1", "K2", "K3", "K4", "K6"]'
MODES = dict(law=("law", 0.0, "EUC20", False), adopted=("adopted", 0.0, "EUC20", False), Mm=("adopted", -0.3, "EUC20", False),
             Mp=("adopted", 0.3, "EUC20", False), memb_P=("adopted", 0.0, "P", False), memb_F=("adopted", 0.0, "F", False),
             memb_S=("adopted", 0.0, "S", False), inmask_adopted=("adopted", 0.0, "EUC20", True), inmask_law=("law", 0.0, "EUC20", True))

def apec_direct(_atomdb_dir):
    """exr2's apec() contract on EXR1's direct AtomDB reader (A2): S[iz, j] in erg cm^3/s per bin on eb."""
    import exr1 as X1
    eb = np.geomspace(0.05, 20.0, 3001); emid = np.sqrt(eb[1:] * eb[:-1]); KERG = 1.602176634e-9
    AP = X1.Apec(ATOMDB, eb); KT = np.geomspace(0.03, 5.0, 60); ZMET = (0.0, 0.3)
    def spec(kT, Zm): return np.asarray(AP.at(AP.hhe + Zm * AP.met, kT), float) * emid * KERG
    S = np.zeros((len(ZMET), len(KT), len(emid)))
    for iz, Zm in enumerate(ZMET):
        for j, kT in enumerate(KT): S[iz, j] = spec(float(kT), Zm)
    return dict(eb=eb, KT=KT, S=S, spec=spec, version="AtomDB 3.1.3 direct (EXR1 reader, REB1 A2)")

def run(mode):
    lay, shift, memb, inmask = MODES[mode]; tag = mode + ("_MUTATE" if C.MUT else ""); out_dir = os.path.join(HERE, "runs", "exr2_" + tag)
    os.makedirs(out_dir, exist_ok=True); t0 = time.time()
    RG.GC.update(mode=lay, shift=shift, memb=memb, T=C.tables())
    text = open(SRC, encoding="utf-8").read(); nsub = text.count(OLD)
    if lay != "law":
        if nsub != 1: sys.exit("substitution matches %d times" % nsub)
        text = text.replace(OLD, NEW)
    os.environ["EXR2_AMEND"] = "A1"
    for k in ("EXR2_MUTATE", "ESZ1_MUTATE", "EUC1_MUTATE"): os.environ.pop(k, None)
    ns = {"__name__": "exr2_reb1", "__file__": SRC, "__builtins__": builtins}
    exec(compile(text, SRC, "exec"), ns)
    Cusp = ns["Cusp"]; init0 = Cusp.__init__; INFO = {}
    def init(self, rows):
        init0(self, rows); self._L = RG.Lenses([r["id"] for r in rows], self.z, self.RE, self.Re, self.n, self.Ms)
    def solve(self, a0, case, bs):                                   # exr2.py:100-107 with (i) and (ii)
        Mt = math.pi * self.RE ** 2 * E.EUCLID.sigcr(self.z, RG.L8.zs_case(self.z, case))
        b = RG.body(self._L, "G2", Mt, 10.0 ** bs, a0)
        Menc, rho, g = RG.field(self._L, "G2", self.r, b["Mg"], 10.0 ** bs, a0, b["fast"], self.gs0)
        Pr = Z.pressure(self.r, rho, g)
        with np.errstate(invalid="ignore", divide="ignore"): kT = np.where(rho > 0, Z.MU * Z.MP * Pr / np.maximum(rho, 1e-300), 0.0) / Z.KEV
        INFO["%s|%s|%+.2f" % (RG.footing(a0), case, bs)] = dict(n_fast=int(b["fast"].sum()), classes=b.get("classes"), Mg_med=float(np.median(b["Mg"] / RG.MSUN)),
                                                                frac_zero=float(np.mean(b["Mg"] <= 0)))
        return b["Mg"], kT, Z.gas_density_at("G2", b["Mg"], self.RE) / (Z.MUE * Z.MP) * 1.0e-6
    Cusp.__init__ = init; Cusp.solve = solve; ns["apec"] = apec_direct
    orig_load = E.load
    if inmask:
        Rm = {}
        import csv
        for t in RG.MASK_TABLES:
            for r in csv.DictReader(open(t, newline="")):
                if r["has_mask"] == "1": Rm[r["unique_identifier"]] = float(r["mask_radius_arcsec"])
        def load(d):
            rows, n = orig_load(d)
            for r in rows:
                rm = Rm.get(r["id"])
                if rm is None or not (r["te"] > 0.0) or not (r["n"] > 0.0): continue
                r["lm"] = r["lm"] - math.log10(float(E.M2D_frac(rm, r["te"], r["n"])))
            return rows, n
        E.load = load
    real_open = builtins.open; sreal = os.path.realpath(SRC_DIR); red = []
    def open_(file, m="r", *a, **k):
        if isinstance(file, (str, os.PathLike)) and any(c in m for c in "wax+"):
            p = os.path.realpath(os.fspath(file))
            if os.path.dirname(p) == sreal: red.append(os.path.basename(p)); file = os.path.join(out_dir, os.path.basename(p))
        return real_open(file, m, *a, **k)
    builtins.open = open_; sys.argv = [SRC, "--data-dir", C.DATA, "--cache-dir", CACHE, "--atomdb", ATOMDB]; code = 0; buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf): ns["main"]()
    except SystemExit as ex: code = ex.code if isinstance(ex.code, int) else (0 if ex.code is None else 9)
    finally: builtins.open = real_open; E.load = orig_load
    json.dump(dict(mode=mode, mutate=C.MUT, substitution_matches=nsub, substituted=lay != "law", exit=code, redirected=sorted(set(red)),
                   body=INFO, wall_s=round(time.time() - t0, 1)), open(os.path.join(out_dir, "driver.json"), "w"), indent=1)
    print(f"REB1 EXR2: mode {tag}; exit {code}; {time.time() - t0:.0f} s")

if __name__ == "__main__":
    run(sys.argv[sys.argv.index("--mode") + 1])
