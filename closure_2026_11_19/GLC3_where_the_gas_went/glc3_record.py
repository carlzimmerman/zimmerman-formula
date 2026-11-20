#!/usr/bin/env python3
"""GLC3 record-grader driver (KiDS 15 keys, X-COP, groups, SPARC): CAG3's KiDS driver text (cag3_kids.py = SHP20's driver around ZN4's
grader) exec'd read-only as K2S1 does (SBC1 A2 c_f-table path, constant f* per job), with the GLC3 outskirts gas (glc3_gas.py,
NOT ADOPTED) installed into X30's namespace NX before the record grades; optional CAG3 rule K2 on top (second reading).
    python3 -I glc3_record.py JOB [JOB ...]     JOB = NAME_FS, NAME in OFF, R2M1, K2M1, R2MUT, K2MUT, R2P24, R2CL, R2UP, R2DN
Serial, one grader subprocess at a time (nice 19). kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
sys.dont_write_bytecode = True; sys.path.insert(0, HERE); import glc3_gas as GG; sys.path.pop(0)
C3 = os.path.join(UP, "CAG3_form_b_cluster_amplitude_diagnosis"); SRC = open(os.path.join(C3, "cag3_kids.py")).read()
a = 'CJ = os.path.join(HERE8, "cache_jobs")'; assert SRC.count(a) == 1
SRC = SRC.replace(a, f'CJ = {os.path.join(HERE, "cache_jobs")!r}')
b = "_s('{int(gas)}', '{abs(hash(gas)) % 10 ** 8}')"; assert SRC.count(b) == 1   # SBC1 A2: every job reads the identical fs0.034 c_f table
SRC = SRC.replace(b, b + "\n_s('t = os.path.join(CE1, f\"CE1_med_fs{fs}_cf_table.json\")', 't = os.path.join(CE1, \"CE1_med_fs0.034_cf_table.json\")')")
K = SRC.rindex("\nif __name__ == \"__main__\":"); NSD = {"__file__": os.path.join(C3, "cag3_kids.py"), "__name__": "glc3_ro"}
exec(compile(SRC[:K], "cag3_kids_ro", "exec"), NSD)
AN = json.load(open(os.path.join(HERE, "glc3_anchors.json")))["anchors"]
GDEF = 'def grade_clusters(foot, rule=True, tag="A_c2b_refit"):'
CFG = {"OFF": (dict(mode="off"), None), "R2M1": (dict(mode="M1", anch=AN["primary"]), None), "K2M1": (dict(mode="M1", anch=AN["primary"]), {"mode": "K2"}),
       "R2MUT": (dict(mode="M1", anch=AN["primary"], mut=True), None), "K2MUT": (dict(mode="M1", anch=AN["primary"], mut=True), {"mode": "K2"}),
       **{f"R2{v}": (dict(mode="M1", anch=AN[v]), None) for v in ("P24", "CL", "UP", "DN")}}
def xfile(gcfg, rcfg):
    inj = (f"NX['NAT_h'] = NAT_h; NX['NAT_OM'] = NAT_OM; NX['GLC3_STAT'] = []\nNX['GLC3_CFG'] = {gcfg!r}\nexec({GG.GLC3_SRC!r}, NX)\nPREP.clear()\n")
    x = NSD["G5"] + "sub(" + repr(GDEF) + ", " + repr(inj) + " + " + repr(GDEF) + ")\n"
    if rcfg is not None:
        code = f"CAG_CFG = {rcfg!r}\n" + NSD["SHP_CODE"]; x += "sub(" + repr(GDEF) + ", " + repr(code) + " + " + repr(GDEF) + ")\n"
    return x
CJ = os.path.join(HERE, "cache_jobs"); os.makedirs(CJ, exist_ok=True)
def job(name, fs):
    f = os.path.join(CJ, f"{name}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    try: R = NSD["run"](fs, "fs", xfile(*CFG[name]), NSD["SH"])
    except KeyboardInterrupt: sys.exit(75)
    FE = ("canonical", "alt")
    O = dict(cfg=repr(CFG[name]), fs=fs, cells={ft: NSD["cellsf"](R, ft) for ft in FE}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FE},
             groups={ft: R["grader"][ft]["groups"] for ft in FE}, sparc={ft: R["grader"][ft]["sparc"] for ft in FE}, zn1=R["zn1"],
             xcop_info={ft: R["footings"][ft].get("info") for ft in FE})
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
if __name__ == "__main__":
    for j in sys.argv[1:]:
        name, fs = j.rsplit("_", 1); t0 = time.time(); O = job(name, fs)
        for ft in ("canonical", "alt"):
            c = O["cells"][ft]
            print(f"{name} f* {fs} {ft} " + " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} Mall {c[h]['G-OUT-Mall']['Z']:+.3f} all {c[h]['G-OUT-all']['Z']:+.3f} T3 {c[h]['G-MID-T3']['Z']:+.3f} IN {c[h]['G-IN-all']['Z']:+.3f}" for h in c)
                  + f" X-COP {O['xcop'][ft]['mean']:+.4f} {O['xcop'][ft]['rms']:.4f} groups Z {O['groups'][ft]['Z']:+.3f}  ({time.time() - t0:.0f} s)", flush=True)
