#!/usr/bin/env python3
"""GLC2 record-grader driver: CAG3's KiDS driver text (cag3_kids.py = SHP20's driver around ZN4's grader) exec'd read-only, with
GLC2's frozen rules file (glc2_rules.py, candidate G2 STAR-CLOSURE, NOT ADOPTED) in place of CAG3's; one f* per job, run AT the
reading f* (no interpolation across lambda's max() kink); SBC1's A2 c_f-table path; cache in THIS lane.
    python3 -I glc2_record.py            (all frozen jobs; serial, one grader subprocess at a time, nice 19)
kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
C3 = os.path.join(UP, "CAG3_form_b_cluster_amplitude_diagnosis"); SB = os.path.join(UP, "SBC1_cluster_stellar_budget")
SRC = open(os.path.join(C3, "cag3_kids.py")).read()
def rep(a, b):
    global SRC
    assert SRC.count(a) == 1, a
    SRC = SRC.replace(a, b)
rep('CJ = os.path.join(HERE8, "cache_jobs")', f'CJ = {os.path.join(HERE, "cache_jobs")!r}')
rep('SHP_CODE = open(os.path.join(HERE8, "cag3_rules.py")).read()', f'SHP_CODE = open({os.path.join(HERE, "glc2_rules.py")!r}).read()')
b = "_s('{int(gas)}', '{abs(hash(gas)) % 10 ** 8}')"   # SBC1 A2: every job reads the identical fs0.034 c_f table
rep(b, b + "\n_s('t = os.path.join(CE1, f\"CE1_med_fs{fs}_cf_table.json\")', 't = os.path.join(CE1, \"CE1_med_fs0.034_cf_table.json\")')")
K = SRC.rindex("\nif __name__ == \"__main__\":"); NSD = {"__file__": os.path.join(C3, "cag3_kids.py"), "__name__": "glc2_ro"}
exec(compile(SRC[:K], "cag3_kids_ro", "exec"), NSD)
SJ = json.load(open(os.path.join(SB, "sbc1_stars.json"))); KD = SJ["kids"]; XM = SJ["xcop"]["med"]
F4 = lambda x: f"{x:.4f}"
BR = {"primary": (KD["A22c"]["med"], KD["A22c"]["terc"][2], XM["fs_primary"][0]),
      "icl0": (KD["A22_icl0"]["med"], KD["A22_icl0"]["terc"][2], XM["fs_A22_icl0"][0]),
      "icl40": (KD["A22_icl40"]["med"], KD["A22_icl40"]["terc"][2], XM["fs_A22_icl40"][0]),
      "imf1.5": tuple(v * 1.5 for v in (KD["A22c"]["med"], KD["A22c"]["terc"][2], XM["fs_primary"][0])),
      "imf1.78": tuple(v * 10 ** 0.25 for v in (KD["A22c"]["med"], KD["A22c"]["terc"][2], XM["fs_primary"][0])),
      "K18": (KD["K18"]["med"], KD["K18"]["terc"][2], XM["fs_K18rel"][0])}
JOBS = []   # (name, fs string, cfg)
for b_, (fk, ft, fx) in BR.items():
    sc = float(F4(fx))
    for fs in (fk, ft, fx): JOBS.append((f"G2-{b_}", F4(fs), {"mode": "LAM", "fs": float(F4(fs)), "sc": sc}))
JOBS.append(("G2MUT-primary", F4(BR["primary"][0]), {"mode": "LAM", "fs": float(F4(BR["primary"][0])), "sc": float(F4(BR["primary"][2])), "mut": True}))
JOBS.append(("OFF", "0.30", {"mode": "off"}))
if __name__ == "__main__":
    json.dump(dict(BR=BR, jobs=JOBS), open(os.path.join(HERE, "glc2_jobs.json"), "w"), indent=1)
    for name, fs, cfg in JOBS:
        NSD["CFG"][name] = cfg; t0 = time.time(); O = NSD["job"](name, fs)
        lam = [s.get("lam") for s in O.get("shp20", [])][:1]
        for ft in ("canonical", "alt"):
            c = O["cells"][ft]
            print(f"{name} f* {fs} lam {lam} {ft} " + " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} all {c[h]['G-OUT-all']['Z']:+.3f} IN {c[h]['G-IN-all']['Z']:+.3f}" for h in c)
                  + f" X-COP {O['xcop'][ft]['mean']:+.4f} {O['xcop'][ft]['rms']:.4f} groups Z {O['groups'][ft]['Z']:+.3f}  ({time.time() - t0:.0f} s)", flush=True)
