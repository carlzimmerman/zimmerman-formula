#!/usr/bin/env python3
"""K2S1 record-grader driver: CAG3's KiDS driver text (cag3_kids.py = SHP20's driver around ZN4's grader) exec'd read-only, with
CAG3's frozen rules (mode "K2" or "K2MUT", NOT ADOPTED) and a constant f* per job; SBC1's A2 c_f-table path; cache in THIS lane.
    python3 -I k2s1_record.py K2_0.034 K2_0.0615 ... K2MUT_0.30 K2MUT_0.45
Serial: one grader subprocess at a time (nice 19). kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
C3 = os.path.join(UP, "CAG3_form_b_cluster_amplitude_diagnosis"); SRC = open(os.path.join(C3, "cag3_kids.py")).read()
a = 'CJ = os.path.join(HERE8, "cache_jobs")'; assert SRC.count(a) == 1
SRC = SRC.replace(a, f'CJ = {os.path.join(HERE, "cache_jobs")!r}')
b = "_s('{int(gas)}', '{abs(hash(gas)) % 10 ** 8}')"; assert SRC.count(b) == 1   # SBC1 A2: every job reads the identical fs0.034 c_f table
SRC = SRC.replace(b, b + "\n_s('t = os.path.join(CE1, f\"CE1_med_fs{fs}_cf_table.json\")', 't = os.path.join(CE1, \"CE1_med_fs0.034_cf_table.json\")')")
K = SRC.rindex("\nif __name__ == \"__main__\":"); NSD = {"__file__": os.path.join(C3, "cag3_kids.py"), "__name__": "k2s1_ro"}
exec(compile(SRC[:K], "cag3_kids_ro", "exec"), NSD)
for j in sys.argv[1:]:
    name, fs = j.rsplit("_", 1); t0 = time.time(); O = NSD["job"](name, fs)
    for ft in ("canonical", "alt"):
        c = O["cells"][ft]
        print(f"{name} f* {fs} {ft} " + " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} Mall {c[h]['G-OUT-Mall']['Z']:+.3f} all {c[h]['G-OUT-all']['Z']:+.3f} T3 {c[h]['G-MID-T3']['Z']:+.3f} IN {c[h]['G-IN-all']['Z']:+.3f}" for h in c)
              + f" X-COP {O['xcop'][ft]['mean']:+.4f} {O['xcop'][ft]['rms']:.4f} groups Z {O['groups'][ft]['Z']:+.3f}  ({time.time() - t0:.0f} s)", flush=True)
