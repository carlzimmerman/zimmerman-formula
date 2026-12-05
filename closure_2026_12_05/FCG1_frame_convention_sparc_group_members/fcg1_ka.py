"""FCG1 KA-G (FROZEN_CRITERIA.md section 1): reproduce G10a (PD1 P2 SPARC) with the verbatim copy pd1_lib.py.
Run: caffeinate -i nice -n 17 python3 -B fcg1_ka.py  -> fcg1_ka.out
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import pd1_lib as L1

REF = {"canonical": (0.0563, 0.0660), "alt": (0.0558, 0.0658)}
out = ["FCG1 KA-G: PD1's sparc() from the verbatim copy pd1_lib.py (pd1.py 6bd9621320 lines 1-184). POST HOC, information only."]
ok = True
for f in L1.FOOTS:
    B = L1.footing_bg(f); a0 = L1.A0[f]; T = L1.share_table(B, a0, 0.0)
    base = L1.sparc(f, a0, T, trunc=False); s = L1.sparc(f, a0, T)
    st = "PASS" if (s["all"]["rms"] <= base["all"]["rms"] + 0.010 and abs(s["all"]["mean"]) <= 0.05 and s["massive"]["rms"] <= base["massive"]["rms"] + 0.010 and abs(s["massive"]["mean"]) <= 0.05) else "FAIL"
    line = base["all"]["rms"] + 0.010; r0, l0 = REF[f]
    good = abs(s["all"]["rms"] - r0) <= 0.0005 and abs(line - l0) <= 0.0005 and st == "PASS"; ok &= good
    out.append(f"[{f}] G10a rms {s['all']['rms']:.5f} (record {r0}) line {line:.5f} (record {l0}) mean {s['all']['mean']:+.4f}; massive rms {s['massive']['rms']:.5f} "
               f"(line {base['massive']['rms'] + 0.010:.5f}) mean {s['massive']['mean']:+.4f}; law base rms {base['all']['rms']:.5f}; median R_trunc {s['median_Rtrunc_kpc']:.1f} kpc; "
               f"truncated inside R_last {100 * s['frac_truncated_inside_Rlast']:.0f} %; status {st} -> KA-G {'PASS' if good else 'FAIL'}")
out.append(f"KA-G {'PASS' if ok else 'FAIL'} (line 0.0005 dex on rms and line, status PASS on both footings)")
out.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, "fcg1_ka.out"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
sys.exit(0 if ok else 1)
