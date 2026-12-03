#!/usr/bin/env python3
"""OCR1 DR3 rehearsal of the Cepheid disc route (NON-SCORING; DEPARTURES D3): DR3 vari_cepheid fetched by the owner's
logged-in queue (D5), the section-4 distances and gate D1, the disc fit with 200 bootstraps, the registered scorers
printed as a code-path test. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import sys, os
__file__ = os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "ocr1.py")
exec(open(__file__).read().split('if __name__')[0])
A3_NEAR = "--as-frozen" not in sys.argv
cep = sys.argv[1]
say("OCR1 DR3 REHEARSAL, Cepheid disc route, NON-SCORING. " + ("AMENDMENT A3 applied." if A3_NEAR else "AS FROZEN.") + " Adopts nothing.")
say(f"  input {os.path.basename(cep)} sha256 {sha(cep)}")
C = read_csv(cep)
pos, obs, gate, Nc, Nrv = cep_sample(C)
say(f"  sample {Nc} Cepheids ({Nrv} with average_rv), gate D1 {gate[0]}")
rows = disc_curve(pos, obs)
for x in rows:
    say(f"    R {x['lo']:>5}-{x['hi']:<5} median {x['R']:6.2f}  N {x['N']:4d} (rv {x['nrv']:3d}, clipped {x['clipped']})  V {x['V']:7.2f} +- {x['sig']:5.2f}  s {x['s']:5.1f}  vR {x['vR']:+6.1f}  vz {x['vz']:+6.1f}")
SC = load_scorers()
rows = dc_ok(rows) if A3_NEAR else rows
A = mfile("OCR1 Cepheid disc curve (DR3 REHEARSAL)", "DR3", [x["R"] for x in rows], [x["V"] for x in rows], [x["sig"] for x in rows], 0.03)
show_labels("DC DR3 REHEARSAL, NON-SCORING", A, labels(SC, A), SC)
open(os.path.join(HERE, "ocr1_rehearsal_dc_dr3" + ("_a3" if A3_NEAR else "") + ".out"), "w").write("\n".join(LOG) + "\n")
