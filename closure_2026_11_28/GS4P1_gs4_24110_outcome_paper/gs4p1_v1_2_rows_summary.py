#!/usr/bin/env python3
"""GS4P1 v1.2: numbers the note quotes from amendment A3's results that the A3 output does not print as one line: the range of
the baryons' speed and of the plan's sigma over the readings, and the per-reading nearest-row counts in one place.
Reads ../CIA1_gs4_24110_ci21_aperture_search/cia1_a3_results.json only.   python3 -B gs4p1_v1_2_rows_summary.py
POST HOC. The governing result is NO SIDE. kappa = 1/2 FITTED; one disc excludes no model; not theory closed."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "..", "CIA1_gs4_24110_ci21_aperture_search", "cia1_a3_results.json")))
out = []
def P(s=""): print(s); out.append(s)
P("GS4P1 v1.2 summary of amendment A3's rows. The governing result is NO SIDE. kappa = 1/2 FITTED; not theory closed.")
names = [e["reading"] for e in R["summary"]]; six = names[:6]
for rd in names:
    rr = [x for x in R["rows"] if x["reading"] == rd]; vb = [x["Vbar"] for x in rr]; vd = [x["Vbar"] for x in rr if x["shape"] == "Rg=Rd"]
    sg = [x["rows"][0]["sigma"] for x in rr]
    P(f"{rd} | V_bar {min(vb):.1f} to {max(vb):.1f} km/s over 12 branches; {min(vd):.1f} to {max(vd):.1f} for R_g = R_d; sigma {min(sg):.2f} to {max(sg):.2f} dex")
a = [x for x in R["rows"] if x["reading"] in six]; d = [x for x in a if x["shape"] == "Rg=Rd"]
P(f"six readings in the record, 72 branch-readings: V_bar from {min(x['Vbar'] for x in a):.1f} to {max(x['Vbar'] for x in a):.1f} km/s; "
  f"for R_g = R_d from {min(x['Vbar'] for x in d):.1f} to {max(x['Vbar'] for x in d):.1f}; sigma from {min(x['rows'][0]['sigma'] for x in a):.2f} to {max(x['rows'][0]['sigma'] for x in a):.2f} dex")
df = [x["dark_fraction_left"] for x in a]
P(f"dark fraction the measured baryons leave, six readings: {min(df):+.2f} to {max(df):+.2f}; positive in {sum(v > 0 for v in df)} of 72")
need = [x["Mstar_needed_by_Lref"] for x in a]
P(f"stellar mass L-ref would need: at most log M* {max(v for v in need if v is not None):.2f}; the gas alone exceeds what L-ref allows in {sum(v is None for v in need)} of 72")
n0 = sum(x["nearest_all"] == "N0" for x in a); fw = sum(x["nearest_registered"] in ("F-DESI", "F-flat") for x in a)
P(f"nearest of all six rows is N0 in {n0} of 72; nearest of the registered rows is a framework row in {fw} of 72")
open(os.path.join(HERE, "gs4p1_v1_2_rows_summary.out"), "w").write("\n".join(out) + "\n")
