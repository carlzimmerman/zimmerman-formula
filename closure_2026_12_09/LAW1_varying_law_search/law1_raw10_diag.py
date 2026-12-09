"""LAW1 post-hoc diagnostic (DEPARTURES D7): the carded keys evaluated on RAW10's raw HUD rows, at the radius where RAW10
measured each deficit, beside the record table's R_out placement.  Never sets a word."""
import csv, json, os, numpy as np
import law1_core as L
HERE = os.path.dirname(os.path.abspath(__file__))
P = json.load(open(os.path.join(HERE, "law1_post.json"))); out = {}
raw = [x for x in csv.DictReader(open(os.path.join(HERE, "..", "RAW10_g10c_raw_hi", "raw10_table.csv"))) if x["kind"] == "hud"]
for foot in L.FOOT:
    a0 = L.A0[foot]; r = L.rows(foot)
    g = np.array([L.G * float(x["Mb"]) * L.MSUN / (float(x["R_kpc"]) * L.KPC) ** 2 for x in raw]); R = np.array([float(x["R_kpc"]) * L.KPC for x in raw])
    De = np.array([float(x["Delta_can" if foot == "canonical" else "Delta_alt"]) for x in raw]); y = g / a0; nu = L.nu_B(y)
    o = dict(n=len(raw), D_median=float(np.median(De)), y_median_raw=float(np.median(y)),
             y_median_table=float(np.median(r["g"][r["hud"]] / a0)), y_min_sparc=float(np.min(r["g"][r["sp"]] / a0)), keys={})
    for key in ("Ky", "KT"):
        fs = P[foot]["per_key"][key]["factors"]; X = {key: L.keyval(key, g, R, a0)}
        S = L.S_member(fs, X); Dp = De + np.log10(nu / (1 + S * (nu - 1)))
        Xsp = L.keyval(key, r["g"][r["sp"]], r["R"][r["sp"]], a0)
        o["keys"][key] = dict(member=P[foot]["per_key"][key]["member"], frac_rows_switched=float(np.mean(S < 0.5)),
                              D_after_median=float(np.median(Dp)), line105=bool(np.median(Dp) >= -0.10),
                              X_raw_median=float(np.median(X[key])), X_sparc_min=float(Xsp.min()))
    out[foot] = o
    print(foot, json.dumps(o))
json.dump(out, open(os.path.join(HERE, "law1_raw10_diag.json"), "w"), indent=1)
