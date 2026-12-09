"""
SR_LAW / srdata.py -- the per-object table for the symbolic-regression search.

Read-only.  Every row comes from a committed chain:

  * the 105 HUDs : closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv
                   (D_B_can_central = log10(g_obs) - log10(g_bar nu(g_bar/a0))), cross-checked
                   against G10C_KEY/keydata.py's UDP1 point-mass chain;
  * SPARC        : G10C_KEY/keydata.py's load_sparc() + sparc_row_pred(), verbatim by import.

Features (all from the same committed columns, no re-derivation of the response):

  lgb   = log10(g_bar / 1e-10 m s^-2)          g_bar = Newtonian baryonic field
  lsig  = log10(Sigma_b / 1e7 Msun kpc^-2)     baryonic surface density at r_half / R_eff
  lj    = log10(j_b / (1 kpc km/s))            specific angular momentum V*r
  fg    = f_gas = Mgas/(Mstar+Mgas)            in [0,1], dimensionless
  lmb   = log10(M_b / 1e8 Msun)
  lr    = log10(R_meas / 1 kpc)                R_meas = the radius at which the row's D is
                                               measured: 3 r_h (HUD) / mean of SPARC's outer
                                               3 tabulated radii.  Like-for-like.
  lreff = log10(R_eff / 1 kpc)                 half-light radius (r_h for the HUDs, Reff for
                                               SPARC).  NOT like-for-like in the sense that
                                               the HUD row is measured at 3 r_h and the SPARC
                                               row at ~8 R_eff: a key on this variable is a
                                               key on the radial sampling.  Diagnostic only.
  lv    = log10(V_rot / (10 km/s))             DIAGNOSTIC ONLY: W50-derived for the HUDs,
                                               so it carries the same measurement that enters D

Fixed normalisations are round numbers chosen by hand, not fitted.  Nothing is pooled:
the two footings differ only by a0 and each has its own D column.

Run:  python3 -B srdata.py            (prints baselines + feature quartiles)
"""
import os, sys, csv, math

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
KEYDIR = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE2", "G10C_KEY")
HIWDIR = os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team")
sys.path.insert(0, KEYDIR)

import numpy as np
import keydata as K

A0C, A0A = K.A0["canonical"], K.A0["alt"]
FOOTS = ("canonical", "alt")

FEATS = ("lgb", "lsig", "lj", "fg", "lmb", "lr")
FEATS_EXT = FEATS + ("lreff",)
FEATS_DIAG = ("lv",)
FEAT_LABEL = {
    "lgb": "log10 g_bar [1e-10 m/s2]",
    "lsig": "log10 Sigma_b [1e7 Msun/kpc2]",
    "lj": "log10 j_b [kpc km/s]",
    "fg": "f_gas",
    "lmb": "log10 M_b [1e8 Msun]",
    "lr": "log10 R_meas [kpc] (radius where D is measured)",
    "lreff": "log10 R_eff [kpc] (half-light radius; radial-sampling diagnostic)",
    "lv": "log10 V_rot [10 km/s] (diagnostic)",
}

RECORD = {"all": (-0.003, -0.034, 0.031), "i60": (0.017, -0.029, 0.056),
          "faint": (-0.068, -0.235, 0.032), "gasrich": (0.017, -0.078, 0.084),
          "gasrich_faint": (-0.013, -0.140, 0.048)}
SUBS = ("all", "i60", "faint", "gasrich", "gasrich_faint")


def load_table():
    """returns (hud_rows, sparc_rows); each row is a dict with D/Dalt, nu/nualt, features."""
    HIW = {r["name"]: r for r in csv.DictReader(open(
        os.path.join(HIWDIR, "hiw1_table.csv")))}
    SPC = K.load_sparc_cat()

    def gas_rich(nm):
        s = SPC[nm]
        return math.log10(max(s["MHI"], 1e-6) / max(0.5 * s["L36"], 1e-6))

    HUD = []
    for r in K.load_huds():
        t = HIW[r["name"]]
        dn, db = float(t["D_N_central"]), float(t["D_B_can_central"])
        nu_c = 10 ** (dn - db)
        y_c = 1.0 / ((nu_c - 0.5) ** 2 - 0.25)
        nu_a = float(K.nu(y_c * A0C / A0A))
        # the committed loader's own point-mass chain, kept only as a cross-check
        D_ld, _, nu_ld, y_ld = K.hud_row_pred(r, A0C)
        Mb = r["Mstar"] + r["Mgas"]
        HUD.append(dict(
            name=r["name"], sample="HUD", D=db, Dalt=dn - math.log10(nu_a),
            DN=dn, nu=nu_c, nualt=nu_a, y=y_c,
            lgb=math.log10(y_c * A0C / 1e-10),
            lsig=math.log10(Mb / (2 * math.pi * r["rh"] ** 2) / 1e7),
            lj=math.log10(r["Vobs"] * r["rh"]),
            fg=r["Mgas"] / Mb,
            lmb=math.log10(Mb / 1e8),
            lr=math.log10(r["Rout"]),
            lreff=math.log10(r["rh"]),
            lv=math.log10(r["Vobs"] / 10.0),
            D_loader=D_ld, nu_loader=nu_ld,
        ))

    SP = []
    for r in K.load_sparc():
        Ms, Mg = 0.5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9
        Vr = float(np.interp(r["Reff"], r["R"], r["Vo"] / 1e3))
        d, s, nu_c, y = K.sparc_row_pred(r, A0C)
        da, s2, nu_a, y2 = K.sparc_row_pred(r, A0A)
        Mb = Ms + Mg
        gNv_mean = float(np.mean(r["gNv"]))
        SP.append(dict(
            name=r["name"], sample="SPARC", D=d, Dalt=da, nu=nu_c, nualt=nu_a, y=y,
            inc=r["inc"], SBd=r["SBd"], gas=gas_rich(r["name"]),
            lgb=math.log10(gNv_mean / 1e-10),
            lsig=math.log10(Mb / (2 * math.pi * r["Reff"] ** 2) / 1e7),
            lj=math.log10(Vr * r["Reff"]),
            fg=Mg / Mb,
            lmb=math.log10(Mb / 1e8),
            lr=math.log10(float(np.mean(r["R"]))),
            lreff=math.log10(r["Reff"]),
            lv=math.log10(max(Vr, 1e-3) / 10.0),
            rms_row=float(np.sqrt(np.mean(np.log10(r["gobs"] / (K.gl(r["gNv"] / A0C) * A0C)) ** 2))),
        ))
    SBQ = float(np.percentile([x["SBd"] for x in SP], 25))
    SBM = float(np.median([x["SBd"] for x in SP]))
    for x in SP:
        x["sbq"], x["sbm"] = SBQ, SBM
        x["subset"] = dict(
            all=True, i60=x["inc"] >= 60,
            faint=(x["inc"] >= 60 and x["SBd"] <= SBQ),
            gasrich=(x["inc"] >= 60 and x["gas"] > 0),
            gasrich_faint=(x["inc"] >= 60 and x["gas"] > 0 and x["SBd"] <= SBM),
        )
    return HUD, SP


def sub(SP, name):
    return [x for x in SP if x["subset"][name]]


BASEC = {"all": -0.0031, "i60": 0.0171, "faint": -0.0685, "gasrich": 0.0171,
         "gasrich_faint": -0.0131}
BASEA = {"all": -0.0404, "i60": -0.0183, "faint": -0.1057, "gasrich": -0.0192,
         "gasrich_faint": -0.0504}


def band(name, foot):
    """record CI, carried to the alt footing by the baseline offset (G10C_KEY's rule)."""
    lo, hi = RECORD[name][1], RECORD[name][2]
    sh = (BASEA[name] - BASEC[name]) if foot == "alt" else 0.0
    return lo + sh, hi + sh


def snip(D, nu):
    """S_need = (10^D nu - 1)/(nu - 1): the transmission that would put the row exactly on the law."""
    return (10.0 ** D * nu - 1.0) / (nu - 1.0)


if __name__ == "__main__":
    HUD, SP = load_table()
    print("rows: HUD %d  SPARC %d" % (len(HUD), len(SP)))
    print("subset n:", {s: len(sub(SP, s)) for s in SUBS})
    print("\nbaselines (median D), canonical / alt:")
    print("  HUD 105      %+0.4f / %+0.4f   record -0.647 / -0.686"
          % (np.median([x["D"] for x in HUD]), np.median([x["Dalt"] for x in HUD])))
    for s in SUBS:
        r = sub(SP, s)
        print("  SPARC %-14s n %3d  %+0.4f / %+0.4f   record %+0.3f"
              % (s, len(r), np.median([x["D"] for x in r]),
                 np.median([x["Dalt"] for x in r]), RECORD[s][0]))
    print("\ncross-check: keydata.hud_row_pred vs the committed HIW1 row")
    print("  median D_loader %+0.4f   median D_HIW1 %+0.4f   max |diff| %.3f"
          % (np.median([x["D_loader"] for x in HUD]), np.median([x["D"] for x in HUD]),
             max(abs(x["D_loader"] - x["D"]) for x in HUD)))
    print("\nSPARC rms of D over the 153 rows: canonical %.4f  (G10a records 0.0563)"
          % float(np.sqrt(np.mean([x["D"] ** 2 for x in SP]))))
    print("SPARC rms of D over the 153 rows: alt       %.4f"
          % float(np.sqrt(np.mean([x["Dalt"] ** 2 for x in SP]))))
    print("\nfeature quartiles 5/25/50/75/95:")
    for f in FEATS + ("lreff",) + FEATS_DIAG:
        for lab, rows in (("HUD 105", HUD), ("SPARC all", SP), ("SPARC faint", sub(SP, "faint"))):
            q = np.percentile([x[f] for x in rows], [5, 25, 50, 75, 95])
            print("  %-5s %-12s %6.2f %6.2f %6.2f %6.2f %6.2f" % (f, lab, *q))
    print("\nS_need quartiles 5/50/95:")
    for lab, rows in (("HUD 105", HUD), ("SPARC all", SP), ("SPARC faint", sub(SP, "faint"))):
        q = np.percentile([snip(x["D"], x["nu"]) for x in rows], [5, 50, 95])
        print("  %-12s %+7.3f %+7.3f %+7.3f" % (lab, *q))
