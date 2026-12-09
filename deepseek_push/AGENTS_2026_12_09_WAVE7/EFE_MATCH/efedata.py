"""
EFE_MATCH / efedata.py  --  the committed rows for the three-way matched comparison.

Reads only committed on-disk inputs, read-only, no network:

  * the 105 HUDs     : closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv
                       (per-row D_B canonical and D_N), plus keydata.load_huds() for
                       r_h (the point-mass chain is the same, verified in KA4).
  * SPARC            : deepseek_push/AGENTS_2026_12_09_WAVE2/G10C_KEY/keydata.py's
                       committed chain (Q<3, i>=30, outer 3 tabulated radii).
  * satellite dwarfs : rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv
                       (X1's per-system Delta[Newton], Delta[iso AQUAL L*0],
                        y_plummer, x_e_mid, r_half -- the record's hosted-dwarf chain),
                       read as data, not re-derived.
  * SPARC environment: gext_vectors_2026/data/gext_vectors.csv (log_eN_maxclu,
                       2M++/MCXC; the record's own environmental axis, G232),
                       joined by SPARC name.
  * wide binary      : the committed constants only (1.5 Msun pair at 20 kAU, the
                       MW field 1.78-2.2e-10 m/s^2, the DR4 excess 0.14-0.16).
                       No per-object DR4 table is on record with velocities.

Environment classification is taken from the committed `host` column (`mw`, `m31`,
`field`) and from the sample's own provenance (SPARC/HUDs are field galaxies: no
host on record).  Nothing is invented: where g_ext is not on record per object,
`xe` is None and the analysis uses the committed EFR1 field assignment 0.01-0.02 a0,
flagged `xe_src="assigned"`.

Footings are returned separately and are never pooled.
"""
import csv
import math
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE2", "G10C_KEY"))
import keydata as K  # noqa: E402  (the committed HUD/SPARC loader)

A0 = K.A0
G, MSUN, KPC, PC = K.G, K.MSUN, K.KPC, K.PC
AU = 1.495978707e11

# committed constants for the wide-binary row (wave-7 addendum / G2)
WB_M = 1.5 * MSUN            # kg, the 1.5 Msun pair
WB_S = 20.0 * 1e3 * AU       # m, 20 kAU
WB_GEXT = (1.78e-10, 2.2e-10)  # m/s^2, the MW field at the pair (EXTFIELD / G2)
WB_GAMMA = (0.14, 0.15, 0.16)  # gamma-1: DR4's 14-16 %, 5 pp, central 15 %
WB_TEMPLATE = 0.1676          # the full law in the DR4 observable, 15-20 kAU bin (G2_FIRST's canonical
                              # BARE from tss1_bins.json templates_ctrl; 0.1673 in the 20-30 kAU bin)

EFR1_FIELD = (0.01, 0.02)     # a0, "field galaxies are assigned 0.01-0.02 a0" (EXTFIELD §1)


def nu(y):
    """the law's algebraic boost factor, exactly keydata.nu"""
    y = np.maximum(np.asarray(y, float), 1e-14)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def inv_nu(n):
    """y from nu: nu = 0.5 + sqrt(0.25 + 1/y)  ->  y = 1/((nu-0.5)^2 - 0.25)"""
    n = np.asarray(n, float)
    return 1.0 / ((n - 0.5) ** 2 - 0.25)


def load_105():
    """the 105 field HUDs on HIW1's central chain (per-row D_B, D_N), both footings."""
    hiw = {r["name"]: r for r in csv.DictReader(open(os.path.join(
        REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team", "hiw1_table.csv")))}
    out = []
    for r in K.load_huds():
        t = hiw[r["name"]]
        dn, db = float(t["D_N_central"]), float(t["D_B_can_central"])
        yc = float(inv_nu(10.0 ** (dn - db)))          # g_bar/a0, canonical
        # alt footing: same gN, a0 shifted (G10C_KEY line 61, hiw1.py line 25)
        nua = float(nu(yc * A0["canonical"] / A0["alt"]))
        rmeas = 3.0 * r["rh"] * KPC                     # R_out = 3 R_HI
        for foot in K.FOOTS:
            y = yc if foot == "canonical" else yc * A0["canonical"] / A0["alt"]
            D = db if foot == "canonical" else dn - math.log10(nua)
            out.append(dict(cls="FIELD-105", env="field", name=r["name"], foot=foot,
                            y=y, D=D, rmeas=rmeas, xe=None, xe_src="none",
                            gobs=(r["Vobs"] * 1e3) ** 2 / rmeas, dn=dn))
    return out


def load_sparc():
    """SPARC's committed chain (all Q<3, i>=30, outer 3 radii), both footings."""
    gx = {}
    fn = os.path.join(REPO, "gext_vectors_2026", "data", "gext_vectors.csv")
    if os.path.exists(fn):
        gx = {r["name"].strip(): r for r in csv.DictReader(open(fn))}
    SPC = K.load_sparc_cat()
    out = []
    for r in K.load_sparc():
        rmeas = float(np.mean(r["R"])) * KPC
        e = gx.get(r["name"])
        xe = 10.0 ** float(e["log_eN_maxclu"]) if e else None
        for foot in K.FOOTS:
            d, s, nuv, y = K.sparc_row_pred(r, A0[foot])
            out.append(dict(cls="FIELD-SPARC", env="field", name=r["name"], foot=foot,
                            y=float(y), D=float(d), rmeas=rmeas, xe=xe,
                            xe_src="2M++" if xe is not None else "none",
                            gobs=float(np.mean(r["gobs"])), inc=r["inc"], SBd=r["SBd"],
                            Dmpc=SPC[r["name"]]["D"],
                            en_noclu=(10.0 ** float(e["log_eN_noclu"])) if e else None))
    return out


def load_satellites():
    """X1's hosted-dwarf rows, read as data.  Delta in the algebraic law's form.

    y_true: X1 (x1_hosted_recount.py lines 167-170) uses r12 = (4/3) r_h and
    gbar = G (M*/2)/r12^2, while its table argument is y0 = G M*/(r_h^2 a0).
    Hence gbar/a0 = (9/32) y0 = 0.28125 y0.  The resulting algebraic Delta
    reproduces X1's committed exact-solve Delta[iso AQUAL L*0] (KA3).
    """
    fn = os.path.join(REPO, "rebuild_2026_10_22", "X1_hosted_recount", "x1_per_system.csv")
    out = []
    for r in csv.DictReader(open(fn)):
        y0 = float(r["y_plummer"])
        yt = 0.28125 * y0
        dn = float(r["Delta[Newton]"])
        rh = float(r["rh_pc"])
        r12 = (4.0 / 3.0) * rh * PC
        out.append(dict(cls=r["cls"], env=("field" if r["host"] == "field" else "satellite"),
                        host=r["host"], name=r["name"], foot=r["footing"],
                        y=yt, D=dn - math.log10(float(nu(yt))),
                        Diso=float(r["Delta[iso AQUAL L*0]"]),
                        rmeas=r12, xe=float(r["x_e_mid"]), xe_src="X1 host field",
                        dhost=float(r["d_host_kpc"]), sigma=float(r["sigma"]),
                        gobs=3.0 * (float(r["sigma"]) * 1e3) ** 2 / r12))
    return out


def wide_binary(foot):
    """the committed sample-level wide-binary row (no per-object velocity table on record).

    The pair is 1.5 Msun at 20 kAU, so g_bar = G M/s^2 = 2.22e-11 m/s^2 and y = g_bar/a0 = 0.238 --
    the deep-MOND side (the isolated algebraic law would give nu = 2.612, a 62 % velocity boost).

    BUT the DR4 excess is a *sample-level, projection-diluted* observable: gamma = v_sky/sqrt(GM/s)
    on the sky.  It is quoted as a ratio to the Newtonian control with the same geometry, so the
    dilution cancels **in that ratio**, not against the undiluted 3D nu.  The record's own full-law
    prediction in the same observable is the DR4 bin template 0.1676 / 0.1673 at 15-20 / 20-30 kAU
    (G2_FIRST's canonical BARE, from tss1_bins.json's templates_ctrl).  The comparison is therefore
    made between the two observables:

        Delta = 2 log10[(1 + gamma_obs) / (1 + gamma_law)],

    which is exactly log10(g_obs/g_pred) with both sides in the same diluted statistic.  The
    undiluted 3D reading (2 log10(1+gamma) - log10(nu) = -0.296) is carried as `D_pair` but is NOT
    used: it would compare a diluted observation with an undiluted prediction.

    Targets: DR4 0.14-0.16 (the wave-7 addendum's line 8-16 % corrected end) against the template
      0.1676 -> S_need = (g_obs/g_N - 1)/(g_law/g_N - 1) = 0.46-0.95, central 0.89.
    """
    a0 = A0[foot]
    gb = G * WB_M / WB_S ** 2
    y = gb / a0
    n = float(nu(y))
    gN = 1.0
    g_law = (1.0 + WB_TEMPLATE) ** 2          # the full law in the DR4 observable
    def D_of(gam):
        return 2.0 * math.log10((1.0 + gam) / (1.0 + WB_TEMPLATE))
    D = D_of(WB_GAMMA[1])
    Dlo = D_of(WB_GAMMA[0])
    Dhi = D_of(WB_GAMMA[2])
    Dlo8 = D_of(0.08)
    Dpair = 2.0 * math.log10(1.0 + WB_GAMMA[1]) - math.log10(n)
    S_of = lambda gam: ((1.0 + gam) ** 2 - gN) / (g_law - gN)
    return dict(cls="WB", env="mw-field", name="1.5Msun@20kAU", foot=foot, y=y, D=D,
                rmeas=WB_S, xe=None, xe_src="none",
                gobs=gb * (1.0 + WB_GAMMA[1]) ** 2, gbar=gb,
                Dlo=min(Dlo, Dhi, Dlo8), Dhi=max(Dlo, Dhi),
                D_pair=Dpair, D_08=Dlo8,
                Sneed=S_of(WB_GAMMA[1]), Sneed_band=[S_of(0.08), S_of(WB_GAMMA[2])],
                xe_lo=WB_GEXT[0] / a0, xe_hi=WB_GEXT[1] / a0)


def xe_effective(row):
    """committed per-object g_ext where on record, else the EFR1 assignment (0.01-0.02 a0)."""
    if row["xe"] is not None:
        return row["xe"], "record"
    return EFR1_FIELD[0], "assigned"


def depth(row):
    """log10 |Phi| at the measurement radius, Phi = g_bar r  [m^2 s^-2]."""
    return math.log10(row["y"] * A0[row["foot"]] * row["rmeas"])
