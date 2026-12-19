#!/usr/bin/env python3
"""D7 (cluster sign reversal) -- environment membership table for the 153 SPARC baseline rows.

Builds ``d7_membership.csv``. Nothing here is inferred from the rotation-curve data:
every assignment is either a flag carried by SPARC Table 1 or an entry in a
published group/cluster catalogue.

Sources (per-row provenance is written into the ``source`` column)
------------------------------------------------------------------
SPARC : Lelli, McGaugh & Schombert 2016, AJ 152, 157, Table 1, column f_D.
        Note 2 of that table: 1 = Hubble flow, 2 = TRGB, 3 = Cepheids,
        4 = "Ursa Major Cluster of Galaxies", 5 = SNe.  f_D == 4 is therefore
        the SPARC collaboration's own statement of UMa membership.
T88   : Tully, R.B. 1988, Nearby Galaxies Catalog (Cambridge Univ. Press);
        group identifiers taken from VizieR VII/145/groups, cross-matched by
        catalogue name (87 of the 153 rows carry a T88 group id).
        "12 -1" is the Ursa Major cluster/cloud complex.
VCC   : Binggeli, Sandage & Tammann 1985, AJ 90, 1681 (VizieR J/AJ/90/1681).
        The 'ID' column was cross-matched by name against the 153 rows:
        **zero matches** -- no SPARC baseline galaxy is a Virgo Cluster
        Catalog entry.  (An independent 3-arcmin positional cross-match of the
        61 NGC/IC rows against the VCC positions, precessed B1950->J2000,
        returns zero matches as well.)
FCC   : Ferguson 1989, AJ 98, 367 (Fornax Cluster Catalog).  No FCC galaxy is
        in the 153, and no SPARC baseline galaxy lies within 6 deg of the
        Fornax centre (NGC 1399).
NED   : per-object heliocentric cz for the two cluster-outskirt candidates.

Classes
-------
uma_cluster     f_D == 4 (n = 26).  The dense subsample the record already uses.
uma_cloud       T88 group code beginning "12" (UMa complex) but f_D != 4 (n = 5:
                NGC3992, UGC06446, UGC02953, UGC03580, UGC07125).
virgo           VCC member (n = 0).
fornax          FCC member (n = 0).
a1367_outskirt  UGC06614: 2.97 deg from the A1367 centre, cz 6359 km/s (n = 1).
coma_outskirt   IC4202 : 3.82 deg from the Coma centre,  cz 7123 km/s (n = 1).
group           T88 group member, not UMa (n = 56).
field           no T88 group entry (n = 64).

"outskirt" is deliberate: both galaxies sit ~5-7 Mpc in projection from the
cluster centres, i.e. outside R200 (~2.2 Mpc).  They are cluster-region
objects, not virial members, and they are never counted as a cluster sample.

Information only; adopts nothing; moves no gate word.
"""
import csv
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip() or os.path.abspath(os.path.join(HERE, "..", ".."))
MST = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/SPARC_Lelli2016c.mrt")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")

# cluster centres (J2000) and adopted distances, for the projection column only
CENTRES = {
    "Virgo":  (187.7059, 12.3911, 16.5),   # M87
    "Fornax": (56.6229, -35.4506, 19.0),   # NGC 1399
    "A1367":  (176.1250, 19.8333, 92.0),
    "Coma":   (194.9533, 27.9803, 100.0),  # NGC 4874
    "UMa":    (178.7500, 49.0000, 18.0),
}

# cluster-outskirt candidates: class, angular separation (deg), cz (km/s)
OUTSKIRT = {
    "UGC06614": ("a1367_outskirt", 2.97, 6359),
    "IC4202":   ("coma_outskirt",  3.82, 7123),
}

T88_GROUP = {
    "NGC0024": "19 -8 +7",
    "NGC0055": "14-13",
    "NGC0100": "65 +6",
    "NGC0247": "14-13",
    "NGC0289": "61-19+18",
    "NGC0300": "14-13",
    "NGC0891": "17 -1 +1",
    "NGC1003": "17 -1",
    "NGC1090": "51+15",
    "NGC2403": "14-10",
    "NGC2683": "15 -6 +6",
    "NGC2841": "15+10",
    "NGC2903": "15 -0 +1",
    "NGC2915": "14+20",
    "NGC2955": "21 -0+12",
    "NGC2976": "14-10",
    "NGC3109": "14+12",
    "NGC3198": "15 +7",
    "NGC3521": "15 -0 +1",
    "NGC3726": "12 -1",
    "NGC3769": "12 -1",
    "NGC3877": "12 -1",
    "NGC3893": "12 -1",
    "NGC3917": "12 -1",
    "NGC3949": "12 -1",
    "NGC3953": "12 -1",
    "NGC3972": "12 -1",
    "NGC3992": "12 -1",
    "NGC4010": "12 -1",
    "NGC4013": "12 -1",
    "NGC4051": "12 -1",
    "NGC4068": "14 -0",
    "NGC4085": "12 -1",
    "NGC4088": "12 -1",
    "NGC4100": "12 -1",
    "NGC4138": "12 -1",
    "NGC4157": "12 -1",
    "NGC4183": "12 -1",
    "NGC4217": "12 -1",
    "NGC4559": "14 -1",
    "NGC5005": "43 -1",
    "NGC5033": "43 -1",
    "NGC5055": "14 -5",
    "NGC5371": "42 -1",
    "NGC5585": "14 -9",
    "NGC5907": "44 -1",
    "NGC5985": "42+10+10",
    "NGC6015": "44 -2 +1",
    "NGC6503": "14 -0",
    "NGC6946": "14 -0",
    "NGC7331": "65 -1",
    "NGC7793": "14-13",
    "NGC7814": "65 -6",
    "UGC00191": "65 +6",
    "UGC00634": "52 -0+12",
    "UGC00731": "17 -2",
    "UGC00891": "17 -4",
    "UGC01281": "17 +6",
    "UGC02259": "17 -1",
    "UGC02953": "12+15+15",
    "UGC03580": "12 -0",
    "UGC04278": "15+11+10",
    "UGC04499": "15-10",
    "UGC05764": "15 -0 +1",
    "UGC05829": "15 +8 +7",
    "UGC05918": "14 -0",
    "UGC06399": "12 -1",
    "UGC06446": "12 -1",
    "UGC06667": "12 -1",
    "UGC06818": "12 -1",
    "UGC06917": "12 -1",
    "UGC06923": "12 -1",
    "UGC06930": "12 -1",
    "UGC06983": "12 -1",
    "UGC07089": "12 -1",
    "UGC07125": "12 -6 +1",
    "UGC07559": "14 -7",
    "UGC07577": "14 -7",
    "UGC07690": "14 -4",
    "UGC07866": "14 -7",
    "UGC08837": "14 -9",
    "UGC09992": "44 -0",
    "UGC10310": "44 -0",
    "UGC11557": "40 -0",
    "UGC11820": "64+12",
    "UGC12632": "65 -4",
    "UGC12732": "65 -3",
}


def parse_master():
    out = {}
    for line in open(MST).read().splitlines():
        v = line.split()
        if len(v) < 19:
            continue
        try:
            rec = dict(name=v[0], T=int(v[1]), D=float(v[2]), fD=int(v[4]),
                       SBeff=float(v[10]), Q=int(v[17]))
        except ValueError:
            continue
        out[v[0]] = rec
    return out


def main():
    import json
    mst = parse_master()
    rows = [r for r in json.load(open(DATA))["canonical"] if r["set"] == "SPARC"]
    out = []
    for r in rows:
        n = r["name"]
        rec = mst[n]
        if rec["fD"] == 4:
            cls, src = "uma_cluster", "SPARC Table 1 f_D=4 (Lelli+2016 note 2: Ursa Major Cluster)"
        elif n in OUTSKIRT:
            cls, sep, cz = OUTSKIRT[n]
            src = ("cluster-region candidate: NED cz=%d km/s, %.2f deg from the cluster "
                   "centre (~5-7 Mpc projection; outside R200); no T88 group entry" % (cz, sep))
        elif n in T88_GROUP:
            g = T88_GROUP[n]
            if g.strip().startswith("12"):
                cls, src = "uma_cloud", ("T88 group %r (UMa complex), f_D!=4" % g)
            else:
                cls, src = "group", "T88 group %r (VizieR VII/145/groups)" % g
        else:
            cls, src = "field", "no Tully 1988 group entry"
        out.append(dict(name=n, fD=rec["fD"], D_Mpc=rec["D"], Q=rec["Q"],
                        logSBeff=round(float(__import__("math").log10(rec["SBeff"])), 4),
                        env_class=cls, t88_group=T88_GROUP.get(n, ""),
                        note="", source=src))

    path = os.path.join(HERE, "d7_membership.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    from collections import Counter
    c = Counter(r["env_class"] for r in out)
    print("wrote", path, "rows", len(out))
    for k in ("uma_cluster", "uma_cloud", "virgo", "fornax", "a1367_outskirt",
              "coma_outskirt", "group", "field"):
        print("  %-14s %3d" % (k, c.get(k, 0)))


if __name__ == "__main__":
    main()
