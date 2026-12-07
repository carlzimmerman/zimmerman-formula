#!/usr/bin/env python3
"""MWH1 census (MWH1_CRITERIA.md section 2, frozen): slot rule -> corners, plus controls, sensitivities and the MUTATE twin.
Writes run/mwh1_inputs.json and run/mwh1_census.out. No G12 or a0 number is computed here.
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing."""
import itertools, json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mwh1_shapes as SH          # noqa: E402
M = SH.M
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)


MWC1IN = json.load(open(os.path.join(SH.MWC1, "mwc1_inputs.json")))["census"]
MWS1IN = json.load(open(os.path.join(M.MWS1, "mws1_inputs.json")))["census"]

# ---------------------------------------------------------------- 2.6 content basis
F_BD = 1.2 / 32.2
P(f"2.6 f_BD = 1.2 / 32.2 = {F_BD:.5f}")


def lian_bd(v, rel):
    val = v * (1 + F_BD)
    return val, math.hypot(rel * val, 0.3 * F_BD * v)


# ---------------------------------------------------------------- 2.3 combination
def combine(c):
    """c: list of (name, value, sigma). Returns ('IVW', v, s) or ('BRACKET', c)."""
    cons = all(abs(a[1] - b[1]) < 2 * math.hypot(a[2], b[2]) for a, b in itertools.combinations(c, 2))
    w = [1 / s ** 2 for _, _, s in c]; v = sum(wi * x for wi, (_, x, _) in zip(w, c)) / sum(w)
    chi2 = sum(((x - v) / s) ** 2 for _, x, s in c); dof = len(c) - 1
    s = (1 / math.sqrt(sum(w))) * max(1.0, math.sqrt(chi2 / dof)) if dof else 1 / math.sqrt(sum(w))
    pairs = [(a[0], b[0], abs(a[1] - b[1]) / math.hypot(a[2], b[2])) for a, b in itertools.combinations(c, 2)]
    return dict(consistent=cons, pairs=pairs, ivw=v, ivw_s=s, chi2=chi2, cands=c)


# Sigma_sun slot
lv, ls = lian_bd(31.563, 2.813 / 31.563)
SIG = combine([("McKee", 33.4, 3.0), ("Lian-Gaia+BD", lv, ls)])
P(f"Sigma slot candidates: McKee 33.4 +- 3.0; Lian-Gaia+BD {lv:.4f} +- {ls:.4f}; pair separations {[(a, b, round(z, 3)) for a, b, z in SIG['pairs']]}")
assert SIG["consistent"], "Sigma slot inconsistent: criteria 2.3 makes it a BRACKET; not coded (expected consistent)"
S0, eS = SIG["ivw"], SIG["ivw_s"]
P(f"Sigma slot: CONSISTENT -> IVW {S0:.4f} +- {eS:.4f} (chi2 {SIG['chi2']:.3f})")

VAL, eVAL, VAL_SUB = 2.0e10, 0.3e10, 0.18 / 0.82 * 2.0e10


def valenti_eff(disc, Sig, Rd=SH.RD_E):
    D = SH.valenti_region_disc(disc, Sig, Rd)
    return VAL - (D - VAL_SUB), 0.5 * abs(D - VAL_SUB), D


def disc_m(disc, Sig, Rd=SH.RD_E):
    return SH.disc_mass(disc, Sig, Rd=Rd) if disc == "E" else M.disc_mass(disc, Sig)


# bulge slot (on L)
MbV_L, sov_L, D_L = valenti_eff("L", S0)
lb, lbs = lian_bd(0.673e10, 0.147)
BUL = combine([("Valenti_eff(L)", MbV_L, math.hypot(eVAL, sov_L)), ("Lian+BD", lb, lbs)])
P(f"Valenti region disc D(L) {D_L:.4e} vs Valenti's own subtraction {VAL_SUB:.4e} -> Mb_eff {MbV_L:.4e} +- (0.3e10, ov {sov_L:.3e})")
P(f"bulge candidates on L: Valenti_eff {MbV_L:.4e} +- {math.hypot(eVAL, sov_L):.3e}; Lian+BD {lb:.4e} +- {lbs:.3e}; separation {BUL['pairs'][0][2]:.3f} combined sigma -> "
  + ("CONSISTENT (IVW)" if BUL["consistent"] else "INCONSISTENT -> BRACKET"))

# KE: E-shape analytic mass
an = 2 * math.pi * S0 * M.PC2 * SH.RD_E ** 2 * math.exp(M.R0 / SH.RD_E)
num = SH.disc_mass("E", S0, Rmax=200.0, n=2000001)
KE = abs(num / an - 1) < 1e-5
P(f"KE: E disc mass numeric (0-200 kpc) {num:.6e} vs analytic {an:.6e}: rel {num / an - 1:+.2e} -> {'PASS' if KE else 'FAIL'}")


def corner(name, disc, Sig, eSig, bulge):
    Md = disc_m(disc, Sig)
    s_rd = 0.0
    if bulge == "Valenti":
        Mb, sov, D = valenti_eff(disc, Sig); sb = eVAL
        if disc == "E":
            Ms = []
            for Rd in (SH.RD_E - 0.13, SH.RD_E + 0.13):
                mb_, _, _ = valenti_eff("E", Sig, Rd); Ms.append(SH.disc_mass("E", Sig, Rd=Rd) + mb_)
            s_rd = 0.5 * abs(Ms[1] - Ms[0])
    elif bulge == "Lian":
        Mb, sb, sov, D = lb, lbs, 0.0, None
    elif bulge == "IVW":
        Mb, sb, sov, D = BUL["ivw"], BUL["ivw_s"], 0.0, None
    Mtot = Md + Mb
    s_ind = math.hypot(Md * eSig / Sig, sb, sov, s_rd)
    s_cor = 0.04 * Mtot
    err = math.hypot(s_ind, s_cor)
    P(f"{name:<5} shape {disc} Sigma {Sig:.4f} +- {eSig:.4f} bulge {bulge}: M_disc {Md:.4e}, Mb_eff {Mb:.4e} (D {D if D is None else f'{D:.4e}'}), "
      f"M {Mtot:.4e}; sigma_ind {s_ind:.3e} (Sigma {Md * eSig / Sig:.3e}, bulge {sb:.3e}, ov {sov:.3e}, Rd {s_rd:.3e}), corr {s_cor:.3e} -> +- {err:.4e}; band top {(Mtot + err) / 1e10:.4f}")
    return dict(M=Mtot, err=err, spec={"kind": "comp", "disc": disc, "Sigma0": Sig, "Mb": Mb}, role="corner", M_disc=Md, Mb_eff=Mb,
                D_valenti_region=D, sigma_parts=dict(Sigma=Md * eSig / Sig, bulge=sb, overlap=sov, Rd=s_rd, corr=s_cor), shape=disc, bulge=bulge, Sigma=Sig)


census = {}
if BUL["consistent"]:
    CORNERS = [("H1", "L", "IVW"), ("H3", "E", "Valenti")]
else:
    CORNERS = [("H1", "L", "Lian"), ("H2", "L", "Valenti"), ("H3", "E", "Valenti")]
for n, d, b in CORNERS:
    census[n] = corner(n, d, S0, eS, b)
    q = dict(census[n]); q["err"] = 0.001 * q["M"]; q["role"] = "point twin of " + n
    census["Q" + n] = q
# sensitivities (3.3): G12 only, in no word
apo, eapo = lian_bd(43.218, 0.147)
for n, d, Sg, eSg in (("S1", "L", apo, eapo), ("S2", "L", 35.5, 35.5 * 3.0 / 33.4), ("S3", "F", S0, eS)):
    census[n] = corner(n, d, Sg, eSg, "Valenti"); census[n]["role"] = "sensitivity (no word)"
# MUTATE (hook skipped) on H2 (or the first corner)
mk = "H2" if "H2" in census else CORNERS[0][0]
mt = json.loads(json.dumps(census[mk])); mt["spec"]["mutate_skip_hook"] = True; mt["role"] = f"MUTATE twin of {mk} (hook skipped)"
census["M_" + mk] = mt
# controls
census["mcm"] = dict(MWC1IN["mcm"])
for t in ("P_mcm_4.15", "P_mcm_4.20", "P_mcm_3.65", "P_mcm_3.70", "P_lian_4.60", "P_lian_4.65", "P_lian_4.00", "P_lian_4.05",
          "R_McK_L_Val", "R_Lian_L_Lia"):
    census[t] = dict(MWC1IN[t]); census[t]["role"] = "control (MWC1 spec): " + MWC1IN[t]["role"]
census["N3"] = dict(M=MWS1IN["N3_local_anchor"]["M"], err=MWS1IN["N3_local_anchor"]["err"], spec={"kind": "mcmillan"}, role="control C3 (MWS1 N3)")
out = dict(census=census, corners=[c[0] for c in CORNERS], f_BD=F_BD, sigma_slot=SIG, bulge_slot=BUL, KE=KE,
           valenti=dict(M=VAL, err=eVAL, own_disc_subtracted=VAL_SUB), mutate_tag="M_" + mk)
json.dump(out, open(os.path.join(HERE, "mwh1_inputs.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "mwh1_census.out"), "w").write("\n".join(LOG) + "\n")
P(len(census), "tags")
