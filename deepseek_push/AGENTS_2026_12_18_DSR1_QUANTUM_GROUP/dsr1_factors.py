#!/usr/bin/env python3
"""
DSR1 factor audit: does a Lambda-fixed DSR / kappa-Poincare / quantum-group
deformation parameter give exactly a0 = (1/2) c sqrt(G rho_Lambda)?

Every number is recomputed below from the constants; nothing is fitted.
Outputs dsr1_factors_results.json.
"""
import json
from mpmath import mp, mpf, sqrt, pi, beta, gamma, exp, log

mp.dps = 60

# ---- constants ----
c    = mpf('2.99792458e8')
G    = mpf('6.67430e-11')
hbar = mpf('1.054571817e-34')
kB   = mpf('1.380649e-23')
eV   = mpf('1.602176634e-19')
Lam  = mpf('1.089e-52')          # m^-2, Planck 2018
Mpc  = mpf('3.0856775814913673e22')

# ---- canonical target (the task's exact value) ----
a0_target = mpf('9.360324825e-11')
Z = sqrt(32*pi/3)
H_target = a0_target*Z/c
Lam_target = 3*H_target**2/c**2
rho_target = Lam_target*c**2/(8*pi*G)
a0_from_half = c*sqrt(G*rho_target)/2
H_Lam = c*sqrt(Lam/3)
rho_Lam = Lam*c**2/(8*pi*G)
a0_Planck = c*H_Lam/Z

# ---- branch table: a0 = xi * c H  =>  kappa = xi * sqrt(8 pi/3) ----
s83 = sqrt(8*pi/3)
xi_half = 1/(2*s83)              # = 1/Z
branches = [
    ("surface gravity  a0 = cH",           mpf(1),        "Unruh matching, no 2pi"),
    ("KMS circumference a0 = cH/(2pi)",    mpf(1)/(2*pi), "one thermal circle; DSR-KMS"),
    ("density root      a0 = cH/Z",        xi_half,       "= (1/2)c sqrt(G rho); target"),
    ("radius branch      a0 = cH/3",       mpf(1)/3,     "deformation length = R; d=3"),
    ("Class-3 temperature a0 = 2cH",       mpf(2),        "deformed-dispersion root"),
]
branch_rows = []
for name, xi, why in branches:
    kap = xi*s83
    branch_rows.append(dict(branch=name, xi=str(xi), kappa=float(kap),
                            kappa_over_half=float(kap*2), why=why))

# ---- DSR-KMS chain ----
# kappa-Minkowski modular function I(p)=exp(-d p0/kappa) (d = spatial dimension,
# d=3 in 4D): the modular flow rate is d/kappa, so T = kappa c^2/(d k_B).
d = mpf(3)
kappa_d3_mass = d*hbar*H_target/(2*pi*c**2)   # T = T_dS
T_dS = kappa_d3_mass*c**2/(d*kB)             # = hbar H/(2 pi k_B)
a_kappa_d3 = kappa_d3_mass*c**3/hbar         # = d cH/(2 pi)
aT = c*kB*T_dS/hbar                          # = cH/(2 pi) = TVP-T
gauss = sqrt(3*pi/8)
kappa_PT = aT/(c*sqrt(G*rho_target))
kappa_full = kappa_PT*gauss
ratio_horizon = aT/a_kappa_d3                # = 1/d

# d=1 convention (the naive "2 pi only" reading)
kappa_d1_mass = hbar*H_target/(2*pi*c**2)
a_kappa_d1 = kappa_d1_mass*c**3/hbar         # = cH

# "deformation length = dS radius" (kappa = 1/R), d=3
kappa_R_mass = hbar*H_target/c**2
T_R = kappa_R_mass*c**2/(d*kB)               # = hbar H/(d k_B)
aT_R = c*kB*T_R/hbar                         # = cH/d
kappa_R_branch = aT_R/(c*sqrt(G*rho_target)) # = sqrt(8 pi/3)/d

kmeas_q = exp(-2*pi/d)                        # KMS-Boltzmann measure deformation
r_meas = qgauss_ratio(kmeas_q) if 'qgauss_ratio' in globals() else None
# qgauss_ratio is defined below; defer the evaluation
# ---- contraction q = exp(H/(c kappa_invlength)) = exp(1/(kappa R)) ----
kappa_Lam_mass = hbar*H_target/c**2   # the kappa = 1/R case
def logq_of_kappa_mass(kappa_mass):
    """log q = 1/(kappa R) = hbar H/(kappa c^2), computed directly (no exp/log loss)."""
    return H_target/(c*(kappa_mass*c/hbar))

def q_of_kappa_mass(kappa_mass):
    return exp(logq_of_kappa_mass(kappa_mass))
M_Pl = sqrt(hbar*c/G)
ell_P = sqrt(hbar*G/c**3)
log_q_Lam = logq_of_kappa_mass(kappa_Lam_mass)
log_q_Pl = logq_of_kappa_mass(M_Pl)
q_Lam = q_of_kappa_mass(kappa_Lam_mass)
q_Pl = q_of_kappa_mass(M_Pl)
kappa_2pi = hbar*H_target/(2*pi*c**2)
log_q_2pi = logq_of_kappa_mass(kappa_2pi)
q_2pi = q_of_kappa_mass(kappa_2pi)

# ---- maximum momentum and acceleration ----
def pmax_energy_eV(kappa_mass):
    return kappa_mass*c**2/eV
pmax_Lam = pmax_energy_eV(kappa_Lam_mass)
pmax_Pl = pmax_energy_eV(M_Pl)
CMB_eV = mpf('2.348e-4')
UHECR_eV = mpf('1e20')
a_max_Pl = M_Pl*c**3/hbar
ratio_Pl = a0_target/a_max_Pl

# ---- q-Gaussian moment ratio r(q) = rms/mean, isotropic d=3, exact Beta functions ----
def qgauss_ratio(q, d=3):
    q = mpf(q)
    if abs(q-1) < mpf('1e-40'):
        return sqrt(d*pi/8) if d == 3 else sqrt(2*gamma((d+1)/2)**2/(d*gamma(d/2)**2))
    if q < 1:
        s = 1-q
        b = 1/s + 1
        A0 = beta(d/2, b)
        A1 = (2/s)**mpf('0.5')*beta((d+1)/2, b)
        A2 = (2/s)*beta((d+2)/2, b)
    else:
        s = q-1
        if 1/s <= (d+2)/2:
            return mp.inf
        A0 = beta(d/2, 1/s - d/2)
        A1 = (2/s)**mpf('0.5')*beta((d+1)/2, 1/s-(d+1)/2)
        A2 = (2/s)*beta((d+2)/2, 1/s-(d+2)/2)
    return sqrt(A2/A0)/(A1/A0)

r1 = sqrt(3*pi/8)
q_rows = []
for q in ['-10','-1','0','0.5','0.9','0.99','0.999999','1','1.001','1.01','1.1','1.3','1.39']:
    try:
        r = qgauss_ratio(q)
        q_rows.append(dict(q=float(q), ratio=float(r), ratio_over_maxwellian=float(r/r1)))
    except Exception as e:
        q_rows.append(dict(q=float(q), err=str(e)))
r_exp_minus_2pi = qgauss_ratio(exp(-2*pi))
r_exp_2pi = qgauss_ratio(exp(2*pi))   # infinite variance for q > 5/3 in d=3
kappa_q_minus_2pi = kappa_PT*r_exp_minus_2pi
q_e_ratio = qgauss_ratio(exp(1))      # illustrative: quantum-group q = e
kappa_q_e = None if q_e_ratio == mp.inf else kappa_PT*q_e_ratio

# ---- d=3 KMS-measure q-Gaussian ----
q_meas = exp(-2*pi/d)
r_meas = qgauss_ratio(q_meas)
kappa_meas = kappa_PT*r_meas

# ---- sanity / exact identities ----
ident = dict(
    Z=float(Z), H_target=float(H_target), Lam_target=float(Lam_target),
    rho_target=float(rho_target), a0_target=float(a0_target),
    a0_from_half=float(a0_from_half),
    a0_relerr=float((a0_from_half-a0_target)/a0_target),
    a0_Planck_2018=float(a0_Planck), H_Planck_2018=float(H_Lam),
    kappa_PT=float(kappa_PT), gauss=float(gauss),
    product=float(kappa_PT*gauss), xi_half=float(xi_half),
    one_over_Z=float(1/Z),
)
assert abs(ident["a0_relerr"]) < 1e-50
assert abs(ident["product"]-0.5) < 1e-50

out = dict(
    identities=ident,
    branches=branch_rows,
    dsr_kms=dict(
        d=float(d),
        kappa_d3_mass_kg=float(kappa_d3_mass),
        kappa_d3_invlength_per_m=float(kappa_d3_mass*c/hbar),
        deformation_length_m=float(hbar/(kappa_d3_mass*c)),
        T_dS_K=float(T_dS),
        a_kappa_d3_m_s2=float(a_kappa_d3),
        cH_m_s2=float(c*H_target),
        aT_m_s2=float(aT),
        aT_over_akappa=float(ratio_horizon),
        kappa_PT=float(kappa_PT),
        kappa_with_maxwellian=float(kappa_full),
        gap_to_half=float(0.5-kappa_PT),
        d1_convention=dict(kappa_mass_kg=float(kappa_d1_mass),
                           a_kappa_m_s2=float(a_kappa_d1),
                           aT_over_akappa=float(aT/a_kappa_d1)),
        radius_branch=dict(kappa_mass_kg=float(kappa_R_mass),
                           T_K=float(T_R), aT_m_s2=float(aT_R),
                           kappa=float(kappa_R_branch)),
        kms_measure=dict(q_measure=str(q_meas), r=float(r_meas), kappa=float(kappa_meas)),
        q_quantum_d3=str(exp(2*pi/d)), q_quantum_d1=str(exp(2*pi)),
    ),
    contraction=dict(
        M_Pl_kg=float(M_Pl), ell_P_m=float(ell_P),
        q_Lambda_fixed="e (log q = 1)", log_q_Lambda_fixed=float(log_q_Lam),
        q_Planck="1 + 9.746e-62 (below double precision)", log_q_Planck=float(log_q_Pl),
        q_at_two_pi="e^(2 pi) = 535.49", log_q_at_two_pi=float(log_q_2pi),
    ),
    pmax=dict(
        pmax_d3_eV=float(kappa_d3_mass*c**2/eV),
        pmax_d1_eV=float(kappa_d1_mass*c**2/eV),
        pmax_Planck_eV=float(pmax_Pl),
        CMB_over_pmax_d3=float(CMB_eV/(kappa_d3_mass*c**2/eV)),
        UHECR_over_pmax_d3=float(UHECR_eV/(kappa_d3_mass*c**2/eV)),
        a_kappa_Planck_m_s2=float(a_max_Pl),
        a0_over_akappa_Planck=float(ratio_Pl),
    ),
    qgauss=dict(
        rows=q_rows,
        r1=float(r1),
        r_exp_minus_2pi=float(r_exp_minus_2pi),
        r_exp_2pi=float(r_exp_2pi) if r_exp_2pi != mp.inf else "inf",
        kappa_at_exp_minus_2pi=float(kappa_q_minus_2pi),
        kappa_at_exp_2pi=("inf" if kappa_q_e is None else float(kappa_q_e)),
        r_at_q_e=("inf (q>5/3, variance diverges)" if q_e_ratio == mp.inf else float(q_e_ratio)),
    ),
    mutations=dict(
        drop_gaussian=float(kappa_PT),
        two_pi_to_four_pi=float((1/(4*pi))*s83),
        Z_to_two_Z=0.25,
        gaussian_ratio_to_one=float(kappa_PT),
        verdict="only the full TVP chain (2pi circumference AND Maxwellian rms/mean) gives 1/2",
    ),
    verdict=dict(
        route="kappa-Poincare / quantum dS / noncommutative dS",
        exact_lambda_fixed="NO",
        reason_1="Lambda fixes R but not q or kappa: kappa^{-1}=R log q is a one-parameter family at fixed R",
        reason_2="kappa=1/R (the only Lambda-fixed choice that yields the 2pi KMS circle) gives p_max c = d hbar H/(2 pi) = 5.68e-34 eV, 1e29 below the CMB photon and 1e53 below UHECRs",
        reason_3="the KMS branch gives kappa_PT=sqrt(2/(3pi))=0.460659; exact 1/2 needs the Maxwellian rms/mean sqrt(3pi/8), which is not a DSR object; any q!=1 q-Gaussian shifts it",
        equivalence="DSR-KMS implies TVP-T (a_T=cH/(2pi)); it is a re-derivation of TVP-T, not an independent route, and it does not supply TVP-1",
    ),
)
print(json.dumps(out, indent=2, default=str))
with open(__file__.replace('.py','_results.json'),'w') as f:
    json.dump(out, f, indent=2, default=str)
print("FACTOR AUDIT: OK")
