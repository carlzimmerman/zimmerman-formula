# EJB1 sources (data only). How each was read: RESULT.md.
# core-collapse supernovae per Msun formed: (main, low, high)
N_SN = (0.010,    # measured 0.010 +- 0.002 (Maoz et al. 2010, LOSS), as quoted by Botticella et al. 2012, arXiv:1111.1692, sec. 7.4; Kroupa 8-40 Msun gives 0.0101
        0.0068,   # Salpeter 8-40 Msun: Madau & Dickinson 2014, arXiv:1403.0007, sec. 6, below eq. 16
        0.0118)   # Chabrier 8-100 Msun: Pillepich et al. 2018 (TNG), arXiv:1703.02970, sec. 2.3.3
E_SN = (1e51,)    # erg each: TNG (arXiv:1703.02970, sec. 2.3) and EAGLE (Crain et al. 2015, arXiv:1501.01311, sec. 2.4); no range stated
M_BH = (4.297e6, 0.012e6)   # Msun, Sgr A*: GRAVITY Collaboration 2022, arXiv:2112.07478, abstract, sec. 3
EPS_R = 0.1       # radiative efficiency, the usual value (frozen page)
THRESH = 0.3      # frozen page
SHOWN_RETAINED = [
    ("FIRE-2", 0.7, 0.7, "Hafen et al. 2019, arXiv:1811.11753, sec. 3.1, inside R_vir at z = 0.25"),
    ("TNG, EAGLE, SIMBA", 0.30, 0.60, "Ayromlou et al. 2023, arXiv:2211.07659, sec. 3.1, 1e12 to 1e13 Msun"),
    ("TNG-100 gas", 0.25, 0.55, "Davies et al. 2020, arXiv:1908.11380, sec. 3.1, gas only, 1e12 to 10^12.5"),
]
SHOWN_WIND = [
    ("resolved, solar neighbourhood (TIGRESS), hot wind", "0.02", "Kim & Ostriker 2018, arXiv:1801.03952, abstract"),
    ("resolved, SMAUG suite", "0.1 to 0.2", "Kim et al. 2020, arXiv:2006.16315, abstract"),
    ("resolved, Li, Bryan & Ostriker 2017", "0.1 to 0.5", "arXiv:1610.08971, abstract"),
    ("TNG, energy put in per SN energy", "0.9 to 3.6", "Pillepich et al. 2018, arXiv:1703.02970, sec. 2.3.2"),
    ("EAGLE, energy put in per SN energy", "0.3 to 3 (median 0.70)", "Crain et al. 2015, arXiv:1501.01311, sec. 2.4, 3.1"),
    ("hot outflows cannot escape halos above ~1e12 Msun", "-", "Li & Bryan 2020, arXiv:1910.09554, abstract"),
]
SHOWN_VC = [
    ("21.1 kpc, globular clusters", "206 (+19 -16) km/s", "Watkins et al. 2019, arXiv:1804.11348, eq. 12"),
    ("39.5 kpc, globular clusters", "214 (+17 -15) km/s", "Watkins et al. 2019, eqs 15-17"),
    ("100 kpc, globular clusters", "151 (133 to 178) km/s from M(<100)", "Eadie & Juric 2019, arXiv:1810.10036, abstract"),
    ("100 kpc, halo stars", "162 (144 to 177) km/s from M(<100)", "Deason et al. 2021, arXiv:2010.13801, abstract"),
]
