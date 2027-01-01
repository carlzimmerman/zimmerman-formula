# MGO1's table of sources (data only; read by mgo1.py). Masses in Msun. (value, source and radius, how read)
# Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
HOT = {
    "MB15":   (4.3e10,  "Miller and Bregman 2015, ApJ 800, 14, arXiv:1412.3116; O VIII emission; 4.3 (+0.9/-0.8)e10 inside 250 kpc, Z = 0.3", "abstract (mass); body sec. 5.1 (Z)"),
    "S15":    (2.6e10,  "Salem et al. 2015, ApJ 815, 77, arXiv:1507.07935; LMC ram pressure; 2.6 +- 1.4e10 inside 300 kpc, no Z needed", "abstract; body sec. 6.1"),
    "F17":    (1.2e11,  "Faerman, Sternberg and McKee 2017, ApJ 835, 52, arXiv:1602.00689; warm and hot, 1.2e11 inside r_vir = 250 kpc (hot 9.4e10), Z = 0.5", "abstract (total); body Table 3"),
    "F20":    (5.5e10,  "Faerman, Sternberg and McKee 2020, ApJ, arXiv:1909.09169; isentropic, 5.5e10 inside 283 kpc (4.6e10 inside r_vir), Z 1.0 to 0.3", "abstract; body sec. 8, 9"),
    "G12":    (2.3e11,  "Gupta et al. 2012, ApJ 756, L8, arXiv:1205.5037; O VII absorption, uniform sphere, 2.3 +- 2.1e11 over 239 kpc (abstract: over 1e10), Z = 0.3", "abstract (lower bound only); body sec. 4 (the number)"),
    "N16A":   (2.0e10,  "Nicastro et al. 2016, ApJL 828, L12, arXiv:1604.08210; O VII absorption, model A 0.2 (+0.3/-0.1)e11 inside 300 kpc, Z = 0.3", "abstract (no number); body sec. 3.6, Table 2"),
    "N16B":   (1.3e11,  "Nicastro et al. 2016, model B 1.3 (+2.1/-0.7)e11 inside 300 kpc, Z = 0.3", "body sec. 3.6, Table 2"),
    "LB17":   (3.5e10,  "Li and Bregman 2017, arXiv:1710.02116; 3 to 4e10 inside 250 kpc (middle taken), Z = 0.3", "abstract; body Table 1 (2.5 to 3.9e10)"),
    "B18":    (2.8e10,  "Bregman et al. 2018, ApJ 862, arXiv:1803.08963; 2.8 +- 0.5e10 inside 250 kpc", "body sec. 2.5 (abstract has no Milky Way mass)"),
}
MAIN_HOT = "MB15"
ZH_MAIN = 0.3        # Z_halo / Z_sun: Miller and Bregman 2015 take 0.3 (body sec. 5.1)
COOL = {
    "Zheng19": (3.1e9, "Zheng, Peek, Putman and Werk 2019, ApJ 871, 35, arXiv:1710.10703; Si IV, |v_LSR| <= 100 km/s, at least 3.1e9 inside 75 kpc (all speeds 4.7e9, overlaps the Stream)", "abstract; body sec. 5.3, eq. 13, 14"),
}
COOL_MAIN = COOL["Zheng19"][0]
COS = {   # galaxies of the Milky Way's size, not the Milky Way: shown, no vote
    "Werk14 >6.5e10":    (6.5e10, "Werk et al. 2014, arXiv:1403.0947, COS-Halos cool gas, lower limit", "abstract"),
    "Prochaska17 9.2e10": (9.2e10, "Prochaska et al. 2017, arXiv:1702.02618, cool gas 9.2 +- 4.3e10", "abstract"),
    "Stern16 1.3e10":    (1.3e10, "Stern et al. 2016 as given by Tumlinson, Peeples and Werk 2017, arXiv:1709.09180, sec. 5.2", "review body (Stern not read)"),
}
MAG = {
    "gas":   (4.16e9, "Fox et al. 2014, arXiv:1404.5514: Stream + Bridge + Leading Arm 2.0e9 (d/55 kpc)^2 (sec. 5); LMC H I 0.44e9 and SMC H I 0.42e9 (D'Onghia and Fox 2016, arXiv:1511.05853, Table 1); LMC corona 1.3e9 inside 35 kpc (Krishnarao et al. 2022, arXiv:2209.15017; may overlap Fox's ionized gas)", "abstracts; bodies as named"),
    "stars": (3.0e9,  "LMC 2.7e9 (van der Marel 2006, astro-ph/0404192, sec. 1); SMC 0.3e9 (D'Onghia and Fox 2016, Table 1; Stanimirovic et al. 2004 give up to 1.8e9 inside 3 kpc)", "bodies as named"),
}
