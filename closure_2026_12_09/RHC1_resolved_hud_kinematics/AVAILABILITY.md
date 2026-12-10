# RHC1 availability table (look-up of 2026-12-09, before any data file was opened)

A look-up only: web pages, READMEs, file listings and HTTP HEAD sizes; small text tables (< 2 MB) were read to check
their columns. No cube was downloaded for this table. Every URL answered HTTP 200 or a listing, unless marked.
Class: C = public reduced cube (FM fit, counts for the word); T = public ring table only (information row);
N = no public reduced product (NOT EVALUABLE, no surrogate).

## HUDs / UDGs

| galaxy | paper | product | URL | size | access | class |
|---|---|---|---|---|---|---|
| AGC 114905 | RAW_CUBE / CUBE_CD (the record's own reduction of public VLA data) | C+D cube, 1.2 mJy | on disk, `deepseek_push/AGENTS_2026_12_10/CUBE_CD/work/agc114905_CD12.cube.fits` | 22.6 MB | on disk | **C** |
| Gault+2021 HUDs (incl. AGC 114905, 122966, 219533, 248945, 334315, 749290) | Gault+2021, ApJ 909, 19 | HIimages.tar.gz, "HI data cubes" (final reduced products) | https://scholar.valpo.edu/phys_astro_fac_pub/186/ (landing page 200); file link `.../cgi/viewcontent.cgi?filename=0&article=1187&context=phys_astro_fac_pub&type=additional` | 166,944 kB | **Cloudflare challenge (HTTP 403)**: not bypassed; for Carl's browser | N here (C if Carl fetches it) |
| same | Gault+2021 | global tables T1-T4 (incl. HI PA and inclination) | https://iopscience.iop.org/0004-637X/909/1/19/suppdata/apjabd79dt{1..4}_ascii.txt | 1-2 kB each | direct | global only |
| AGC 114905 | Mancera Pina+2022 (2112.00017), +2024 (2404.06537) | none ("on reasonable request") | - | - | none | N |
| AGC 122966, 219533, 248945, 334315, 749290 | MP2019 (1909.01363), MP2020 (2004.14392) | global Table 1 only | https://iopscience.iop.org/2041-8205/883/2/L33/suppdata/apjlab40c7t1_ascii.txt | ~1 kB | direct | N |
| FRIDA UDGs (incl. AGC 114905, 242019) | FRIDA I (2611.14635) | Sigma_HI(R) profiles only (no V, i, sigma) | https://pavel-mancera-pina.github.io/frida_data/FRIDA_SigmaHI.zip | 4.3 kB | direct | N (no kinematics) |
| 4 HUDs | Kong+2022, ApJ 936, 166 (arXiv 2204.05981) | global / mass-model tables; curves as figures | https://iopscience.iop.org/0004-637X/936/2/166/suppdata/apjac8875t{1,2,3}_ascii.txt | 1-2 kB | direct | N |
| AGC 242019 | Shi+2021, ApJ 909, 20 (2101.01282) | per-ring table: R, Vrot, Vcirc, sigma, PA, i (HI and Halpha) | https://iopscience.iop.org/0004-637X/909/1/20/suppdata/apjabd777t2_ascii.txt | 1,382 B | direct | **T** |
| 7 Apertif UDGs | Siljeg+2024 (2409.18825) | none | - | - | none | N |
| AGC 748816 | MALS (2611.35656) | none | - | - | none | N |
| UGC 2162 | Sengupta+2019 (1907.10240) | none | - | - | none | N |
| WALLABY J125956-192430 | WALLABY UDG search (2510.19466) | cubelet + kinematic products (CASDA) | CASDA datalink | < 1 MB | **login (HTTP 401)** | N here |

## SPARC controls (K2)

| galaxy (SPARC name) | product | URL | size | access |
|---|---|---|---|---|
| DDO 154 (DDO154) | LITTLE THINGS natural-weighted cube | https://bulk.cv.nrao.edu/littlethings/ddo154/HI/DDO154_NA_ICL001.FITS | 455,552,640 B | direct |
| DDO 168 (DDO168) | same | https://bulk.cv.nrao.edu/littlethings/ddo168/HI/DDO168_NA_ICL001.FITS | 434,324,160 B | direct |
| DDO 87 (UGC05918) | same | https://bulk.cv.nrao.edu/littlethings/ddo87/HI/DDO87_NA_ICL001.FITS | 437,365,440 B | direct |

Other LITTLE THINGS cubes (DDO 133, DDO 126, WLM, UGC 8508, NGC 2366) are public but not in SPARC with Q <= 2.
Iorio+2017's 3D-Barolo curves (finalrot.zip, 28.6 kB, linked from the Fraternali downloads page) are public; VizieR
J/MNRAS/466/4159 still fails.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
