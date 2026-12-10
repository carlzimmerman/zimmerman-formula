# RHC1 fetch log (2026-12-09, anonymous HTTPS GET, generic client name; files in git-ignored raw/, never committed)

| file | URL | bytes |
|---|---|---|
| raw/lt/DDO154_NA_ICL001.FITS | https://bulk.cv.nrao.edu/littlethings/ddo154/HI/DDO154_NA_ICL001.FITS | 455,552,640 |
| raw/lt/DDO168_NA_ICL001.FITS | https://bulk.cv.nrao.edu/littlethings/ddo168/HI/DDO168_NA_ICL001.FITS | 434,324,160 |
| raw/lt/DDO87_NA_ICL001.FITS | https://bulk.cv.nrao.edu/littlethings/ddo87/HI/DDO87_NA_ICL001.FITS | 437,365,440 |
| raw/shi2021_t2.txt | https://iopscience.iop.org/0004-637X/909/1/20/suppdata/apjabd777t2_ascii.txt | 1,382 |
| raw/iorio/finalrot.zip | Iorio+2017 rotation curves (Dropbox link on the Fraternali downloads page), fetched by the availability look-up | 28,572 |

sha256 in MANIFEST.sha256. Not fetched: the Gault+2021 HIimages.tar.gz (browser challenge; for Carl). Script: fetch_rhc1.sh.
AGC 114905's cube is the record's own on-disk reduction (CUBE_CD), not re-fetched.

## Added 2026-12-09 (after D-pre.2): Carl's own browser download

| file | source | bytes | sha256 |
|---|---|---|---|
| raw/HIimages.tar.gz | Carl's own browser download from scholar.valpo.edu/phys_astro_fac_pub/186/ (Gault+2021 "HI data cubes"; the page's browser challenge was passed by Carl in his browser, not by this lane) | 170,950,807 | 8a8ad6ab1dda3818b476bb3187a4faef5c2256cedf3a18ba4c8555188c0481cd |

Unpacked with Python tarfile (filter='data', `python3 -I`) into the new folder raw/gault2021/: DataCubes/ with 11 cubes
(A114905, A122966, A219533, A229110, A238764, A248937, A248945, A334315, A748738, A749251, A749290; ~17 MB each). Per-file
sha256 in MANIFEST.sha256. Nothing executed from the archive.
