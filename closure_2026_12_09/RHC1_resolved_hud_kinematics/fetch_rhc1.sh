#!/bin/bash
# RHC1 downloads (git-ignored raw/): LITTLE THINGS natural-weighted cubes for K2 + the Shi+2021 ring table.
set -e
cd "$(dirname "$0")/raw"
UA="research-client"
for g in ddo154:DDO154 ddo168:DDO168 ddo87:DDO87; do
  d=${g%%:*}; n=${g##*:}
  curl -sS -f -A "$UA" -o lt/${n}_NA_ICL001.FITS https://bulk.cv.nrao.edu/littlethings/$d/HI/${n}_NA_ICL001.FITS
done
curl -sS -f -A "$UA" -o shi2021_t2.txt "https://iopscience.iop.org/0004-637X/909/1/20/suppdata/apjabd777t2_ascii.txt?doi=10.3847/1538-4357/abd777" || echo "shi table failed"
shasum -a 256 lt/*.FITS shi2021_t2.txt > MANIFEST.sha256 2>/dev/null || shasum -a 256 lt/*.FITS > MANIFEST.sha256
ls -l lt shi2021_t2.txt
