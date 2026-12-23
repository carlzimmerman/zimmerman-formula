#!/bin/bash
# MFG1: the VizieR queries behind the sample (only the named columns). mfg_queries.sh blind : galaxies and cluster brightnesses. mfg_queries.sh open : cluster positions, asked once, after the power check.
cd "$(dirname "$0")/data" || exit 1
get() { args=(); for c in $2; do args+=(--data-urlencode "-out=$c"); done; curl -s -m 100 -A catalogue-check -G "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv" --data-urlencode "-source=$1" "${args[@]}" -d "-out.max=unlimited" | grep -v '^#' > "$3"; echo "$3 $(wc -l < "$3")"; }
if [ "$1" = blind ]; then
  get J/AJ/145/101/catalog "Name RAJ2000 DEJ2000 a26 b/a AB Bmag Kmag f_Kmag TT Mcl Dist f_Dist KLum MHI Ti1 MD" ungc.tsv
  get J/ApJ/933/47/table9 "Name Host RAJ2000 DEJ2000 gMag VMag logMs mu0V re e_re" elves.tsv
  get J/MNRAS/396/1075/tables3 "GType [GPH2009] Dist (V-I)0 VMAG logM" geo_clusters.tsv
  get J/A+A/442/85/table1 "Group Name TType Dist VMAG R SBmean NGCC Nout" sha_gal.tsv
  get J/A+A/442/85/glcl "[SPM2005] rh VMAG0 (V-I)0" sha_clusters.tsv
elif [ "$1" = open ]; then
  get J/MNRAS/392/879/table3 "[GPH2009] RAJ2000 DEJ2000 rp" geo_places.tsv
  get J/A+A/442/85/glcl "[SPM2005] RAJ2000 DEJ2000 dproj" sha_places.tsv
fi
