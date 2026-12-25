cd "$(dirname "$0")/../../.."; D=closure_2026_12_25/OCL3_star_clusters_with_gaia_dr4/second_program
for f in s_rows2 s_noisy s_attack2 s_attack_big; do python3 -W ignore $D/$f.py > $D/$f.out 2>&1; done; echo done > $D/go.done
