# Reruns behind the corrected wide-pair notes (24 December 2026)

Information only: adopts nothing. The registered Gaia DR4 label stays UNDECIDED on both footings (canonical / alt, never pooled).
kappa = 1/2, 5.41 and L* are FITTED. AI-assisted research programme; not peer reviewed.

- `PLAN.md`: the rules, written before the reruns.
- `reruns/`: the programs and their outputs. `wcn1_cut.py` is the catalogue's cut on pairs that move too fast; `wcn1_tia1.py`, `wcn1_rvv1.py`, `wcn1_td1.py`, `wcn1_tr1.py`, `wcn1_toy.py` and
  `wcn1_veto.py` make the skies of the published lanes again with it; `wcn1_draw.py` runs the registered last cut with other random seeds; `wcn1_read.py` puts every number in `wcn1_numbers.json`.
- `wcn1_make.py`, `wcn1_audit.py`, `wcn1_rebuild.py`: they write the corrected notes, check them against the published text and numbers, and check that the published sources still give the published notes.

The programs use the project's own folders (Gaia tables, frozen pipeline), which are not in this archive.
