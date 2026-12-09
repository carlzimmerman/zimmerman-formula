# Audit of three 2026-12-09 lanes (SR_LAW, ASG1, TVS1), copied in from a temporary folder

Carl pasted this audit's summary into chat on 2026-12-09. Its files were in temporary folders that a reboot would
clear, so they are copied here verbatim, with nothing edited. The scripts run from the repo root (`Path.cwd()`).

- `srlaw/`: SR_LAW's 111 stored expressions regraded with the original 175-galaxy PD1 SPARC fit (`actual_pd1.py`,
  `actual_pd1_A3b.py`), plus checks on SR_LAW's splits, geometry and widths (`audit.py`, `controls.py`).
- `tvs1/`: TVS1's two-variable screen rechecked on source-derived points (`check.py`), plus a PD1 cross-check.
- `asg1/asg1_main_rerun.out`: an independent rerun of ASG1's 37,491,750 members per footing.

**Reproduced here on 2026-12-09, before VFR1 used any of it:**
- `actual_pd1_A3b.py`: log byte-identical.
- `controls.py`: log byte-identical.
- `audit.py`: identical apart from one float in the 17th significant digit.
- ASG1 rerun against the committed `asg1_main.out`: identical except peak memory (0.378 vs 0.420 GB).

What the audit shows, and what VFR1 does with it: `../FROZEN_CRITERIA.md`. The errata it calls for are in each
lane's folder (`ERRATUM_2026-12-09.md`).
