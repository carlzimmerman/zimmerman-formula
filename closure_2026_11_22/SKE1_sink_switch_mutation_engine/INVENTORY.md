# SKE1 INVENTORY (written with the criteria, before any number)

What the record already closed or tried, so the engine does not re-find it:
- Static keys (NED2-NED5, SLR2a/b): 23,806 gate formulas; the last survivor No^3/rb DOES NOT FORM (NED5). SKE1 does
  not search keys; it keeps the record's count switch and mutates dynamics.
- Conservative stops (STP1, DSW1, ACT2): no field coupling pays an instantaneous count switch (step theorem); no local
  energy-conserving switch with field memory stands; the escape named is per-element memory plus a sink. SKE1 assumes
  that escape and asks which sink and which switch rule form the halo. The energy channel is NOT derived here.
- Shock heat (SHK1, VSH1): heat pays about half and needs cooling; settles off the layout. SKE1's sinks remove energy
  outright (the cooling SHK1 lacked), so a pass here says what the channel must deliver, not that it exists.
- Irreversible settling onto an imposed target with an isotropic spread J(g) (SET1): CLOSED. SKE1 imposes no target;
  the law layout must come out of the held push (the law is the unique static solution, EQUATIONS_IN_ORDER lawS_unique).
- STP1's positive control (constant-rate friction gamma = v_law(x_k)/x_k): STOPS OFF THE LAYOUT, holds 4/16, D_k
  0.88-1.86. Reproduced here as KA2. Read before the sheet: residual dust inside x_k (1.1-3.0 M_b) acts like extra
  baryons for the held law, which is why giants over-fill.
- Supply caveats: RRG1 reference supply (LCDM-like retention); RTN1 (record's own law-off infall, D_k <= 0.32); CLA2/CLA3
  (3D clumpy: giants near 1, dwarfs 25-35 % short).

Files: FROZEN_CRITERIA.md, FROZEN_SHA256.txt, ske1_shells.py (forward model, copy-and-modify of STP1 A3), ske1_engine.py
(engine), results.jsonl (every run, appended as it lands), ske1_ka*.out/.json, ske1_report.out/.json, run_commands.txt.
