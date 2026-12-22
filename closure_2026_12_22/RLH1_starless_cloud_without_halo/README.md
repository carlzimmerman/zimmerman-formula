# RLH1: can the law hold a starless hydrogen cloud with no halo?

2026-12-22. Rules `CRITERIA.md` (114a1593f4, before any program), first run and `AMENDMENT_A1.md` (622791caa2). Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt, never pooled.

**No word.** The known answer (K1) failed as written: the authors' printed halo does not give their printed numbers in either of two independent programs. The frozen rule then forbids a word. What follows is a reading.

**Reading: FRAGILE HOLDS, FADES, on both footings.** The isolated starless cloud J1351+0039 can be held by the law pulling with the cloud's own gas, over 99 per cent of it ionised and unseen, and no halo.

| | law canonical | law alt | cold halo, mass and concentration free | halo drawn to the cosmic concentration | Newton, all the gas, no halo |
|---|---|---|---|---|---|
| free numbers (besides distance) | 1 | 1 | 2 | 1 | 1 |
| chi^2, printed gas table | 7.4 for 3 (p 0.06) | 6.9 for 3 (p 0.08) | 5.7 to 5.8 for 2 (p 0.06) | 9.9 to 11.0 for 3 (p 0.02 to 0.01) | 17.4 for 3 (p 0.0006) |
| chi^2, set-up that returns the known answer (below) | 6.3 for 3 (p 0.10) | 5.5 for 3 (p 0.14) | 3.4 for 2 (p 0.18), concentration 4 | 8.0 for 3 (p 0.05), concentration 7.6 | not run |

- So the law with its own gas does about as well as a halo of the usual kind, and less well than a halo free to be unusually diffuse, which has one number more.
- The cloud: all gas 1.8e8 / 1.5e8 Msun, edge 70 / 66 kpc, distance 4.2 / 4.1 Mpc.
- FRAGILE because two other ultraviolet backgrounds give STRAINED (p 0.007 to 0.05).
- It is a weak test of the law: a0 anywhere from half to ten times ours gives chi^2 between 6 and 10.5.
- FADES: it drifts apart or together in about 11 Gyr (0.8 Gyr if the gas always had time to reach its balance temperature). A cold halo holds it for good.
- The hand-made rule "thin gas does not feed the law" does not hurt: still held for cuts up to 5.9e-4 / 7.1e-4 per cm^3 in the second program (above 5e-4 the programs differ, since gas out to a megaparsec then decides). TGC1 needs 5.4e-5 for the web and 4e-4 to 6.6e-4 round galaxies.
- Two thirds of the gas lies beyond 18 kpc, where heating takes longer than the age of the universe, so it cannot have settled onto the temperature curve by itself. The model takes it to be there.
- The authors' own objection stands for the gas they see: neutral gas alone as the source fails (chi^2 19 to 30).

**The size on the VLA map (a look, added after A1).** Put through the real beam and noise, the law's cloud is wide and faint: a peak as bright as the one measured comes up in 4 to 5 per cent of simulated maps. Given such a peak, its size is ordinary. With the map counted in, minus two log likelihood is 10.4 / 9.2 for the law, 8.4 for the best free halo, 11.1 for a halo drawn to the cosmic concentration. The map in hand does not decide.

**Correction (later the same day, RLH2).** The widths below separate the law from a halo of the *usual* concentration. They do not prove the law: a halo of freely chosen, low concentration gives the same patch. A sharp map of one cloud can rule the law's cloud out, not in. RLH2 also tried the published ring averages: CANNOT TELL.

**What would decide (written down before such a map exists).** Full width of the neutral patch at half its true centre column:

| cloud | law, canonical / alt | halo, usual concentration (13) | halo, concentration 9 | halo, very diffuse (3.8) |
|---|---|---|---|---|
| J1351+0039 | 2.0 / 1.9 kpc (115 / 109 arcsec at 3.6 Mpc) | 0.5 kpc | 0.7 kpc | 1.3 kpc |
| M51 clouds S, N (the paper names no interferometer map) | 2.0 / 1.8 to 1.9 kpc (about 50 arcsec at 8 Mpc) | 0.5 kpc (12 arcsec) | 0.8 kpc | 1.8 to 1.9 kpc |

In the set-up that returns the known answer: law 2.2 / 2.1 kpc for both clouds, halo of concentration 13 0.5 kpc, 9.5 0.7 kpc, 3.8 1.3 kpc (J1351+0039) and 1.8 kpc (M51)

Range for the law over gas temperatures 1.2 times cooler or hotter and the HM12 background: 1.4 to 2.8 kpc. A settled, undisturbed starless cloud with a patch well under 1 kpc would count against the law without a halo. A wide patch would not prove the law, since a very diffuse halo looks the same near M51.

**Cloud-9 fits neither.** Best chi^2 20.9 / 15.1 for the law, 10 to 11 for a halo; its line is narrower than any gas on this temperature curve can give, and its authors see it being stripped.

**For our record.** Prediction P20 (L99: no starless dark clumps) is not broken by J1351+0039 on this reading. It is not confirmed either.

**Why the known answer failed.** Found by the blind second program and repeated in the first: end the halo's mass at its outer radius and take the gas 1.16 times hotter than the printed table, and all seven printed numbers come back (within 6 per cent there, 35 per cent here, where a tenth in temperature moves the result by a factor 6), and K2 passes too. An own calculation from atomic rates also wants 3 to 12 per cent hotter gas. The authors' mass then comes out at 7.4e9 Msun against their 7.5e9. This is the likely cause, not proven, and it replaces the guess in the amendment. The law's cloud contains no halo and barely notices: chi^2 7.4 becomes 6.3.

**Checks.** K3 and K4 pass and the deliberate error shows. The second program (`second_program/`), written from the rules and formulas alone, gives chi^2 7.37 / 6.83, the same distance and patch, growth time 10.6 / 10.2 Gyr, and the same K1 failure. It also corrects the rules: the law's one-temperature sphere can grow a mode at high density; the temperature curve does fall below 8.7e3 K at the very edge; the hand estimates of mass and speed were low. Section 4 of the paper and the M51 appendices were read in summary only.

Must not be said: dark halos ruled out; law confirmed; cloud explained.

Files: `rlh1.py` (first run), `rlh1_a1.py law|halo`, `rlh1_halo.py 1|0.72`, `rlh1_size.py`, `rlh1_tell_apart.py`, `rlh1_patch.py`, `rlh1_factors.py`, `rlh1_repair.py`, `rlh1_temperature.py`, `rlh1_k1_scan.py`, each with its `.out`. Sources: [J1351+0039](https://arxiv.org/abs/2612.06403), [second measurement](https://arxiv.org/abs/2609.29852), [M51 clouds](https://arxiv.org/abs/2607.21034), [Cloud-9](https://arxiv.org/abs/2607.06712), [gas model](https://arxiv.org/abs/1609.01301), [neutral share](https://arxiv.org/abs/1210.7808), [cosmic concentration](https://arxiv.org/abs/2608.04362).
