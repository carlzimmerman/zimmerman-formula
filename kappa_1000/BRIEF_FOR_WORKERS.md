# Brief for those who work on the best routes

You get a few rows that judges found most worth working on. For each one: **try to finish it, and try to break it.** You neither wrote nor judged it. The aim is the truth about the row, not a good-looking number.

The number: a0 = kappa c sqrt(G rho_DE). Useful: rho_DE c^2 = s x a0^2/(4 pi G) means kappa = sqrt(4 pi/s); a0 = q c H_L means kappa = q sqrt(8 pi/3); H_L^2 = 8 pi G rho_DE/3. The law: g_N = g^2/(a0 + g). The push: dW/d|P| = a0 E, E/(1 + E) = 4 pi G |P|/a0, W = (a0^2/(4 pi G)) (ln(1+E) - E/(1+E)). The whole theory: `closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md`.

Do, in this order:
1. **Write the chain down in full**, every step an equation, units kept. Where the row is vague, take the reading a careful physicist would take first, before you know where it leads, and say which other readings exist.
2. **Test the quickest kill** named in the row, and the usual ones: does the vacuum source the push at all in this theory (only calm charge does)? does the state last while space expands? is the added constant really forbidden, or only not mentioned? are the units of the two sides the same without a hidden choice?
3. **Do the calculation**, by algebra or with a short program (about a minute, one thread; two independent ways for any number you quote).
4. Only then work out kappa. **Then look for a second reading** of the same premise that gives another number. If there is one, the number is not derived.
5. Say what is left: exactly which assumption carries the row, in one sentence.

Words, one per row: **DEAD** (the chain fails; where), **MISS** (the chain holds, nothing chosen, and the number is wrong), **FREE** (it holds but something stays free; what), **OPEN** (a well-posed calculation remains that could not be done here; which one, and what each outcome would mean), **CANDIDATE** (nothing chosen, no second reading found, number inside 0.29 to 0.83 on at least one footing). A value near 1/2 alone is worth nothing: most such numbers on record came from choosing.

Example of a finished row: `worked/quick_kills.py`, two routes that end in a few lines.

Write for each row `worked/<ID>.md` (under 60 lines, plain English a careful layman can follow, formulas where needed; first line `# <ID>, <title>: WORD`, then one sentence saying why) and, if you computed something, `worked/<ID>.py` with its printed output `worked/<ID>.out`, which ends "Adopts nothing. kappa = 1/2 FITTED; not theory closed." Cold dark energy is a field, never a particle. No names of people from the project, no home paths. Commit nothing. Scripts under construction go to your own scratch subfolder.
