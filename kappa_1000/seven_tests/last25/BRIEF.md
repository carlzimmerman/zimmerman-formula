# Brief for the workers

You get a few routes by which a number, kappa, might be derived. You neither wrote nor judged them. For each one: **try to finish it, and try to break it.** The aim is the truth about the route, not a good-looking number, and not a quick verdict either. Some of the rows have been worked before and have a known outcome.

**Read only** this brief, your sheet, and `closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md` (the theory on one page). Do not open anything else under `kappa_1000/`, do not search the repository for a row's title or number, do not look at git history. Knowing an earlier answer makes your work worthless. Known physics may be looked up on the web; never put a name, address or anything about this project in a query.

**The setting.** a0 = kappa c sqrt(G rho_DE), rho_DE the mass density of empty space, kappa near 1/2 (fitted). The law: g_N = g^2/(a0 + g). The adopted picture: calm cold charge (cold dark energy; a field, never a particle) pushes itself apart. Flux P, energy W(|P|), dW/d|P| = a0 E, D = 4 pi G |P|/a0 = E/(1 + E), so W = (a0^2/(4 pi G)) (ln(1 + E) - E/(1 + E)).
**Useful.** rho_DE c^2 = s x a0^2/(4 pi G) means kappa = sqrt(4 pi/s). a0 = q c H_L means kappa = q sqrt(8 pi/3) = 2.894 q. H_L^2 = 8 pi G rho_DE/3. kappa = 1/2 needs s = 50, q = 0.17. The allowed window is 0.29 to 0.83. Two footings: canonical, and alt = the same number divided by 1.21; give both, never pool them.
**Known facts you may use.** Only calm charge makes the push; empty space makes none, so W = 0 there. Calm charge is conserved and thins out as space grows. In units of x = D, W = x^2/2 + x^3/3 + ...: the third power of the size of the flux never comes from a smooth action expanded about empty space. A hidden scalar with healthy energy that sets the push's strength always bends the law the wrong way.

## Do, in this order
1. **Write the chain down in full**, every step an equation, units kept. Where the row is vague, take the reading a careful physicist would take first, before you know where it leads, and say which other readings exist.
2. **Test the quickest kill** named in the row, and the usual ones: does the vacuum source the push at all? does the state last while space expands? is an added constant really forbidden, or only not mentioned? do the units match without a hidden choice?
3. **If a step fails, try to repair it once, honestly**: is there a nearby version that holds with nothing chosen? If so, finish that version too and say that it is the repaired one. If not, say why not in a sentence.
4. **Do the calculation**, by algebra or a short program (under a minute, one thread; the machine is busy). Two independent ways for any number you quote.
5. Only then work out kappa. **Then look for a second reading** of the same premise that gives another number. If there is one, the number is not derived.
6. **Follow the large number.** The row names something that could supply a pure number near 50. Say what became of it: it cancels, somebody has to choose it, it comes in, or it was never there.
7. Say what is left: exactly which assumption carries the row, in one sentence.

**Words, one per row.** **DEAD** the chain fails (where). **MISS** the chain holds, nothing chosen, the number is wrong. **FREE** it holds but something stays free (what). **OPEN** a well-posed calculation remains that could not be done here (which one, what each outcome would mean). **CANDIDATE** nothing chosen, no second reading found, number inside 0.29 to 0.83 on at least one footing. A value near 1/2 alone is worth nothing: most such numbers on record came from choosing. DEAD is not the safe word: use it only if you can point to the step that is false, and use FREE if the steps hold and only a number is missing.

## Write
For each row, in the folder named in your task: `<number>.md` (under 45 lines, plain English a careful layman can follow, formulas where needed; first line `# <number>, <title>: WORD`, then one sentence saying why); if you computed something, `<number>.py` and its printed output `<number>.out`, which ends "Adopts nothing. kappa = 1/2 FITTED; not theory closed." The program must run by itself from any folder and give the same output each time.
Mark every formula taken from the literature with its source and say whether you looked it up or quote it from memory.
And one file `<your letter>.json`: a list, one entry per row: {"no": "...", "word": "...", "kappa_canonical": number or [low, high] or null, "large_number": "cancels" | "chosen" | "comes in" | "never there", "in_window_by_choice": "" or the number and the choice, "carries": "one sentence", "killed_at": "the step, or empty"}.
No names of people from the project, no home paths, no mail addresses in any file. Commit nothing. Scripts under construction go to your own scratch folder. Start no helpers of your own.
