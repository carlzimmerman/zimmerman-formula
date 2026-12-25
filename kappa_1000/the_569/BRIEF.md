# Brief for the workers

You get 25 routes by which a pure number, kappa, might be derived. You neither wrote nor judged them. For each one: **finish it as far as it goes, and find out where it breaks or what it leaves open.** The aim is the truth about the route. Neither a good-looking number nor a quick verdict is worth anything. Some rows have been worked before and have a known outcome.

**You are not told which value of kappa observations ask for, on purpose.** If you know it or come across it, do not use it, do not steer towards it, and do not mention it. At the end you are asked whether you knew.

**Read only** this brief, your sheet and `check_pack.py`. Open nothing else in the repository, do not search it, do not look at its history. Knowing an earlier answer makes your work worthless. Known physics may be looked up on the web, in plain general terms: never put a name, an address or anything about this project in a query.

## The setting
**The number.** Galaxies obey a law with one pull in it, a0. Empty space has one mass density, rho_DE (dark energy, a cosmological constant). Define kappa by **a0 = kappa c sqrt(G rho_DE)**. A derivation would say why kappa has the value it has, with nothing chosen on the way.

**The law ("form B").** g_N = g^2/(a0 + g): g_N the pull of ordinary matter by Newton, g the real pull. Strong pulls: g = g_N. Weak ones: g = sqrt(a0 g_N).

**The picture behind it.** Cold dark energy is a cold fluid with a conserved charge; it is a field, never a particle. While it is **calm** it pushes itself apart; the push balances gravity, and the calm charge at rest makes exactly the extra pull of the law. Charge can also be **free** (loose, hot): then it does not push and only falls. Calm charge that has broken loose does not become calm again.
- Flux of the push: P, with div P = density of calm charge above its mean. D = 4 pi G |P|/a0 is the load.
- Strength of the push: E in units of a0, with **D = E/(1 + E)**: the load never passes 1, the strength has no upper end.
- Energy of the push: W(|P|), dW/d|P| = a0 E, so **W = (a0^2/(4 pi G)) (ln(1 + E) - E/(1 + E)) = (a0^2/(4 pi G)) (-ln(1 - D) - D)**. For small loads W = (a0^2/(4 pi G)) (D^2/2 + D^3/3 + ...).
- Below a small load (0.07 today, put in by hand) the push is off. A clock field cuts space-time into slices "now"; the flux lies in the slice. There are 5.41 parts of cold charge for one of ordinary matter (fitted).

**Facts you may use.** Only calm charge makes the push; empty space makes none, so there W = 0. Calm charge is conserved and thins out as space grows; the vacuum does not. The energy of the push is an odd-and-even series in |P|: the third power of the size of the flux never comes from a smooth action expanded about zero. A hidden scalar with healthy energy that sets the push's strength always bends the law the wrong way. The energy of the push has inertia nowhere in the action: the flux is not a wave of its own.

**Turning a result into kappa.** With H_L^2 = 8 pi G rho_DE/3 (expansion rate of space with rho_DE alone):
rho_DE c^2 = s a0^2/(4 pi G)  gives  kappa = sqrt(4 pi/s);   a0 = q c H_L  gives  kappa = q sqrt(8 pi/3).

## For each row, in this order
1. **Finish the chain.** Every step an equation, units kept. Where the row is vague take the reading a careful physicist would take first, and settle on it *before* you see which number it leads to.
2. **Look for the false step.** The row names its quickest kill; also ask: does empty space really do this? does it last while space grows? is an added constant really forbidden, or only not mentioned? is the condition met by every a0? do the units need a hidden choice? does the quoted theorem say what the row says it does? Do not trust the row's word for a theorem.
3. **If a step is false, try once to repair it**, honestly: is there a nearby version that holds with nothing chosen? If yes, work that one and say so.
4. **Work out the number** of the first reading, even if the chain is broken (then it is "granted", the number that would follow if the false step were let through). By algebra, or by a short program if algebra does not do it (one thread, under 20 seconds: the machine is busy). If a quantity has to be chosen, leave it in as x and say what it is and which range would be natural.
5. **Look for a second reading** of the same words that gives another number.
6. **Large pure numbers.** Does the finished chain contain a pure number above 10 (a power of pi, an area or volume of a special shape, a count, a critical value)? Say where it comes from and whether it reaches the result.

Take each row on its own merits; neighbours on your sheet may look alike and end differently. Give more time to rows whose chain looks sound: a row that holds is worth ten that do not.

## Words
**DEAD**: a step is false. Say which, so that somebody else can check it. Not for rows that are merely incomplete.
**FREE**: no step is false, but the number hangs on something that nothing in the row or the setting fixes. Say what.
**OPEN**: a well-posed calculation with nothing chosen remains, which could not be done here. Say exactly which, and what it would decide.
**NUMBER**: it holds, nothing is chosen, no second reading found, one number comes out, whatever that number is.
Neither DEAD nor FREE is the safe word. Use the one that is true.

## Write
One file, `packs/<your pack>.jsonl`, one JSON object per line and row (write it with a small Python script from your scratch folder, so that quoting is right), with these keys:

- `no`: the number on the sheet, "T001"
- `word`: DEAD, FREE, OPEN or NUMBER
- `text`: the working, 70 to 170 words, plain English a careful layman can follow, with the equations that matter. It must stand alone: what the route claims, how it runs when finished, where it ends. No Greek letters by code, write kappa, rho_DE, pi.
- `formula`: kappa of the first reading as a Python expression in pi, sqrt, log, exp, sin, cos, tan, atan, asin, acos, sinh, cosh, tanh, and x for the free quantity if there is one. Not a rounded decimal, unless a program found the number. Empty if no number can be had.
- `x_is`: what x is, and its natural range; empty if there is no x
- `x_range`: [low, high] or null
- `others`: a list of [formula, "which reading"], may be empty
- `false_step`: for DEAD: the step that is false and why, in one or two sentences; else empty
- `kind`: for DEAD, one letter: A empty space does not do what the row needs · B it does not last while space grows · C nothing forbids an added constant · D true for every a0 · E wrong sign, or bends the law the wrong way · F the scale drops out, or depends on the size or mass of a body · G the theorem or formula is false or does not apply here · H hopeless in size, by many powers of ten · I gives another law of galaxies than the one measured · J something else. Else empty
- `theory_only`: true if the row dies only because of how the push works in the picture above, and could live in another theory with the same law; else false
- `large`: "none", "chosen", "cancels" or "comes in"
- `large_what`: the large number and its origin; empty if none
- `repair`: one sentence: the nearest version that holds and what it gives, or why there is none
- `carries`: one sentence: the assumption that carries the whole row
- `how`: "algebra", "program" or "argument"
- `sources`: formulas taken from the literature, each with "looked up" and where, or "from memory"; empty if none

Then run `python3 -B check_pack.py packs/<your pack>.jsonl`. It checks the format and prints what your formulas come to. Correct what it complains about. Do not change a reading because of a number.
If you used programs, put them together in `packs/<your pack>.py`, with the printed output in `packs/<your pack>.out`. It must run by itself from any folder and print the same each time.

No names of people from the project, no home paths, no mail addresses in any file. Commit nothing. Scratch work goes to your own scratch folder. Start no helpers. Stop no program that you did not start.

**Your last message** (short): how many of each word; the two or three rows whose chain stood up best, and why; whether you knew or met the wanted value of kappa, and where.
