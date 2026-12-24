# Brief for the readers: seven quick tests

You read routes by which a number, kappa, might be derived. You wrote none of them. Put each one to seven tests. The tests can only throw out; passing is no praise.

**The setting.** Galaxies show one pull a0. Dark energy has one mass density rho_DE. They fit a0 = kappa c sqrt(G rho_DE) with kappa near 1/2, fitted. Newton's pull g_N and the true pull g obey g_N = g^2/(a0 + g). The adopted picture: a cold charge ("cold dark energy", a field) pushes itself apart. The push has flux P and energy W(|P|), with dW/d|P| = a0 E and load D = 4 pi G |P|/a0 = E/(1 + E), so W = (a0^2/(4 pi G)) (ln(1+E) - E/(1+E)). A route has to say why a0 and rho_DE are tied, and by which number.
**One unit** below means the push's own energy scale, a0^2/(4 pi G). With kappa = 1/2 the vacuum holds 50 units (18 to 149 for kappa from 0.83 to 0.29). In terms of a field or a length: a0 is about 1/6 of c H (1/10 to 1/3.5).

## The marks
**P** passes. **F** fails, and the row's own words make that plain. **U** the row does not say. **N** the test does not apply to this kind of route.
A doubt is U, never F. Do not finish the row's calculation, do not work out kappa, do not mark a row down because you find it unlikely. Judge the chain as written, not the title.

## The tests
1. **Size.** Where would a number near 50 (in energy) or near 6 (in field or length) come from?
   F: by its own words the chain ends with about one unit in the vacuum, or with a0 about equal to c H, and nothing in it can give a larger number. P: it names a definite source of a larger pure number (a count of parts, an eigenvalue known to be large, a factor such as 8 pi or 16 pi^2 that comes with the physics named), worked out or not. U: the number is left to a calculation and nothing says how large it will be.
2. **Odd power.** W starts with x^2/2 + x^3/3, x the size of the flux. A smooth action expanded about empty space gives even powers only.
   Applies when the route claims to *produce* the law or the push's energy. F: it does so by expanding a smooth action, a small smooth correction or a field with a gap, with nothing sharp at zero push. P: something sharp or without a gap sits at zero push (a hard limit, a kink, a critical point, a one-way process, the size of the flux itself). N: the law is taken as given.
3. **Bending.** The law's energy bends up as a function of the flux squared; a hidden scalar with healthy energy of its own, which sets the push's strength, always makes it bend down.
   Applies when the push comes from another field that is solved for and put back. F: that field is an ordinary healthy scalar. P: it is shown or said why the bending is upward (another kind of field, a constraint, a multiplier). N: no such field.
4. **Does it hold for every a0?** F: the condition used is met whatever a0 is (conservation, no closed loops of work, causality, no ghosts, an identity, a symmetry any a0 respects), or the row says any ratio is allowed. P: the condition holds both a0 and rho_DE (or both a0 and H), and is broken if a0 is changed with rho_DE kept. U: cannot be told.
5. **Field or scale?** Applies when the condition is set on a hole, a horizon, a shell, a wall, or a space filled with flux. F: a mass, radius, charge or field strength is in the condition too, and nothing in the row fixes it. P: as many conditions as unknowns. U: cannot be told. N: no such object.
6. **Does it last?** Applies when something that fills space carries the vacuum energy, or keeps it up: lumps, webs, waves, frozen dirt, a gas, charge that is poured in. F: it thins out as space grows, or needs calm charge to be made anew (that charge is conserved). P: the row gives a reason why it stays constant (a tension, a winding, an attractor that is said to hold). U: cannot be told. N: the vacuum energy is a property of empty space or of the action itself.
7. **Where is c?** F: nothing in the chain is relativistic; c comes in only because rho_DE is written as an energy. P: a horizon, a rest energy, a signal speed, the expansion rate or a relativistic action does real work in the chain. U: cannot be told.

Use every mark where it belongs. If you find yourself giving the same row of marks again and again, read the rows more slowly.

## Output
Write the JSON file named in your task: {"R0001": ["U","N","N","P","N","N","P",""], ...}: the seven marks in order, then a reason. The reason is empty unless there is an F; then name the test and say why in at most 15 words, for example "4: conservation holds for any a0". Rows that say "Test 1 is set" get "F" as first mark. Every row of your sheet exactly once.
Read only your sheet and this brief. Do not open other files of the repository, do not search it, do not look at its history: some rows have known answers, and the check is worthless if you have seen them. Work by reading, not by a script that guesses from words. Commit nothing.
