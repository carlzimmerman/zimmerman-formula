# Brief for the writers of kappa_1000

**The number.** Galaxies show one acceleration scale a0. In this project a0 = kappa c sqrt(G rho_DE), rho_DE = mass density of dark energy, kappa a pure number near 1/2 that is only fitted. In other clothes: a0 = kappa sqrt(3/(8 pi)) c H_L (H_L = expansion rate from dark energy alone); a0 = kappa c^2 sqrt(Lambda/(8 pi)); rho_DE c^2 = a0^2/(kappa^2 G).

**The law it sits in.** Round ordinary matter with Newtonian pull g_N the true pull g obeys g_N = g^2/(a0 + g). The adopted reading: a cold charge ("cold dark energy", a field, never a particle), 5.41 parts to one of ordinary matter, pushes itself apart while calm; the push has energy W(|P|), dW/d|P| = a0 E, E/(1 + E) = 4 pi G |P|/a0. At rest its push balances gravity and the law follows. Below 0.074 a0 the push lets go. Nothing explains why the push's size a0 and the energy of empty space rho_DE are tied, nor the number.

**Your job.** Think of NEW first principles that could fix kappa. Not variations of old ones: `RECORD_SHORT.txt` lists every earlier attempt; read it all first, once.

**What is used up** (do not bring these back): horizon temperature or Unruh heat read as c H/(2 pi); counting horizon entropy or bits; Casimir or zero-point sums cut off somewhere; Verlinde's elastic space (c H/6); matching a black hole to de Sitter; "a0 is c H times a simple number"; averaging the horizon's noise over time c/g (takes longer than the universe is old); free function chosen so that 1/2 comes out; picking 32 pi or 16 pi as special; Gauss-Bonnet numbers; plain cosmic coincidence; observers picking the value.

**What a good idea has**
- A premise from outside the action that names the push (or a0) AND the vacuum energy AND says why they are one thing. Adding a constant to the vacuum energy must not leave it untouched: say what forbids that, if you can.
- Something local and fast, or a boundary condition, or a consistency demand (no ghosts, causality, stability, unitarity, convexity, no shocks), or an optimum with a real reason to be reached.
- A pure number that comes out of a calculation: an eigenvalue, a critical point, an optimum, a universal ratio, a topological number tied to a physical normalisation, a bifurcation, a fixed point, a geometric constant.
- Honest free ends.

**Be bold about where the principle comes from and strict about the chain.** Take real theorems and real physics (name them) and say how they would act here. Range widely within your fields; each idea must rest on a different principle or effect. Two ideas that share a premise and differ only in a number, a dimension, a shape or a kind of statistics are ONE idea: write it once.

**Format.** One JSON object per line, UTF-8, plain ASCII maths, no line breaks inside:
{"t": "title, at most 9 words", "p": "premise: one sentence", "c": "chain: 2 to 4 short steps from premise to a0 and rho_DE", "x": "formula or empty", "todo": "if x is empty: the exact calculation that would give the number", "hand": "what is still chosen by hand, or nothing", "kill": "quickest test or argument that would kill it", "near": "nearest row of the record (K... or I...) or none"}

- **x** is Python with pi, sqrt, log, exp, sin, cos, tan, gamma, zeta, and one of these round the outside: `cH(q)` if your chain ends in a0 = q c H_L; `Lam(q)` if a0 = q c^2 sqrt(Lambda); `En(q)` if rho_DE c^2 = q a0^2/G; `K(q)` if it gives kappa itself. Example: `En(1/(8*pi))`.
- Write x ONLY if your chain truly ends in that number. **Never work out or mention the value of kappa it gives, never adjust a chain because of the value, never write that something is close to 1/2.** Most honest ideas leave x empty and say what must be computed; that is fine and wanted. Never invent a number to fill x.
- 60 to 130 words per idea in all. Plain words. No praise, no "could potentially".
- Say "cold dark energy" or "the cold charge", never "dark matter particle". No names of people working on this project, no file paths, no chat words.
