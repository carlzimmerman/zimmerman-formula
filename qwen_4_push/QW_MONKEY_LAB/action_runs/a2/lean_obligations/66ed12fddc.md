# Lean obligation 66ed12fddc (for the proof monkeys; nothing here is proved)

Lagrangian F(z, q) = (-2*sqrt(z)*sqrt(1/3 + exp(-q)) + z*(1/3 + exp(-q)) + 2*log(sqrt(z)*sqrt(1/3 + exp(-q)) + 1))/(1/3 + exp(-q))
mu = dF/dz = (1/3 + exp(-q) - sqrt(1/3 + exp(-q))/sqrt(z) + sqrt(1/3 + exp(-q))/(sqrt(z)*(sqrt(z)*sqrt(1/3 + exp(-q)) + 1)))/(1/3 + exp(-q))

Statements to prove in Lean (Mathlib, no sorry, standard axioms only):
1. `HasDerivAt (fun z => F z q) (mu z q) z` for z > 0, q >= 1 (the field law is the action's equation).
2. `0 < mu z q` for z > 0, q >= 1 (no ghost).
3. `0 < mu z q + 2 * z * deriv (fun z => mu z q) z` (ellipticity; unique x for each y).
4. `Tendsto (fun z => mu z q) atTop (nhds 1)` (Newton limit, G not rescaled).
5. a failing twin: the same statements with the sign of the q term flipped must fail one of 2-4.

Numbers at freeze: {"target": "G13a", "sealed": {"canonical": 1.8170626039205466, "alt": 1.8232959839460903}, "law": {"canonical": 3.0878745300341963, "alt": 2.4414545339212026}, "fam": {"canonical": 0.9939257528976746, "alt": 0.7824121853868082}}
