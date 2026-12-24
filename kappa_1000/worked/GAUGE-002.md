# GAUGE-002, Stress-tensor flow makes push and vacuum together: FREE

The simple flows cannot make the law, and a flow made to fit the law fits it for every vacuum energy, so nothing is fixed.

**The idea.** Start from a free field, like the electric field in empty space. Let its energy change step by step, each step decided by the field's own stresses. Born and Infeld's well-known energy arises this way. If the calm push arose so, a starting vacuum energy would be dressed together with it, and one number would tie the two.

**The chain.** Energy density w + v in units a0^2/(4 pi G), with w(x) = -ln(1 - x) - x the law's push energy, x = 4 pi G |P|/a0 the flux, v the vacuum energy. The sideways pressure is x w' - w - v. The length of the flow is one over a0^2/(4 pi G), so the step is -(w + v - x w'/2), and it must be a function of the energy density and the sideways pressure alone.

**What came out** ([program](GAUGE-002.py), [output](GAUGE-002.out)).
1. *The natural flows*, quadratic in the stresses, were matched order by order in the flux. No choice of their three numbers works, with a vacuum energy or without. The method finds Born-Infeld at once when asked for it, so the failure is the law's: its energy has a term in the third power of the flux, which such flows never make from a free field.
2. *Any other function* of the stresses may be allowed. Then for each vacuum energy, large or small, there is a function that gives the law exactly. The vacuum energy is what one puts in.

**What carries the row:** a reason for one particular function of the stresses that is not a quadratic. Without it nothing is said about kappa.
