"""Step 8b: several mild changes at once for the slow hosts: does q reach 1?"""
import numpy as np, core as c, real
P, D = real.load(); r95 = P['h5_pred'] > .95
for f in c.A0:
    for nm, k in (('gas 0.3 slow + two-body', dict(gas_slow=.3, twobody=True)), ('same + red > 0.95', dict(gas_slow=.3, twobody=True, hostcut=r95)), ('same + lone by 0.7 dex', dict(tag='7', gas_slow=.3, twobody=True, hostcut=P['h7_pred'] > .95)), ('W 2.1 + gas 0.3 slow + two-body', dict(one=2.1, gas_slow=.3, twobody=True))): print(real.line(nm, real.run(P, D, f, nd=30, seed=77, middle=False, **k)), flush=True)
