#!/usr/bin/env python3
"""After control 2 missed its line beyond 1.1 Mpc: what the program's distance steps give for lenses thrown down evenly, worked out without any lens. Exact arithmetic gives zero; the steps leave a small remainder
that alternates from ring to ring, up to 0.1 Msun/pc^2, because the whole column of matter is behind it. It is taken off everywhere. -> b3_kernel_zero.out, cache/zero.npy (5 surroundings as in b3_env.c, 28 rings)"""
from b3_made import *; import b3_box as X
P = Out("b3_kernel_zero"); B = np.load(os.path.join(W, "box.npz")); hm = B["hm"]; hb = np.clip(np.round((np.log10(hm) - X.LGM[0]) / .15), 0, len(X.LGM) - 1).astype(int); z = np.zeros((5, NR))
n = np.bincount(hb, weights=hm / 10 ** X.LGM[hb], minlength=len(X.LGM)) / (250 / HB * AB) ** 2 * 2 * X.ZW / 250; e = np.exp(X.LD0 + X.DLD * np.arange(X.ND + 1)); e[-1] = min(e[-1], 9.4); e[0] = 0; a = np.pi * np.diff(e ** 2); hv = np.arange(len(n)) >= X.NLIGHT
for cf, rows in ((1., ((0, hv), (2, ~hv))), (.8, ((3, hv),)), (1.2, ((4, hv),))):
    K = X.kernels(cf).astype(float)
    for k, u in rows: z[k] = np.einsum("m,d,mdr->r", n * u, a, K)
np.save(os.path.join(W, "zero.npy"), z); P("ring radii ", fm(RG[5:], 3)); P("heavy halos", fm(z[0, 5:], 3)); P("light halos (each counted once)", fm(z[2, 5:], 3)); P.save()
