"""Another check: differences of parallax over their stated errors, width of the middle, allowing for the cut."""
from base2 import *
from scipy.stats import norm
g = np.linspace(.7, 2.2, 1501)


def width(x, c=1.5):
    x = np.abs(x)
    x = x[x < c]
    y = -np.log(g) - np.mean(x ** 2) / 2 / g ** 2 - np.log(2 * norm.cdf(c / g) - 1)
    b = g[np.argmax(y)]
    h = -(np.interp(b + .02, g, y) + np.interp(b - .02, g, y) - 2 * y.max()) / .0004 * len(x)
    return '%.2f +- %.2f' % (b ** 2, 2 * b / np.sqrt(h))


for L in LISTS:
    P = load(L)
    P = cut(P, P['strong'])
    z = (P['parallax1'] - P['parallax2']) / np.hypot(P['parallax_error1'], P['parallax_error2'])
    red = np.nanmax(np.stack([P['bp_rp1'], P['bp_rp2']]), 0) > 2.3
    rm = np.maximum(P['ruwe1'], P['ruwe2'])
    G = np.maximum(P['phot_g_mean_mag1'], P['phot_g_mean_mag2'])
    t, s = P['theta'], P['s']
    print(L, 'mean of clipped difference/error', round(np.mean(np.clip(z, -2, 2)), 3), ' all, below 1.5:', width(z), ' all, below 1:', width(z, 1.), ' all, below 2.5:', width(z, 2.5))
    for n, m in (('not red', ~red), ('red', red), ('RUWE < 1.05', rm < 1.05), ('RUWE > 1.05', rm >= 1.05), ('G < 17.5', G < 17.5), ('G > 17.5', G >= 17.5),
                 ('ratio < .1', s < .1), ('ratio > .1', s >= .1), ('sky < 3', t < 3), ('sky 3 to 5', (t >= 3) & (t < 5)), ('sky > 5', t >= 5)):
        if m.sum() > 500:
            print('    %-12s %5d  k2 %s' % (n, m.sum(), width(z[m])))
