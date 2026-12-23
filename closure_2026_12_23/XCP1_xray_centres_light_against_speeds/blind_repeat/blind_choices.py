"""XCP1 blind repeat, AFTER the sky was read: how far do my own free choices, which the frozen page leaves open, move ln S'?  Changes neither number nor word."""
import blind_xcp1 as B
from blind_xcp1 import *
rg = rings_of(.2, 1.5)
tw = [Twins(n) for n in ("um", "tng")]


def go(name, tau=None):
    S, _ = sky_stack(BASE)
    q, e, _ = jack(S, rg, reduced=True, tau=tau)
    z0 = [t.zero(BASE, jk=False, tau=tau)[0]["lnS"] for t in tw]
    P(f"{name:58s} S0 {np.exp(z0[0]):.3f} {np.exp(z0[1]):.3f}  ln S' {q['lnS'] - np.mean(z0):+.3f} +- {e['lnS']:.3f}; {time.time() - T0:.0f} s")


go("as read")
go("width of the mixture held at .25", tau=.25)
b0 = light()["b"].copy()
light()["b"] = np.where(b0 > .3, 1., 0.)
go("light rings by W alone, not by sources present")
light()["b"] = b0
w0 = B.weights
B.weights = lambda n, L, ok: np.where(ok, 1., 0.)
go("every cluster the same weight")
B.weights = lambda n, L, ok: np.where(ok, 1 / (L + 3 / np.maximum(n, 1) + .7 ** 2), 0.)
go("softer weights, .70 in place of .35")
B.weights = w0
