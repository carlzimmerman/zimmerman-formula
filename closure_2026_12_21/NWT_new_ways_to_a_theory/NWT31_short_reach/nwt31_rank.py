#!/usr/bin/env python3
"""NWT31: ranks scan cells by the frozen order on six rows (Milky Way added here; G13a by nwt31_g13a.py on the short list). """
import heapq
from nwt31_mw import *
from nwt31_scan import VAR
LI1 = float(CH.isf(0.01, 15)); NAMES = ("G10a", "G11a", "Li", "X-COP", "groups", "MW")
def verdict(o, mw, hot="H", stack="krr"):
    """failed rows with their excess; o = scan's 12 numbers"""
    x, g, g1, ok = (o[4], o[5], o[6], o[7]) if hot == "H" else (o[8], o[9], o[10], o[11]); F = {}
    if o[0] > .0660: F["G10a"] = o[0] / .0660 - 1
    k, L = (o[1], 73.68) if stack == "krr" else (o[2], 68.71)
    if k > L: F["G11a"] = k / L - 1
    if o[3] > LI1: F["Li"] = o[3] / LI1 - 1
    if abs(x) > .05: F["X-COP"] = abs(x) / .05 - 1
    if not ok: F["groups"] = max(abs(g), abs(g1)) / .10 - 1
    if mw is not None and mw["word"] == "FAILS": F["MW"] = max(abs(mw["monari"]), abs(mw["dillamore"])) / 3 - 1
    return F
def S_of(c, v): return dict(arm=c[0], ruler=c[1], val=c[2], s=c[3], cf=c[4], **VAR[v])
_MC = {}
def mw_of(c, v, f):
    k = (f, v)
    if k not in _MC: fn = os.path.join(CACHE, f"mw_{f}_{v}.json"); _MC[k] = json.load(open(fn)) if os.path.exists(fn) else {}
    q = ":".join(f"{x:g}" if isinstance(x, (int, float)) else x for x in c[:5])
    if q not in _MC[k]: _MC[k][q] = json.loads(json.dumps(grade(S_of(c, v), f), default=float))
    return _MC[k][q]
def save():
    for (f, v), d in _MC.items(): json.dump(d, open(os.path.join(CACHE, f"mw_{f}_{v}.json"), "w"))
def load(f, v):
    fn = os.path.join(CACHE, f"ref_{f}_{v}.json"); return json.load(open(os.path.join(CACHE, f"scan_{f}_{v}.json"))) + (json.load(open(fn)) if os.path.exists(fn) else [])
def ranked(cells, v, f, hot="H", stack="krr", key=lambda F: (len(F), sum(F.values()))):
    """cells in exact order of key(failed rows with the Milky Way in); the Milky Way (0.3 s a cell) is graded only when a cell comes to the top: it can only add to the key"""
    H = [(key(verdict(c[5:], None, hot, stack)), i, None) for i, c in enumerate(cells)]; heapq.heapify(H)
    while H:
        k, i, m = heapq.heappop(H)
        if m is None: m = mw_of(cells[i], v, f); heapq.heappush(H, (key(verdict(cells[i][5:], m, hot, stack)), i, m)); continue
        yield cells[i], m, verdict(cells[i][5:], m, hot, stack)
