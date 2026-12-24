"""JLY1, question 2 (FROZEN_CRITERIA.md): gates G12 and G16 with the jelly's field in the place of the calm fluid's, through CRD1's own programs (read-only; only paths, the field files and the two known answers that belong to the fluid are changed).
  python3 -W ignore -B jly1_card.py [1 | stiff]  -> jly1_card_milky[_stiff].out / .json, jly1_card[_stiff].out / .json
Information only; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, contextlib, io; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from jly1_lib import *; REPO = os.path.abspath(os.path.join(HERE, "..", "..")); MODE = sys.argv[1] if len(sys.argv) > 1 else "1"; AL, TAG = (1., "") if MODE == "1" else (STIFF, "_stiff")
C1 = os.path.join(REPO, "closure_2026_12_24", "CRD1_card_of_the_calm_charge_form"); OLD = os.path.join(REPO, "_external_data", "crd1"); NEW = os.path.join(REPO, "_external_data", "jly1", "card" + TAG); os.makedirs(NEW, exist_ok=True)
fs = open(os.path.join(C1, "crd1_field.py")).read().split("if __name__")[0]; NF = {"__name__": "f", "__file__": os.path.join(C1, "crd1_field.py")}; sys.argv = ["x", "x"]; exec(compile(fs, "crd1_field", "exec"), NF); FB, FT, ROWS, WT = NF["FB"], NF["FT"], NF["ROWS"], NF["WT"]
def make(a):
    foot, m, eps = a; h = m.replace("/", "h"); n = np.load(os.path.join(OLD, "field_newton_%s_0.npz" % h)); o = np.load(os.path.join(OLD, "field_%s_%s_%g.npz" % (foot, h, eps))); R, z = n["R"], n["z"]; r = shells(); J = Jelly(r, orders(NF["density"](m), r, 60), FB.A0_SI[foot] / FB.ACC, eps).solve(AL, keep=True); a_, b_ = J.cold(R[:, None], z[None, :])
    np.savez(os.path.join(NEW, "field_%s_%s_%g.npz" % (foot, h, eps)), R=R, z=z, gR=n["gR"] - a_, gz=n["gz"] - b_, cold=J.density(R[:, None], z[None, :]), ordinary=o["ordinary"], vol=o["vol"], it=0, change=0., Mtot=o["Mtot"]); return a
if __name__ == "__main__":
    from multiprocessing import get_context
    for m in (*ROWS, *WT): p = "field_newton_%s_0.npz" % m.replace("/", "h"); q = os.path.join(NEW, p); os.path.lexists(q) or os.symlink(os.path.join(OLD, p), q)
    for f in FT:
        for e in (.003, 0.): p = "field_%s_ball_%g.npz" % (f, e); q = os.path.join(NEW, p); os.path.lexists(q) or os.symlink(os.path.join(OLD, p), q)
    with get_context("fork").Pool(10) as p: list(p.imap_unordered(make, [(f, m, e) for f in FT for m in (*ROWS, *WT) for e in (.003, 0.)]))
    s = open(os.path.join(C1, "crd1_milky.py")).read(); cut = '.split("if __name__")[0])'; assert s.count(cut) == 1; s = s.replace(cut, cut + "; OUT = %r; HERE = %r" % (NEW, HERE)); no = '(lambda n, ok, t="": None)('
    for k in ('check("1 PSR1', 'check("1b PSR1'): assert s.count(k) == 1; s = s.replace(k, no + k[6:])
    s = s.replace("crd1_milky.json", "jly1_card_milky%s.json" % TAG).replace("crd1_milky.out", "jly1_card_milky%s.out" % TAG).replace("calm-charge form", "calm charge that holds its shape"); print("---- the Milky Way and the pulsars, stiffness", "without limit" if TAG else "1", flush=True)
    try: exec(compile(s, "milky", "exec"), {"__name__": "m", "__file__": os.path.join(C1, "crd1_milky.py")})
    except SystemExit: pass
    s = open(os.path.join(C1, "crd1_card.py")).read(); print("---- the card", flush=True)
    for a, b in (('HERE = os.path.dirname(os.path.abspath(__file__))', "HERE = %r" % HERE), ('W = os.path.join(B, "card" + tag)', 'W = os.path.join(%r, "card")' % NEW), ("_external_data/crd1/pulsars_%s/", os.path.relpath(NEW, REPO) + "/pulsars_%s/"), ("crd1_milky.json", "jly1_card_milky%s.json" % TAG)): assert s.count(a) >= 1, a; s = s.replace(a, b, 1) if a[:4] == 'HERE' else s.replace(a, b)
    s = s.replace('"crd1_card%s', '"jly1_card' + TAG + '%s').replace('G16="FAILS"', 'G16="see the errors"').replace("calm-charge form", "calm charge that holds its shape"); sys.argv = ["crd1_card.py", "calm"]
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s, "card", "exec"), {"__name__": "c", "__file__": os.path.join(C1, "crd1_card.py")})
