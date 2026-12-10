"""WEB1: the gate's own G11a harness, loaded read-only as EFG1 loads it (FBR1 AMENDMENT A2 = KRR1 + rule 6's layout,
a1 line patched, counted-once fix). EFG1's `efg1.py` is executed up to its model-patch block, in its own namespace and
with its own path, so its controls print nothing here. Adopts nothing."""
import contextlib, io, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
EFG = os.path.join(REPO, "closure_2026_12_08", "EFG1_external_field_on_g11a", "efg1.py")


def load():
    src = open(EFG).read(); cut = src.index("# ---------------- the EFE state and the patched models")
    H = {"__file__": EFG, "__name__": "efg1_prefix"}
    _a = sys.argv; sys.argv = [EFG]
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src[:cut], EFG, "exec"), H)
    sys.argv = _a
    if not H["NS"]["KA_OK"]: raise SystemExit("KRR1 known answers failed")
    return H
