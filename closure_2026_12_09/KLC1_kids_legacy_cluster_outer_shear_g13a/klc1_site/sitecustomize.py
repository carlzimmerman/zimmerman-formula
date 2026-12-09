"""KLC1: in every Python process started with this folder on PYTHONPATH, open() of the paths named in KLC1_REDIRECT
(json {real path: replacement}) is redirected. Used only by klc1_lcdm.py so that LFX1's harness worker reads the Legacy set."""
import os, json, builtins, io
_RD = json.loads(os.environ.get("KLC1_REDIRECT", "{}") or "{}")
if _RD:
    _o = builtins.open
    def _op(f, *a, **k):
        if isinstance(f, (str, bytes, os.PathLike)):
            p = os.path.abspath(os.fsdecode(f))
            if p in _RD:
                f = _RD[p]
                if os.environ.get("KLC1_HITLOG"):
                    with _o(os.environ["KLC1_HITLOG"], "a") as h: h.write(p + "\n")
        return _o(f, *a, **k)
    builtins.open = _op; io.open = _op
