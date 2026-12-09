"""KLC1 worker shim: redirects open() of named files (KLC1_REDIRECT, json {real path: replacement}) and optionally logs every
opened path (KLC1_TRACE), then runs the target script as __main__. Nothing else changes."""
import sys, os, builtins, io, runpy, json
RD = json.loads(os.environ.get("KLC1_REDIRECT", "{}")); TR = os.environ.get("KLC1_TRACE"); LOG = open(TR, "a") if TR else None
_o = builtins.open; HIT = {}
def op(f, *a, **k):
    if isinstance(f, (str, bytes, os.PathLike)):
        p = os.path.abspath(os.fsdecode(f))
        if p in RD: HIT[p] = HIT.get(p, 0) + 1; f = RD[p]
        if LOG: LOG.write(p + "\t" + str(a[0] if a else k.get("mode", "r")) + "\n"); LOG.flush()
    return _o(f, *a, **k)
builtins.open = op; io.open = op
import atexit
if os.environ.get("KLC1_HITS"): atexit.register(lambda: json.dump(HIT, _o(os.environ["KLC1_HITS"], "w")))
tgt = sys.argv[1]; sys.argv = sys.argv[1:]
runpy.run_path(tgt, run_name="__main__")
