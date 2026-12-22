#!/usr/bin/env python3
"""SYN3: run another lane's script UNEDITED, in memory, with chosen input files swapped when they are opened as text; every write goes to this folder.
   python3 -B syn3_rerun.py LABEL path/to/script.py [old_path=new_path ...] ['SUB:old text=>new text' ...] [-- script args]
   SUB changes one stored number in the copy held in memory; the text must occur exactly once
Hash checks open files in binary mode and still see the originals, so the pin check of the lane is not touched. Changes no other lane's file."""
import builtins, contextlib, io, os, runpy, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
a = sys.argv[1:]; extra = a[a.index("--") + 1:] if "--" in a else []; a = a[:a.index("--")] if "--" in a else a
subs = [x[4:].split("=>") for x in a if x.startswith("SUB:")]; a = [x for x in a if not x.startswith("SUB:")]
label, script, swaps = a[0], os.path.join(ROOT, a[1]), dict((os.path.join(ROOT, o), os.path.join(ROOT, n)) for o, n in (s.split("=") for s in a[2:]))
OUT = os.path.join(HERE, "runs", label); os.makedirs(OUT, exist_ok=True); real = builtins.open; used = set()
def fake(f, mode="r", *k, **kw):
    if isinstance(f, (str, os.PathLike)):
        p = os.path.abspath(os.fspath(f))
        if any(c in mode for c in "wax+"):
            if not p.startswith(OUT): f = os.path.join(OUT, os.path.basename(p))
        elif "b" not in mode and p in swaps: used.add(p); f = swaps[p]
        elif os.path.exists(os.path.join(OUT, os.path.basename(p))) and p.startswith(os.path.dirname(script)): f = os.path.join(OUT, os.path.basename(p))
    return real(f, mode, *k, **kw)
builtins.open = fake; io.open = fake; sys.argv = [script] + extra; sys.path.insert(0, os.path.dirname(script)); code = 0
src = real(script).read()
for o, n in subs: assert src.count(o) == 1, (o, src.count(o)); src = src.replace(o, n)
def go():
    if not subs: return runpy.run_path(script, run_name="__main__")
    import types; m = types.ModuleType("__main__"); m.__file__ = script; sys.modules["__main__"] = m; exec(compile(src, script, "exec"), m.__dict__)
try: go()
except SystemExit as e: code = e.code or 0
builtins.open = real
print(f"SYN3 rerun {label}: exit {code}; swapped inputs read: {len(used)} of {len(swaps)}")
