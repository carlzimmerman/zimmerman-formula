"""Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

LCC30: compile everything from source with the Lean toolchain and the built Mathlib of fable_independent_2026/lean_2026
(nothing is downloaded, nothing is written there), see what every theorem rests on, and offer altered copies that must be refused.

    nice -n 10 python3 -B build.py > build.out                     everything, in a new empty folder (half an hour)
    python3 -B build.py --folder F --earlier                       only the files of earlier lanes, into F
    python3 -B build.py --folder F > build.out                     the rest. F is empty, or this program filled it: a file of an
        earlier lane is then kept only if its source, the toolchain, all it imports and the compiled file itself are the same by
        sha256. The files of LCC30 are compiled anew each time.

It passes only if: every file compiles; those of LCC30 without a word from Lean and without a shortcut; every theorem and every
hidden constant of LCC30 rests on Lean's three standard axioms alone; the frozen pages are the stamped ones; three spoiled copies are
caught, each by the guard meant for it; each statement put into its proof in full, unaltered, is accepted; and each altered copy is
refused, with Lean's first complaint in the theorem that was altered (altered.json). At most two Lean processes at a time (--jobs 1 for one).

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import hashlib, json, os, re, subprocess, sys, tempfile, threading, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
KIT = ROOT / "fable_independent_2026" / "lean_2026"
LINE = "Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
STANDARD = {"propext", "Classical.choice", "Quot.sound"}
SHORTCUTS = r"\b(sorry|admit|native_decide|implemented_by|unsafe|opaque|maxHeartbeats|debug\.skipKernelTC)\b|^\s*(?:private\s+|protected\s+)?axiom\b"
arg = sys.argv[1:]
JOBS = int(arg[arg.index("--jobs") + 1]) if "--jobs" in arg else 2
START = time.time()


def say(*a): print(*a, flush=True)
def sha(b): return hashlib.sha256(b).hexdigest()
def now(): return time.strftime("%Y-%m-%d %H:%M:%S %Z")


every = {f.stem: f for pat in ("closure_2026_12_24/LCC[1-5]_*", "closure_2026_12_25/LCC[89]_*", "closure_2026_12_26/LCC1[01]_*") for d in sorted(ROOT.glob(pat)) for f in sorted(d.glob("LCC*.lean"))}
OWN = [f.stem for f in sorted(HERE.glob("LCC30_*.lean"))]
every.update({n: HERE / (n + ".lean") for n in OWN})
def needs(text): return [i for i in re.findall(r"^import (\S+)", text, re.M) if i in every]
order = []
def take(n):
    if n not in order:
        for i in needs(every[n].read_text()): take(i)
        if n not in order: order.append(n)
for n in OWN: take(n)
earlier = [n for n in order if n not in OWN]
own = [n for n in order if n in OWN]

exe = subprocess.run(["elan", "which", "lean"], cwd=KIT, capture_output=True, text=True, check=True).stdout.strip()
tool = (KIT / "lean-toolchain").read_text().strip()
libs = sorted(str(p) for p in KIT.glob(".lake/packages/*/.lake/build/lib/lean"))


def lean(path, out, folders):
    """Compile one file; exit code and all that Lean says."""
    env = {**os.environ, "LEAN_PATH": ":".join([str(f) for f in folders] + libs), "LEAN_NUM_THREADS": "2"}
    cmd = ["nice", "-n", "10", exe, "-R", str(Path(path).parent)] + (["-o", str(out)] if out else []) + [str(path)]
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    return r.returncode, r.stdout.replace(str(Path(path).parent) + "/", "")


def run_all(names, out, folders, source, after=lambda n, rc, text, sec: None, have=()):
    """Compile files, each as soon as those it imports are there; {name: (code, text)}."""
    done, running, lock = {n: (0, "") for n in have}, set(), threading.Condition()
    def work():
        while True:
            with lock:
                while True:
                    todo = [n for n in names if n not in done and n not in running]
                    if not todo: return
                    dead = [n for n in todo if any(done.get(i, (0,))[0] != 0 for i in needs(source[n].read_text()))]
                    if dead:
                        for n in dead: done[n] = (-1, "not tried: an import failed")
                        lock.notify_all(); continue
                    ready = [n for n in todo if all(i in done or i not in names for i in needs(source[n].read_text()))]
                    if ready: n = ready[0]; running.add(n); break
                    lock.wait()
            t = time.time(); rc, text = lean(source[n], out / (n + ".olean"), folders)
            with lock: running.discard(n); done[n] = (rc, text); after(n, rc, text, time.time() - t); lock.notify_all()
    crew = [threading.Thread(target=work) for _ in range(JOBS)]
    [t.start() for t in crew]; [t.join() for t in crew]
    return done


# ---- 1. the files of earlier lanes
base = Path(arg[arg.index("--folder") + 1]).resolve() if "--folder" in arg else Path(tempfile.mkdtemp(prefix="build_", dir=str((ROOT / "_external_data/lcc30")))) / "compiled"
base.mkdir(parents=True, exist_ok=True)
REC = base / "record.json"
if any(base.iterdir()) and not REC.exists(): say("REFUSED: the folder is not empty and was not filled by this program"); sys.exit(1)
record = json.loads(REC.read_text()) if REC.exists() else {}
keys = {}
def key(n):
    if n not in keys: keys[n] = sha((tool + "\n" + sha(every[n].read_bytes()) + "\n" + "\n".join(i + " " + key(i) for i in needs(every[n].read_text()))).encode())
    return keys[n]
def kept(n): return n in record and record[n]["key"] == key(n) and (base / (n + ".olean")).exists() and sha((base / (n + ".olean")).read_bytes()) == record[n]["compiled"]
have = []
for n in earlier:
    if kept(n) and all(i in have for i in needs(every[n].read_text())): have.append(n)
def write(n, rc, text, sec):
    if rc == 0:
        record[n] = {"key": key(n), "source": sha(every[n].read_bytes()), "compiled": sha((base / (n + ".olean")).read_bytes()), "at": now(), "seconds": round(sec), "sorry": text.count("sorry")}
        REC.write_text(json.dumps(record, indent=1))
say(LINE); say(); say("LCC30 build,", now(), "|", tool); say()
if have: say(f"{len(have)} of the {len(earlier)} files of earlier lanes were compiled by this program before, from the same source (sha256), {min(record[n]['at'] for n in have)} to {max(record[n]['at'] for n in have)}, into a folder that was empty")
res = run_all(earlier, base, [base], every, write, have)
ok = True
for n in earlier:
    good = res[n][0] == 0 and record.get(n, {}).get("sorry", 1) == 0; ok &= good
    if not good: say(f"{n}: exit {res[n][0]} NOT OK"); say(res[n][1][:800])
say(f"files of earlier lanes that LCC30 rests on (LCC1 to LCC4, LCC8 to LCC11): {len(earlier)}, all compiled from source, none with a hole: {'yes' if ok else 'NO'}")
if "--earlier" in arg: say(now()); sys.exit(0 if ok else 1)
if not ok: say("REJECTED"); sys.exit(1)

# ---- 2. the files of LCC30
def code(text): return re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", text, flags=re.S))
new = Path(tempfile.mkdtemp(prefix="own_", dir=str(base.parent)))
say(); say("LCC30, each file anew:")
res = run_all(own, new, [new, base], every)
total = 0
for n in own:
    text = every[n].read_text(); c = code(text)
    thms, short = len(re.findall(r"^(?:theorem|lemma) ", c, flags=re.M)), len(re.findall(SHORTCUTS, c, flags=re.M)); total += thms
    good = res[n][0] == 0 and not res[n][1].strip() and not short; ok &= good
    say(f"  {n:<24} theorems and lemmas {thms:3d} | exit {res[n][0]}, errors {len(re.findall(r': error', res[n][1]))}, warnings {len(re.findall(r': warning', res[n][1]))}, shortcuts {short} | {'ok' if good else 'NOT OK'}")
    if not good: say(res[n][1][:1500])

AUDIT = """import LCC30_Main
import Lean
open Lean Elab Command
%s
run_cmd do
  let env ← getEnv
  let std : List Name := [``propext, ``Classical.choice, ``Quot.sound]
  let mut n : Nat := 0
  let mut bad : List Name := []
  for m in ([%s] : List Name) do
    if let some i := env.getModuleIdx? m then
      for c in env.header.moduleData[i.toNat]!.constNames do
        n := n + 1
        if let some (.axiomInfo _) := env.find? c then bad := c :: bad
        if (← liftCoreM (collectAxioms c)).any (fun a => !std.contains a) then bad := c :: bad
    else bad := m :: bad
  logInfo m!"ALL CONSTANTS {n} BAD {bad.length} {bad}"
"""
def audit(folder, folders, last, modules, names):
    p = folder / "Audit.lean"; p.write_text(AUDIT.replace("LCC30_Main", last) % ("\n".join("#print axioms LCC30." + t for t in names), ", ".join("`" + m for m in modules)))
    flat = re.sub(r"\s+", " ", lean(p, None, folders)[1])
    seen = {k: {a.strip() for a in v.split(",")} for k, v in re.findall(r"'LCC30\.(\S+)' depends on axioms: \[([^\]]*)\]", flat)}
    seen.update({k: set() for k in re.findall(r"'LCC30\.(\S+)' does not depend on any axioms", flat)})
    m = re.search(r"ALL CONSTANTS (\d+) BAD (\d+)", flat)
    return seen, int(m.group(1)) if m else 0, int(m.group(2)) if m else -1
MAIN = [t for n in own for t in re.findall(r"^theorem (\S+)", code(every[n].read_text()), flags=re.M)]
say()
if ok:
    seen, n_all, n_bad = audit(new, [new, base], "LCC30_Main", own, MAIN)
    say(f"theorems and lemmas written: {total}; all constants of LCC30, hidden ones too: {n_all}, resting on any other axiom than the three: {n_bad}")
    say("main theorems and the axioms they rest on:")
    for t in MAIN: say(f"  {t:<18} {', '.join(sorted(seen.get(t, {'MISSING'})))}")
    ok &= n_bad == 0 and n_all > total and set(seen) == set(MAIN) and all(a <= STANDARD for a in seen.values())
say("frozen targets: T1 T2 T3 T4 T4w T5a T5b T5c T5d T5e, all proved; altered statements F1 to F9, all proved false; written later (DEPARTURES.md): T4s, T4l, both proved" if ok else "NOT OK")

# ---- 3. the pages
say(); stamp = (HERE / "FREEZE_STAMP.txt").read_text()
for h, f in re.findall(r"^([0-9a-f]{64})\s+(\S+)", (HERE / "DEPARTURES.md").read_text(), flags=re.M):
    same = sha((HERE / f).read_bytes()) == h; ok &= same; say(f"written later, before its proof: {f} {'as stamped' if same else 'CHANGED'}")
for h, f in re.findall(r"^([0-9a-f]{64})\s+(\S+)", stamp, flags=re.M):
    same = sha((HERE / f).read_bytes()) == h; ok &= same; say(f"frozen: {f:<32} {'as stamped' if same else 'CHANGED'}")
for p in sorted(HERE.glob("*.md")):
    l = [x for x in p.read_text().splitlines() if x.strip()]; good = l[0].strip() == LINE and l[-1].strip() == LINE; ok &= good
    say(f"page: {p.name:<34} first and last line {'ok' if good else 'NOT OK'}")
home = re.compile("/Us" + "ers/|/ho" + "me/|[A-Za-z0-9._-]+@[A-Za-z0-9-]+\\.[a-z]{2,}")
dirty = [p.name for p in sorted(HERE.iterdir()) if p.is_file() and home.search(p.read_text(errors="replace"))]; ok &= not dirty
say("home paths or e-mail addresses in the folder:", dirty or "none")

# ---- 4. spoiled copies, each to be caught by its own guard
say(); say("spoiled copies:")
tools = every["LCC30_Tools"].read_text(); assert tools.count("\nend LCC30") == 1
spoiled = [("a hole", tools.replace("\nend LCC30", "\ntheorem a_hole (x : Pt) : root flat x = 1 := by sorry\nend LCC30"), "hole"),
           ("an axiom of its own", tools.replace("\nend LCC30", "\naxiom handy (x : Pt) : root flat x = 2\ntheorem from_handy (x : Pt) : root flat x = 2 := handy x\nend LCC30"), "axiom"),
           ("a false number", tools.replace("lemma flat_root (x : Pt) : root flat x = 1", "lemma flat_root (x : Pt) : root flat x = 2"), "number")]
for i, (what, t, guard) in enumerate(spoiled):
    assert t != tools; d = new / f"spoiled{i}"; d.mkdir(); p = d / "LCC30_Spoiled.lean"; p.write_text(t)
    rc, text = lean(p, d / "LCC30_Spoiled.olean", [d, new, base]); bad = None
    if rc == 0: bad = audit(d, [d, new, base], "LCC30_Spoiled", ["LCC30_Spoiled"], [])[2]
    caught = {"hole": rc == 0 and "sorry" in text and bad >= 1, "axiom": rc == 0 and bad >= 2 and bool(re.search(SHORTCUTS, code(t), flags=re.M)), "number": rc != 0}[guard]
    ok &= caught; say(f"  {what:<22} {'caught' if caught else 'NOT CAUGHT'} (Lean: exit {rc}" + (f", constants on other axioms {bad})" if bad is not None else ")"))

# ---- 5. altered copies
frozen = {n: every[n].read_text() for n in own if n.startswith("LCC30_Statement") or n == "LCC30_Edges"}
def body(name):
    for t in frozen.values():
        if (i := t.find(f"\ndef {name} : Prop :=")) >= 0:
            rest = t[i + len(f"\ndef {name} : Prop :="):]; return rest[:min(rest.find(e) for e in ("\n\n", "\n/--", "\nend LCC30") if e in rest)]
def put(file, pairs):
    """The proof file with the statements of some theorems written out in full in place of their names."""
    t = every[file].read_text()
    for thm, name, text in pairs:
        for a, b in ((f"theorem {thm} : {name} :=", f"theorem {thm} : ({text}) :="), (f"theorem {thm} : ¬{name} :=", f"theorem {thm} : ¬({text}) :=")):
            if a in t: assert t.count(a) == 1; t = t.replace(a, b); break
        else: raise SystemExit(f"{thm} not found")
    return t
def where(t, thm, text):
    """Is the first error inside the theorem thm? (Those that rest on it may fall after it.)"""
    L = t.splitlines(); i = next(k for k, l in enumerate(L) if l.startswith(f"theorem {thm} "))
    j = next((k for k in range(i + 1, len(L)) if re.match(r"(theorem|lemma|/--|/-!|end|namespace|section|variable|noncomputable|def|omit)", L[k]) and k > i + 1 and not L[k].startswith(" ")), len(L))
    e = [int(x) for x in re.findall(r":(\d+):\d+: error", text)]
    return bool(e) and i < min(e) <= j + 1
PLACE = {"LCC30_Slice": ["t1", "t2", "t3"], "LCC30_Bits": ["t5b", "t5c"], "LCC30_Law": ["t5a", "t5d", "t5e"], "LCC30_Ripples": ["t4", "t4w", "f8", "f9"], "LCC30_False": ["f1", "f2", "f3", "f4", "f5", "f6", "f7"], "LCC30_Step": ["t4s"], "LCC30_Edges": ["t4l"]}
def upper(t): return t[0].upper() + t[1:]
def offer(i, file, t):
    d = new / f"copy{i}"; d.mkdir(); p = d / (file + ".lean"); p.write_text(t); return lean(p, None, [new, base])
say(); say("each statement written out in full at its proof, nothing altered (must be accepted):")
with ThreadPoolExecutor(JOBS) as pool:
    jobs = [(f, pool.submit(offer, f"_plain_{f}", f, put(f, [(t, upper(t), body(upper(t))) for t in ts]))) for f, ts in PLACE.items()]
    for f, j in jobs: rc, text = j.result(); good = rc == 0; ok &= good; say(f"  {f:<16} {', '.join(PLACE[f]):<30} {'accepted' if good else 'REFUSED ' + text[:600]}")

from_list = json.loads((HERE / "altered.json").read_text())
say(); say(f"altered copies, one place each (must be refused, first of all in the theorem named): {len(from_list['statements'])} statements, {len(from_list['definitions'])} definitions")
def one(i, m):
    b = body(upper(m["theorem"])); assert b.count(m["old"]) == m.get("times", 1), (m["what"], b.count(m["old"]))
    file = next(f for f, ts in PLACE.items() if m["theorem"] in ts); t = put(file, [(m["theorem"], upper(m["theorem"]), b.replace(m["old"], m["new"]))])
    rc, text = offer(i, file, t); return rc, where(t, m["theorem"], text), text
def chain(i, m):
    f = m["file"]; src = frozen[f]; assert src.count(m["old"]) == 1, (m["what"], src.count(m["old"]))
    d = new / f"definition{i}"; d.mkdir(); p = d / (f + ".lean"); p.write_text(src.replace(m["old"], m["new"]))
    line = [n for n in own if n in m["through"]]; source = {n: every[n] for n in line}; source[f] = p; rc, text = 0, ""
    for n in line:
        rc, text = lean(source[n], d / (n + ".olean"), [d, new, base])
        if rc != 0: break
    return rc, n == line[-1] and rc != 0, n
with ThreadPoolExecutor(JOBS) as pool:
    a = [pool.submit(one, i, m) for i, m in enumerate(from_list["statements"])]
    b = [pool.submit(chain, i, m) for i, m in enumerate(from_list["definitions"])]
    refused = 0
    for m, j in zip(from_list["statements"], a):
        rc, here, text = j.result(); good = rc != 0 and here; ok &= good; refused += good
        say(f"  {m['theorem']:<4} {m['what']:<118} {'refused' if good else 'NOT AS IT MUST BE: exit %d ' % rc + text[:500]}")
    for m, j in zip(from_list["definitions"], b):
        rc, here, n = j.result(); good = rc != 0 and here; ok &= good; refused += good
        say(f"  def  {m['what']:<118} {'refused in ' + n if good else 'NOT AS IT MUST BE: exit %d in %s' % (rc, n)}")
say(f"refused: {refused} of {len(from_list['statements']) + len(from_list['definitions'])}")
say(); say(now(), f"| {(time.time() - START) / 60:.0f} minutes | at most {JOBS} Lean processes at a time"); say("ACCEPTED" if ok else "REJECTED"); say(); say(LINE); sys.exit(0 if ok else 1)
