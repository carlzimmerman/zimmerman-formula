#!/usr/bin/env python3
"""Compiles LCC18 and every file it rests on (LCC1 to LCC13 and LCC15, as far as they are used) from source into a new empty folder and judges LCC18. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3] [a folder in which to keep the compiled files]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
1. The files in which it is written what the statements mean must be the committed ones, byte for byte. Which files these are is asked of Lean: all definitions, structures and types that a statement names, at any depth, as far as they are not Mathlib's. Lean and Mathlib must be the pinned ones.
   Each file starts as soon as the files it imports are done; no file of these lanes that was compiled before is used (Mathlib is).
   What must be proved stands here, in TARGETS, and not only in the lane's own files: a check file is written from it and compiled.
2. The frozen text is changed in one place at a time, in a copy, and the proofs are offered to the changed text: the named file must be refused, by an error of proof and not for want of a name, a file or time. That shows that this proof hangs on these words, not that the changed statement is false.
   For these changes only the files are compiled again in which the changed name stands, and the named one, each after the changed text; the others are taken from the first part. A control, a change of a comment, must be accepted by every named file in the same way."""
import hashlib, os, re, shutil, subprocess, sys, tempfile, threading
from pathlib import Path
here = Path(__file__).resolve().parent
kit = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else (here / "../../fable_independent_2026/lean_2026").resolve()
jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 3
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean"))
top = Path(tempfile.mkdtemp())
PIN = ("version 4.34.0-rc2", "85e3a25e006c35636f0e53b0e9296caca2685bc0")   # Lean, Mathlib
MEANING = {   # name: (committed in, sha256)
    "LCC1_Statement": ("8056723fb0", "a092be38415041cb9250b5dcf2eec90fda5f31d92c55944948306ac25ea27dce"),
    "LCC2_Statement": ("0abfc49b37", "5d7860f1116b19548123377ceade7174abd3ddd8ac5fb7e09423d4be271c482f"),
    "LCC3_Statement": ("d7ad56e27a", "4cb585b8f9f9994b69795d0597d1e7be24cc7d59d11c4dd05acd15aa5067d6de"),
    "LCC9_Statement": ("ebbace7d68", "c4ae1ddb7ae5370728c83d5676cf02a7aa2c642586c2173675827e5370741b83"),
    "LCC10_Statement": ("c205132ee1", "5515ef6babf87912c9bddda70b160a98af04492373df42ad6ddcbcc9fe876997"),
    "LCC11_Statement": ("50df8f08bf", "91290702625623468fd06bff82f537ca4585076cbf7079dc2238ee1c77696b9f"),
    "LCC12_Statement": ("aed7afb4d1", "cf258ca404a1ba0ea68a203dda55ff493c492bacbf1c95226205e802c0186df1"),
    "LCC13_Statement": ("2171911bd3", "8736e2ae7b10baf5f807c61871f476374b3b855eabec7ca37281aa58caceaf2d"),
    "LCC13_Statement_2": ("daad9a9dac", "30feade708cf78c4dc07937dd28f967eea3a798b0bcd43cfb45488092b701b0a"),
    "LCC15_Statement": ("c5af21cd5f", "7bf1018ba6f09ee719d2e036c59256e8274b823f51076dc0b915573ae9c45609"),
    "LCC18_Statement": ("ffd35741e1", "e2fda0d5ed3da4d0da89fb6f02b10d53ebe117c726cd5a86023ba2f1d32b374d")}
FROZEN = "LCC18_Statement"
TARGETS = [(f"h{n}", f"H{n}") for n in range(1, 7)] + [(f"f{n}_false", f"¬ F{n}") for n in range(1, 8)]
AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"
WHERE = """
open Lean Elab Command in
partial def meant (env : Environment) (n : Name) : StateM (NameSet × List String) Unit := do
  if (← get).1.contains n then return
  modify fun s => (s.1.insert n, s.2)
  let some i := env.getModuleIdxFor? n | return
  let m := env.header.moduleNames[i.toNat]!.toString
  unless m.startsWith "LCC" do return
  let some c := env.find? n | return
  if c matches .thmInfo _ then return   -- proofs change no meaning
  modify fun s => (s.1, if s.2.contains m then s.2 else m :: s.2)
  if c matches .axiomInfo _ then modify fun s => (s.1, s!"AXIOM {n}" :: s.2)
  if c matches .opaqueInfo _ then modify fun s => (s.1, s!"OPAQUE {n}" :: s.2)
  let mut names := c.type.getUsedConstants
  if let some v := c.value? then names := names ++ v.getUsedConstants
  if let .inductInfo v := c then names := names ++ v.ctors.toArray
  for x in names do meant env x
open Lean Elab Command in
run_cmd do
  let env ← getEnv
  let s := (([GOALS].forM fun g => meant env g).run ({}, [])).2
  logInfo m!"meaning written in: {" ".intercalate s.2}"
"""
WRONG, HOLES = 22, 1

def needs(text): return [i for i in re.findall(r"^import (\S+)", text, re.M) if i.startswith("LCC")]

# every file of the lanes below this one
root = here.parent.parent
folders = sorted((root / "closure_2026_12_24").glob("LCC[1-6]_*")) + sorted((root / "closure_2026_12_25").glob("LCC[89]_*")) + sorted((root / "closure_2026_12_26").glob("LCC1[01235]_*")) + [here]
every = {f.stem: f for d in folders for f in sorted(d.glob("LCC*.lean"))}
below = {}
def deep(n):
    """all files of the lanes that n rests on, at any depth"""
    if n not in below: below[n] = set().union(*[{i} | deep(i) for i in needs(every[n].read_text())])
    return below[n]

def compile_all(batches):
    """batches: list of (folder for the output, folders searched after it, {name: source file}); returns {(batch, name): (exit code, text)}. A file waits for all files of its batch that it rests on, at any depth"""
    done, running, lock = {}, set(), threading.Condition()
    work_list = [(b, n) for b, (_, _, src) in enumerate(batches) for n in src]
    need = {(b, n): [(b, i) for i in deep(n) if i in batches[b][2]] for b, n in work_list}
    def work():
        while True:
            with lock:
                while True:
                    todo = [w for w in work_list if w not in done and w not in running]
                    if not todo: return
                    dead = [w for w in todo if any(i in done and done[i][0] != 0 for i in need[w])]
                    for w in dead: done[w] = (-1, "not tried: a file it rests on failed")
                    if dead: lock.notify_all(); continue
                    ready = [w for w in todo if all(i in done for i in need[w])]
                    if ready: w = ready[0]; running.add(w); break
                    lock.wait()
            out, more, src = batches[w[0]]
            r = subprocess.run([lean, "-R", str(src[w[1]].parent), "-o", str(out / (w[1] + ".olean")), str(src[w[1]])], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                               env={**os.environ, "LEAN_PATH": ":".join([str(out)] + [str(m) for m in more] + libs), "LEAN_NUM_THREADS": "2"})
            with lock: done[w] = (r.returncode, r.stdout); running.discard(w); lock.notify_all()
    crew = [threading.Thread(target=work) for _ in range(jobs)]
    [t.start() for t in crew]; [t.join() for t in crew]
    return done

# 1. everything LCC18 rests on, from source
ok, count = True, 0
mathlib = kit / ".lake/packages/mathlib"
def git(*a): return subprocess.run(["git", "-C", str(mathlib), *a], capture_output=True, text=True).stdout.strip()
version, head, touched = subprocess.run([lean, "--version"], capture_output=True, text=True).stdout.strip(), git("rev-parse", "HEAD"), git("status", "--porcelain", "--untracked-files=no")
fine = PIN[0] in version and head == PIN[1] and not touched; ok &= fine
print(version); print(f"Mathlib {head}{'' if not touched else ', CHANGED'}: {'both as pinned' if fine else 'NOT as pinned'}")
for n, (c, h) in MEANING.items():
    same = hashlib.sha256(every[n].read_bytes()).hexdigest() == h
    print(f"{n}: {f'as committed in {c}, byte for byte' if same else 'NOT the committed text'}"); ok &= same
src = {n: every[n] for n in sorted(set().union(*[{n} | deep(n) for n in every if n.startswith("LCC18_")]))}
check = top / "check"; check.mkdir(); every["LCC18_CHECK"] = src["LCC18_CHECK"] = check / "LCC18_CHECK.lean"
long = lambda t: re.sub(r"\b([HF]\d)\b", r"LCC18.\1", t)
src["LCC18_CHECK"].write_text("import LCC18_Proof\n" + "".join(f"example : {long(t)} := LCC18.{p}\n" for p, t in TARGETS) + "".join(f"#print axioms LCC18.{p}\n" for p, _ in TARGETS)
    + WHERE.replace("GOALS", ", ".join("``" + long(t).replace("¬ ", "") for _, t in TARGETS)))
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
lines = re.sub(r",\n\s*", ", ", got["LCC18_CHECK"][1]).splitlines()
good = [p for p, _ in TARGETS if f"'LCC18.{p}' {AX}" in lines]
print(f"LCC18: {len(good)} of {len(TARGETS)} targets proved as frozen, each on the three standard axioms alone"); ok &= len(good) == len(TARGETS)
said = re.search(r"meaning written in: (.*)", got["LCC18_CHECK"][1]); fine = bool(said) and set(said[1].split()) == set(MEANING); ok &= fine
print(f"Lean says that the meaning of the {len(TARGETS)} statements is written in {len(said[1].split()) if said else 0} files: {'the ones above, no other' if fine else 'NOT the ones above'}")
code, m = got["LCC18_MUTATE"]; bad, hole = len(re.findall(r"error: (?:Type|Application type) mismatch", m)), m.count("sorryAx")
print(f"LCC18: wrong proofs refused {bad} of {WRONG}, hole seen {hole} of {HOLES}"); ok &= bad == WRONG and hole == HOLES and code != 0

# 2. one place of the frozen text changed at a time: (what, words, new words, the changed name, the file that must be refused)
text = every[FROZEN].read_text()
H1_END = "Look K t S S' → (∀ s ∈ J, Pace A s S S') → (∀ s ∈ J, Within w K A s S) → ∀ s ∈ J, One w K s S S'\n\n/-! ## C."
H1_TOP = "def H1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A B t : ℝ) (S S' : Story k), IsOpen J → IsPreconnected J → t ∈ J → 0 < A → Stuff K A → Carried K B →\n  (∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e))"
H2_NEAR = "Motion w K I A S' → Sheets K I S' → Matter K t S S' → Box A t S S' → Wave t S S' → Pace A t S S' → Close eta t S S' →\n    One w K t S S' ∧ (IsPreconnected I → (∀ s ∈ I, Pace A s S S') → (∀ s ∈ I, Within w K A s S) → ∀ s ∈ I, One w K s S S')\n\n/-! ## D."
H4_TOP = "def H4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t c : ℝ) (S : Story k), IsOpen J → IsPreconnected J →"
H4_START = "(∀ e, e 0 = t → S.h e 1 1 = c * S.h e 2 2 ∧ stretch S e 1 = stretch S e 2)"
RATIO = "ratio : ∀ e, e 0 = t → S'.h e 1 1 * S.h e 2 2 = S.h e 1 1 * S'.h e 2 2"
BEAT = "beat : ∀ e, e 0 = t → side S' e ^ 3 * (stretch S' e 1 - stretch S' e 2) = side S e ^ 3 * (stretch S e 1 - stretch S e 2)"
NAMES = "names : ∀ e, e 0 = t → S'.h e 0 0 * side S e ^ 2 = S.h e 0 0 * side S' e ^ 2"
def other(a, x, y): assert a.count(x) == 1, (a, x); return a.replace(x, y)
changes = [
    ("axes tilted", "∀ i j, i ≠ j → S.h e i j = 0", "∀ i j, i ≠ j → S.h e i j = S.h e j i", "Sheets", "LCC18_Flat1"),
    ("a clock told by more than time and height", "S.N e = S.N (lane e)", "S.N e = S.N e", "Sheets", "LCC18_Flat1"),
    ("a shape told by more than time and height", "S.h e = S.h (lane e)", "S.h e = S.h e", "Sheets", "LCC18_Flat1"),
    ("matter told by more than the height", "(K j).M (place e) = (K j).M (place (lane e))", "(K j).M (place e) = (K j).M (place e)", "Sheets", "LCC18_Flat2"),
    ("flux along the sheets", "S.F.P e 1 = 0 ∧ S.F.P e 2 = 0", "S.F.P e 1 = S.F.P e 1 ∧ S.F.P e 2 = S.F.P e 2", "Sheets", "LCC18_Flat2"),
    ("matter that moves along the sheets", "S.F.v j e 1 = 0 ∧ S.F.v j e 2 = 0", "S.F.v j e 1 = S.F.v j e 1 ∧ S.F.v j e 2 = S.F.v j e 2", "Sheets", "LCC18_Flat2"),
    ("another mean length along the sheets", "√(√(S.h e 1 1 * S.h e 2 2))", "√(S.h e 1 1 * S.h e 2 2)", "side", "LCC18_Flat1"),
    ("H1: slices numbered alike at the one moment only", H1_END, other(H1_END, "(∀ s ∈ J, Pace A s S S')", "Pace A t S S'"), "H1", "LCC18_Course"),
    ("H1: within the limits at the one moment only", H1_END, other(H1_END, "(∀ s ∈ J, Within w K A s S)", "Within w K A t S"), "H1", "LCC18_Course"),
    ("H1: only the shape alike at that moment", H1_END, other(H1_END, "Look K t S S'", "(∀ e, e 0 = t → S'.h e = S.h e)"), "H1", "LCC18_Course"),
    ("H1: a threshold with one continuous slope", H1_TOP, other(H1_TOP, "ContDiffAt ℝ 2", "ContDiffAt ℝ 1"), "H1", "LCC18_Course"),
    ("H1: charge without rest mass", H1_TOP, other(H1_TOP, "Carried K B", "Stuff K A"), "H1", "LCC18_Course"),
    ("H1: times with a gap", H1_TOP, other(H1_TOP, "IsPreconnected J", "IsOpen J"), "H1", "LCC18_Course"),
    ("the wave's ratio not given", RATIO, other(RATIO, "S'.h e 1 1 * S.h e 2 2 = S.h e 1 1 * S'.h e 2 2", "S.h e 1 1 * S.h e 2 2 = S.h e 1 1 * S.h e 2 2"), "Wave", "LCC18_State"),
    ("how fast the two lengths part not given", BEAT, other(BEAT, "side S' e ^ 3 * (stretch S' e 1 - stretch S' e 2)", "side S e ^ 3 * (stretch S e 1 - stretch S e 2)"), "Wave", "LCC18_State"),
    ("another weight in how fast they part", BEAT, BEAT.replace("^ 3", "^ 2"), "Wave", "LCC18_State"),
    ("heights not named alike", NAMES, other(NAMES, "S'.h e 0 0 * side S e ^ 2 = S.h e 0 0 * side S' e ^ 2", "S.h e 0 0 * side S e ^ 2 = S.h e 0 0 * side S e ^ 2"), "Box", "LCC18_State"),
    ("the box's volume not given", "size : bulk A t S' = bulk A t S", "size : bulk A t S = bulk A t S", "Box", "LCC18_State"),
    ("how fast the volume grows not given", "grow : deriv (fun s => bulk A s S') t", "grow : deriv (fun s => bulk A s S) t", "Box", "LCC18_State"),
    ("how unequally it grows not given", "skew : LCC18.skew A t S' = LCC18.skew A t S", "skew : LCC18.skew A t S = LCC18.skew A t S", "Box", "LCC18_State"),
    ("another weight in how unequally it grows", "side S (Fin.cons t x) ^ 3 *", "side S (Fin.cons t x) ^ 2 *", "skew", "LCC18_State"),
    ("how unequally it grows told by one length along the sheets", "(stretch S (Fin.cons t x) 1 + stretch S (Fin.cons t x) 2) / 2", "stretch S (Fin.cons t x) 1", "skew", "LCC18_State"),
    ("H2: at any distance", H2_NEAR, other(H2_NEAR, "Close eta t S S'", "Pace A t S S'"), "H2", "LCC18_Course"),
    ("H2: the wave not given", H2_NEAR, other(H2_NEAR, "Wave t S S'", "Box A t S S'"), "H2", "LCC18_Course"),
    ("H2: the matter not given", H2_NEAR, other(H2_NEAR, "Matter K t S S'", "Box A t S S'"), "H2", "LCC18_Course"),
    ("H3: without the clock's rate", "S.root z / S.N z * D 0 (wave S) z", "S.root z * D 0 (wave S) z", "H3", "LCC18_Wave2"),
    ("H3: twice the pace of light", "S.N z * S.root z / S.h z 0 0 * D 1 (wave S) z", "4 * (S.N z * S.root z / S.h z 0 0) * D 1 (wave S) z", "H3", "LCC18_Wave2"),
    ("H4: how fast the two lengths grow not given", H4_START, other(H4_START, "stretch S e 1 = stretch S e 2", "stretch S e 1 = stretch S e 1"), "H4", "LCC18_Still"),
    ("H4: their proportion not given", H4_START, other(H4_START, "S.h e 1 1 = c * S.h e 2 2", "S.h e 1 1 = S.h e 1 1"), "H4", "LCC18_Still"),
    ("H4: times with a gap", H4_TOP, other(H4_TOP, "IsPreconnected J", "IsOpen J"), "H4", "LCC18_Still"),
    ("H5: a universe with half the matter's weight", "4 * Real.pi * w.c.G * D / w.Lam *", "2 * Real.pi * w.c.G * D / w.Lam *", "room", "LCC18_Uni4"),
    ("H5: a universe without matter", "0 < ∑ j, M j → 0 < A → 0 < t0", "0 ≤ ∑ j, M j → 0 < A → 0 < t0", "H5", "LCC18_Uni6"),
    ("H5: eps up to 2", "w.c.eps ≤ 1 → ContDiff", "w.c.eps ≤ 2 → ContDiff", "H5", "LCC18_Uni6"),
    ("H5: lengths that part half as fast", "stretch U e 1 - stretch U e 2 = 2 * p / room", "stretch U e 1 - stretch U e 2 = p / room", "H5", "LCC18_Uni6"),
    ("H6: the same box means there that one world has its own", "(Box A t S S' ↔ LCC15.Box A t S S')", "(Box A t S S' ↔ LCC15.Box A t S S)", "H6", "LCC18_Uni6"),
]
batches = []
def words(n): return re.sub(r"(?m)^open .*$", "", every[n].read_text())
for k, (_, a, b, name, target) in enumerate(changes):
    assert text.count(a) == 1 and a != b, (text.count(a), a)
    d = top / f"changed{k}"; d.mkdir(); (d / (FROZEN + ".lean")).write_text(text.replace(a, b))
    files = {FROZEN: d / (FROZEN + ".lean"), **{n: every[n] for n in sorted(deep(target) | {target}) if n != FROZEN and FROZEN in deep(n) and (n == target or re.search(rf"\b{name}\b", words(n)))}}
    batches.append((d, [whole], files))
d = top / "control"; d.mkdir(); (d / (FROZEN + ".lean")).write_text(text.replace("LCC18, frozen statements", "LCC18, the frozen statements", 1)); assert (d / (FROZEN + ".lean")).read_text() != text
batches.append((d, [whole], {FROZEN: d / (FROZEN + ".lean"), **{n: every[n] for n in sorted({c[-1] for c in changes})}}))
res = compile_all(batches)
for k, ch in enumerate(changes):
    target = ch[-1]; before = [n for n in batches[k][2] if n != target]
    first = re.search(r":(\d+):\d+: error(?:\([^)]*\))?: ([^\n]*)", res[(k, target)][1])
    fine = all(res[(k, n)][0] == 0 for n in before); refused = res[(k, target)][0] == 1 and bool(first) and not re.search(r"nknown|does not contain|object file|heartbeat|timeout|memory", first[2])
    print(f"changed text {k + 1} ({ch[0]}): {target} {'refused' if refused else 'NOT refused'}{f' (line {first[1]}: {first[2][:60]})' if first else ''}, the {len(before)} files before it {'compile' if fine else 'FAIL'}"); ok &= refused and fine
last = len(changes); fine = all(res[(last, n)][0] == 0 for n in batches[last][2]); ok &= fine
print(f"control, only a comment changed: the {len(batches[last][2]) - 1} named files {'accept' if fine else 'FAIL'}")
print("\n".join(l for l in lines if "axioms" in l))
if len(sys.argv) > 3: shutil.copytree(whole, sys.argv[3], dirs_exist_ok=True)
shutil.rmtree(top)
print(f"ACCEPTED: {count} files" if ok else "REJECTED"); sys.exit(0 if ok else 1)
