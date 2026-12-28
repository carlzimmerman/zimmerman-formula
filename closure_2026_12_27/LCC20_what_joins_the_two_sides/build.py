#!/usr/bin/env python3
"""Compiles LCC20 and every file it rests on (LCC1 to LCC13, LCC15, LCC18 and LCC19, as far as they are used) from source into a new empty folder and judges LCC20. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3] [a folder in which to keep the compiled files]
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
    "LCC18_Statement": ("ffd35741e1", "e2fda0d5ed3da4d0da89fb6f02b10d53ebe117c726cd5a86023ba2f1d32b374d"),
    "LCC19_Statement": ("0210c25968", "8eeb845bddff6e27b1cdcfc4ca7c791551bc2c21ea3be506e064da141105e2f7"),
    "LCC19_Statement_2": ("740d6f79e9", "1f17def0e073afe354dea6644578e190628c1593f81e2028fd9c5e56c8519774"),
    "LCC20_Statement": ("d62057d5bd", "72e626cbbc4e22ef9ac4ca88229feccb25fc710f3999d9b39b4eae623cf2ada6")}
TARGETS = [(f"r{n}", f"R{n}") for n in range(6)] + [(f"f{n}_false", f"¬ F{n}") for n in range(1, 6)]
BESIDE = ["even_told", "firm_iff", "silent", "met"]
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
WRONG, HOLES = 42, 2

def needs(text): return [i for i in re.findall(r"^import (\S+)", text, re.M) if i.startswith("LCC")]

# every file of the lanes below this one
root = here.parent.parent
folders = sorted((root / "closure_2026_12_24").glob("LCC[1-6]_*")) + sorted((root / "closure_2026_12_25").glob("LCC[89]_*")) + sorted((root / "closure_2026_12_26").glob("LCC1[0123589]_*")) + [here]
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

# 1. everything LCC20 rests on, from source
ok, count = True, 0
mathlib = kit / ".lake/packages/mathlib"
def git(*a): return subprocess.run(["git", "-C", str(mathlib), *a], capture_output=True, text=True).stdout.strip()
version, head, touched = subprocess.run([lean, "--version"], capture_output=True, text=True).stdout.strip(), git("rev-parse", "HEAD"), git("status", "--porcelain", "--untracked-files=no")
fine = PIN[0] in version and head == PIN[1] and not touched; ok &= fine
print(version); print(f"Mathlib {head}{'' if not touched else ', CHANGED'}: {'both as pinned' if fine else 'NOT as pinned'}")
for n, (c, h) in MEANING.items():
    same = hashlib.sha256(every[n].read_bytes()).hexdigest() == h
    print(f"{n}: {f'as committed in {c}, byte for byte' if same else 'NOT the committed text'}"); ok &= same
src = {n: every[n] for n in sorted(set().union(*[{n} | deep(n) for n in every if n.startswith("LCC20_")]))}
check = top / "check"; check.mkdir(); every["LCC20_CHECK"] = src["LCC20_CHECK"] = check / "LCC20_CHECK.lean"
long = lambda t: re.sub(r"\b([RF]\d+)\b", r"LCC20.\1", t)
src["LCC20_CHECK"].write_text("import LCC20_Beside\n" + "".join(f"example : {long(t)} := LCC20.{p}\n" for p, t in TARGETS) + "".join(f"#print axioms LCC20.{p}\n" for p in [p for p, _ in TARGETS] + BESIDE)
    + WHERE.replace("GOALS", ", ".join("``" + long(t).replace("¬ ", "") for _, t in TARGETS)))
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
lines = re.sub(r",\n\s*", ", ", got["LCC20_CHECK"][1]).splitlines()
good = [p for p, _ in TARGETS if f"'LCC20.{p}' {AX}" in lines]
print(f"LCC20: {len(good)} of {len(TARGETS)} targets proved as frozen, each on the three standard axioms alone"); ok &= len(good) == len(TARGETS)
near = [p for p in BESIDE if f"'LCC20.{p}' {AX}" in lines]; ok &= len(near) == len(BESIDE)
print(f"LCC20: {len(near)} of {len(BESIDE)} theorems beside the frozen text on the same three axioms")
said = re.search(r"meaning written in: (.*)", got["LCC20_CHECK"][1]); fine = bool(said) and set(said[1].split()) == set(MEANING); ok &= fine
print(f"Lean says that the meaning of the {len(TARGETS)} statements is written in {len(said[1].split()) if said else 0} files: {'the ones above, no other' if fine else 'NOT the ones above'}")
code, m = got["LCC20_MUTATE"]; bad, hole = len(re.findall(r"error: (?:Type|Application type) mismatch", m)), m.count("sorryAx")
print(f"LCC20: wrong proofs refused {bad} of {WRONG}, hole seen {hole} of {HOLES}"); ok &= bad == WRONG and hole == HOLES and code != 0

# 2. one place of the frozen text changed at a time: (what, words, new words, the changed name, the file that must be refused)
text = every["LCC20_Statement"].read_text()
def at(name, a, b):
    """the whole statement `name`, and the same with b for a, which stands in it once"""
    body = text[text.index(f"def {name} : Prop"):].split("\n\n")[0]; assert body.count(a) == 1, (name, a, body.count(a))
    return body, body.replace(a, b)
SIDE, SLOPE, ASKS, R2A, R2B, PASS, ZERO, PAIRS, COURSE, BOTH = "LCC20_Side", "LCC20_Slope", "LCC20_Asks", "LCC20_R2a", "LCC20_R2b", "LCC20_Pass2", "LCC20_Zero", "LCC20_Pairs", "LCC20_Course", "LCC20_Both"
SA, SB, SC, SD = "LCC20_ShutA", "LCC20_ShutB", "LCC20_ShutC", "LCC20_ShutD"
FIRST = "LCC20_First"
changes = [
    ("from before: the moment itself counted in", "𝓝[{u | u 0 < e 0}] e", "𝓝[{u | u 0 ≤ e 0}] e", "Before", SLOPE),
    ("from after: the moment itself counted in", "𝓝[{u | e 0 < u 0}] e", "𝓝[{u | e 0 ≤ u 0}] e", "After", SLOPE),
    ("a value from before only", "∧ ∃ b, After f e b", "∧ ∃ b, Before f e b", "Sides", SIDE),
    ("pieces: between the moments another law obeyed", "between : LCC19.Motion w K (J \\ Z) A S", "between : LCC19.Motion { w with Lam := 0 } K (J \\ Z) A S", "Halves", FIRST),
    ("pieces: lengths that jump", "shape : ∀ e, e 0 ∈ J ∩ Z → ContinuousAt S.h e ∧", "shape : ∀ e, e 0 ∈ J ∩ Z → ContinuousAt S.N e ∧", "Halves", SIDE),
    ("pieces: places that jump", "places : ∀ j e, e 0 ∈ J ∩ Z → ContinuousAt (S.F.v j) e", "places : ∀ (_ : Fin k) e, e 0 ∈ J ∩ Z → ContinuousAt S.h e", "Halves", SIDE),
    ("pieces: a clock's rate without a value from each side", "clock : Sides J Z S.N ∧", "clock : Sides J Z S.F.y ∧", "Halves", SIDE),
    ("pieces: slopes of the clock's rate without one", "∀ c : Fin 4, Sides J Z (D c S.N)", "∀ c : Fin 4, Sides J Z S.N", "Halves", SIDE),
    ("pieces: slopes of the lengths without one", "(∀ c : Fin 4, Sides J Z (D c fun z => S.h z i j))", "(∀ c : Fin 4, Sides J Z fun z => S.h z i j)", "Halves", SIDE),
    ("pieces: second slopes of the lengths without one", "Sides J Z (D c.succ (D d.succ fun z => S.h z i j))", "Sides J Z (D c.succ fun z => S.h z i j)", "Halves", SIDE),
    ("pieces: k_ij without one", "bend : ∀ i j, Sides J Z (fun z => S.bend z i j) ∧", "bend : ∀ i j, Sides J Z (fun z => S.h z i j) ∧", "Halves", SIDE),
    ("pieces: slopes of k_ij without one", "Sides J Z (D c.succ fun z => S.bend z i j)", "Sides J Z (D c.succ fun z => S.h z i j)", "Halves", SIDE),
    ("pieces: a potential without one", "push : (Sides J Z S.F.y ∧", "push : (Sides J Z S.N ∧", "Halves", SIDE),
    ("pieces: slopes of the potential without one", "∀ c : Fin 3, Sides J Z (D c.succ S.F.y)", "∀ c : Fin 3, Sides J Z (D c.succ S.N)", "Halves", SIDE),
    ("pieces: a flux without one", "∀ i, Sides J Z fun z => S.F.P z i", "∀ _ : Fin 3, Sides J Z S.F.y", "Halves", SIDE),
    ("pieces: a vector that keeps the calm charge even without one", "(Sides J Z fun z => S.F.Q z i) ∧", "(Sides J Z fun z => S.F.P z i) ∧", "Halves", SIDE),
    ("pieces: speeds without one", "∀ c : Fin 4, Sides J Z (D c fun z => S.F.v j z i)", "∀ c : Fin 4, Sides J Z (fun z => S.F.v j z i)", "Halves", SIDE),
    ("pieces: a clock's rate that may come to zero", "∃ c > 0, ∀ᶠ s in 𝓝[≠] z, ∀ e, e 0 = s → c ≤ S.N e", "∃ c > -1, ∀ᶠ s in 𝓝[≠] z, ∀ e, e 0 = s → c ≤ S.N e", "Halves", SIDE),
    ("pieces: matter that may come to the speed of light", "∃ c < 1, ∀ᶠ", "∃ c ≤ 1, ∀ᶠ", "Halves", SIDE),
    ("pieces: a threshold without a slope", "ContDiffAt ℝ 1 w.thr m", "ContDiffAt ℝ 0 w.thr m", "Halves", SIDE),
    ("the name for the value at the moment left out, for the clock's rate", "Before S.N e (S.N e) ∧", "(∃ a, Before S.N e a) ∧", "Now", R2B),
    ("the same for the flux", "(∀ i, Before (fun z => S.F.P z i) e (S.F.P e i))", "(∀ i, ∃ a, Before (fun z => S.F.P z i) e a)", "Now", R2B),
    ("the name for the pace: only the volume does not jump", "S.root (Fin.cons s x) * S.N (Fin.cons s x)) z", "S.root (Fin.cons s x)) z", "Paced", R2B),
    ("the name for the flux: only its length does not jump", "→ p = S.F.P e", "→ len (S.F.g e) p = len (S.F.g e) (S.F.P e)", "Still", PASS),
    ("the name for bits without rest mass: a speed from each side, no more", "∃ u, Before (D 0 fun z => S.F.v j z i) e u ∧ After (D 0 fun z => S.F.v j z i) e u", "(∃ u, Before (D 0 fun z => S.F.v j z i) e u) ∧ ∃ u, After (D 0 fun z => S.F.v j z i) e u", "Idle", PASS),
    ("the action asked for lengths away from one moment", "(∀ a b, Bump T fun e => X e a b)", "(∀ a b, Bump (T \\ {0}) fun e => X e a b)", "Firm", ASKS),
    ("the action asked for lengths along the axes only", "(∀ e, (X e).IsSymm)", "(∀ e, (X e).IsDiag)", "Firm", ASKS),
    ("the action asked for places away from one moment", "(V : Event → Space), Bump T V", "(V : Event → Space), Bump (T \\ {0}) V", "Firm", ASKS),
    ("R0: every world made of pieces is one motion", *at("R0", "(LCC19.Motion w K J A S → Halves w K J Z A S ∧ Names w K J Z A S)", "(Halves w K J Z A S ∧ Names w K J Z A S → LCC19.Motion w K J A S)"), "R0", ZERO),
    ("R0: the names at added moments without those at the others", *at("R0", "(Names w K J Z A S → Names w K J (Z ∪ Z') A S)", "(Halves w K J Z A S → Names w K J (Z ∪ Z') A S)"), "R0", ZERO),
    ("R0: moments taken away", *at("R0", "Halves w K J (Z ∪ Z') A S", "Halves w K J (Z ∩ Z') A S"), "R0", ZERO),
    ("R0: `Firm` asks for `Steady`", *at("R0", "LCC12.Steady w K T F L → Firm w K T F L", "Firm w K T F L → LCC12.Steady w K T F L"), "R0", ZERO),
    ("R1: k_ij may jump", *at("R1", "Passes w K J Z A S →", "Joined w K J Z A S →"), "R1", PAIRS),
    ("R1: moments that pile up", *at("R1", "Apart J Z", "IsOpen J"), "R1", PAIRS),
    ("R1: no values from each side", *at("R1", "Halves w K J Z A S →", "0 < A →"), "R1", PAIRS),
    ("R2: the action asked between the moments only", *at("R2", "Firm w K J S.F S.l →", "Firm w K (J \\ Z) S.F S.l →"), "R2", PASS),
    ("R2 (a): bits with charge and no rest mass", *at("R2", "(K j).M (place e) ≠ 0 →", "(K j).m (place e) ≠ 0 →"), "R2", PASS),
    ("R2 (b): only the value at the moment named", *at("R2", "(Names w K J Z A S →", "(Now J Z S →"), "R2", PASS),
    ("R2 (b): no limits between the moments", *at("R2", "(∀ s ∈ J \\ Z, Within w K A s S) →", "0 < A →"), "R2", PASS),
    ("R2 (b): no limits at the moments", *at("R2", "(∀ s ∈ J ∩ Z, Inside w K A s S) →", "0 < A →"), "R2", PASS),
    ("R2: moments that pile up", *at("R2", "Apart J Z", "IsOpen J"), "R2", PASS),
    ("R3: the first world asked between the moments only", *at("R3", "Firm w K J S.F S.l →", "Firm w K (J \\ Z) S.F S.l →"), "R3", COURSE),
    ("R3: the second world asked between the moments only", *at("R3", "Firm w K J S'.F S'.l →", "Firm w K (J \\ Z) S'.F S'.l →"), "R3", COURSE),
    ("R3: of the second world only the value at the moment named", *at("R3", "Names w K J Z A S' →", "Now J Z S' →"), "R3", COURSE),
    ("R3: times with a gap", *at("R3", "IsPreconnected J", "IsOpen J"), "R3", COURSE),
    ("R3: told at a moment of Z", *at("R3", "t ∈ J \\ Z", "t ∈ J"), "R3", COURSE),
    ("R3: only the shape alike at that moment", *at("R3", "Look K t S S'", "(∀ e, e 0 = t → S'.h e = S.h e)"), "R3", COURSE),
    ("R3: slices numbered alike at the one moment only", *at("R3", "(∀ s ∈ J \\ Z, Pace A s S S')", "Pace A t S S'"), "R3", COURSE),
    ("R3: no limits at the moments", *at("R3", "(∀ s ∈ J ∩ Z, Inside w K A s S)", "0 < A"), "R3", COURSE),
    ("R3: charge without rest mass", *at("R3", "Carried K B", "Stuff K A"), "R3", COURSE),
    ("R3: a threshold with one continuous slope", *at("R3", "ContDiffAt ℝ 2", "ContDiffAt ℝ 1"), "R3", COURSE),
    ("R3: the second world need not be made of sheets", *at("R3", "Sheets K J S' →", "Sheets K J S →"), "R3", COURSE),
    ("R3: one at the moments too", *at("R3", "(∀ s ∈ J \\ Z, One w K s S S')", "(∀ s ∈ J, One w K s S S')"), "R3", COURSE),
    ("R4: the other world asked between its moments only", *at("R4", "Firm w K I S'.F S'.l →", "Firm w K (I \\ Z') S'.F S'.l →"), "R4", COURSE),
    ("R4: at any distance", *at("R4", "Close eta t S S'", "Pace A t S S'"), "R4", COURSE),
    ("R4: the wave not given", *at("R4", "Wave t S S'", "LCC18.Box A t S S'"), "R4", COURSE),
    ("R4: told at a moment of the other world", *at("R4", "t ∉ Z'", "t ∈ I"), "R4", COURSE),
    ("R4: moments of the other world that pile up", *at("R4", "Apart I Z'", "IsOpen I"), "R4", COURSE),
    ("R4: of the other world only the value at the moment named", *at("R4", "Names w K I Z' A S' →", "Now I Z' S' →"), "R4", COURSE),
    ("R5: every change, between the moments only", *at("R5", "(LCC12.Steady w K J S.F S.l ↔", "(LCC12.Steady w K (J \\ Z) S.F S.l ↔"), "R5", BOTH),
    ("R5: lengths and places, between the moments only", *at("R5", "(Firm w K J S.F S.l ↔", "(Firm w K (J \\ Z) S.F S.l ↔"), "R5", BOTH),
    ("R5: only the value at the moment named", *at("R5", "Names w K J Z A S →", "Now J Z S →"), "R5", BOTH),
    ("F1 with the pace named", *at("F1", "Now J Z S →", "Now J Z S → Paced J Z A S →"), "F1", SA),
    ("F2 with the flux named", *at("F2", "Paced J Z A S →", "Paced J Z A S → Still w J Z S →"), "F2", SD),
    ("F3 with the speed of bits without rest mass named", *at("F3", "Still w J Z S →", "Still w J Z S → Idle K J Z S →"), "F3", SC),
    ("F4 with the action asked at the moments", *at("F4", "Names w K J Z A S →", "Names w K J Z A S → Firm w K J S.F S.l →"), "F4", SB),
    ("F5: a world that passes as LCC19 asks", *at("F5", "LCC19.Motion w K J A S", "Passes w K J Z A S"), "F5", SA),
]
changes = [("LCC20_Statement", *c) for c in changes]
batches = []
def words(n): return re.sub(r"(?m)^open .*$", "", every[n].read_text())
for k, (FROZEN, _, a, b, name, target) in enumerate(changes):
    text = every[FROZEN].read_text(); assert text.count(a) == 1 and a != b, (text.count(a), a)
    d = top / f"changed{k}"; d.mkdir(); (d / (FROZEN + ".lean")).write_text(text.replace(a, b))
    files = {FROZEN: d / (FROZEN + ".lean"), **{n: every[n] for n in sorted(deep(target) | {target}) if n != FROZEN and FROZEN in deep(n) and (n == target or re.search(rf"\b{name}\b", words(n)))}}
    batches.append((d, [whole], files))
for FROZEN, a, b in (("LCC20_Statement", "LCC20, frozen statements", "LCC20, the frozen statements"),):
    text = every[FROZEN].read_text(); assert text.count(a) == 1
    d = top / ("control_" + FROZEN); d.mkdir(); (d / (FROZEN + ".lean")).write_text(text.replace(a, b))
    batches.append((d, [whole], {FROZEN: d / (FROZEN + ".lean"), **{n: every[n] for n in sorted({c[-1] for c in changes if c[0] == FROZEN})}}))
res = compile_all(batches)
for k, ch in enumerate(changes):
    target = ch[-1]; before = [n for n in batches[k][2] if n != target]
    first = re.search(r":(\d+):\d+: error(?:\([^)]*\))?: ([^\n]*)", res[(k, target)][1])
    fine = all(res[(k, n)][0] == 0 for n in before); refused = res[(k, target)][0] == 1 and bool(first) and not re.search(r"nknown|does not contain|object file|heartbeat|timeout|memory", first[2])
    print(f"changed text {k + 1} ({ch[1]}): {target} {'refused' if refused else 'NOT refused'}{f' (line {first[1]}: {first[2][:60]})' if first else ''}, the {len(before)} files before it {'compile' if fine else 'FAIL'}"); ok &= refused and fine
for last in range(len(changes), len(batches)):
    fine = all(res[(last, n)][0] == 0 for n in batches[last][2]); ok &= fine
    print(f"control, only a comment changed in {next(iter(batches[last][2]))}: the {len(batches[last][2]) - 1} named files {'accept' if fine else 'FAIL'}")
print("\n".join(l for l in lines if "axioms" in l))
if len(sys.argv) > 3: shutil.copytree(whole, sys.argv[3], dirs_exist_ok=True)
shutil.rmtree(top)
print(f"ACCEPTED: {count} files" if ok else "REJECTED"); sys.exit(0 if ok else 1)
