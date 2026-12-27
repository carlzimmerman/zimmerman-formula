#!/usr/bin/env python3
"""Compiles LCC19 and every file it rests on (LCC1 to LCC13, LCC15 and LCC18, as far as they are used) from source into a new empty folder and judges LCC19. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3] [a folder in which to keep the compiled files]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
1. The files in which it is written what the statements mean must be the committed ones, byte for byte. Which files these are is asked of Lean: all definitions, structures and types that a statement names, at any depth, as far as they are not Mathlib's. Lean and Mathlib must be the pinned ones.
   Each file starts as soon as the files it imports are done; no file of these lanes that was compiled before is used (Mathlib is).
   What must be proved stands here, in TARGETS, and not only in the lane's own files: a check file is written from it and compiled.
2. Each of the two frozen texts is changed in one place at a time, in a copy, and the proofs are offered to the changed text: the named file must be refused, by an error of proof and not for want of a name, a file or time. That shows that this proof hangs on these words, not that the changed statement is false.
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
    "LCC19_Statement_2": ("740d6f79e9", "1f17def0e073afe354dea6644578e190628c1593f81e2028fd9c5e56c8519774")}
TARGETS = [("x0", "X0")] + [(f"h{n}", f"X{n}") for n in range(1, 7)] + [(f"x{n}", f"X{n}") for n in range(7, 11)] + [(f"f{n}_false", f"¬ F{n}") for n in range(1, 9)] + [(f"y{n}", f"Y{n}") for n in range(4)] + [("g1_false", "¬ G1"), ("g2_false", "¬ G2")]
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
WRONG, HOLES = 56, 2

def needs(text): return [i for i in re.findall(r"^import (\S+)", text, re.M) if i.startswith("LCC")]

# every file of the lanes below this one
root = here.parent.parent
folders = sorted((root / "closure_2026_12_24").glob("LCC[1-6]_*")) + sorted((root / "closure_2026_12_25").glob("LCC[89]_*")) + sorted((root / "closure_2026_12_26").glob("LCC1[012358]_*")) + [here]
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

# 1. everything LCC19 rests on, from source
ok, count = True, 0
mathlib = kit / ".lake/packages/mathlib"
def git(*a): return subprocess.run(["git", "-C", str(mathlib), *a], capture_output=True, text=True).stdout.strip()
version, head, touched = subprocess.run([lean, "--version"], capture_output=True, text=True).stdout.strip(), git("rev-parse", "HEAD"), git("status", "--porcelain", "--untracked-files=no")
fine = PIN[0] in version and head == PIN[1] and not touched; ok &= fine
print(version); print(f"Mathlib {head}{'' if not touched else ', CHANGED'}: {'both as pinned' if fine else 'NOT as pinned'}")
for n, (c, h) in MEANING.items():
    same = hashlib.sha256(every[n].read_bytes()).hexdigest() == h
    print(f"{n}: {f'as committed in {c}, byte for byte' if same else 'NOT the committed text'}"); ok &= same
src = {n: every[n] for n in sorted(set().union(*[{n} | deep(n) for n in every if n.startswith("LCC19_")]))}
check = top / "check"; check.mkdir(); every["LCC19_CHECK"] = src["LCC19_CHECK"] = check / "LCC19_CHECK.lean"
long = lambda t: re.sub(r"\b([XFYG]\d+)\b", r"LCC19.\1", t)
src["LCC19_CHECK"].write_text("import LCC19_All\nimport LCC19_All2\n" + "".join(f"example : {long(t)} := LCC19.{p}\n" for p, t in TARGETS) + "".join(f"#print axioms LCC19.{p}\n" for p, _ in TARGETS)
    + WHERE.replace("GOALS", ", ".join("``" + long(t).replace("¬ ", "") for _, t in TARGETS)))
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
lines = re.sub(r",\n\s*", ", ", got["LCC19_CHECK"][1]).splitlines()
good = [p for p, _ in TARGETS if f"'LCC19.{p}' {AX}" in lines]
print(f"LCC19: {len(good)} of {len(TARGETS)} targets proved as frozen, each on the three standard axioms alone"); ok &= len(good) == len(TARGETS)
said = re.search(r"meaning written in: (.*)", got["LCC19_CHECK"][1]); fine = bool(said) and set(said[1].split()) == set(MEANING); ok &= fine
print(f"Lean says that the meaning of the {len(TARGETS)} statements is written in {len(said[1].split()) if said else 0} files: {'the ones above, no other' if fine else 'NOT the ones above'}")
code, m = got["LCC19_MUTATE"]; bad, hole = len(re.findall(r"error: (?:Type|Application type) mismatch", m)), m.count("sorryAx")
print(f"LCC19: wrong proofs refused {bad} of {WRONG}, hole seen {hole} of {HOLES}"); ok &= bad == WRONG and hole == HOLES and code != 0

# 2. one place of the frozen text changed at a time: (what, words, new words, the changed name, the file that must be refused)
text = every["LCC19_Statement"].read_text()
def at(name, a, b):
    """the whole statement `name`, and the same with b for a, which stands in it once"""
    body = text[text.index(f"def {name} : Prop"):].split("\n\n")[0]; assert body.count(a) == 1, (name, a, body.count(a))
    return body, body.replace(a, b)
# 2a. the first frozen text
PROOF, COURSE, STILL, WAVE, BASE, EVEN, SLIP, MOMENT, ACTS = "LCC19_Proof", "LCC19_p18Course", "LCC19_p18Still", "LCC19_p18Wave2", "LCC19_p13Motion", "LCC19_p13Even", "LCC19_p13Slip", "LCC19_Moment", "LCC19_Acts"
changes = [
    ("the class: a clock's rate without a slope", "N : Soft 1 J S.N ∧", "N : Soft 0 J S.N ∧", "Fits", BASE),
    ("the class: a clock's rate that may be zero", "∀ e, e 0 ∈ J → 0 < S.N e", "∀ e, e 0 ∈ J → 0 ≤ S.N e", "Fits", BASE),
    ("the class: a shape with one slope", "h : Soft 2 J S.h ∧", "h : Soft 1 J S.h ∧", "Fits", BASE),
    ("the class: a helper without a slope", "l : Soft 1 J S.l", "l : Soft 0 J S.l", "Fits", BASE),
    ("the class: a potential without a slope", "y : Soft 1 J S.F.y", "y : Soft 0 J S.F.y", "Fits", BASE),
    ("the class: a flux that may jump", "P : ∀ e, e 0 ∈ J → ContinuousAt S.F.P e", "P : ∀ e, e 0 ∈ J → ContinuousAt S.F.y e", "Fits", BASE),
    ("the class: speeds without a slope", "∀ i, Soft 1 J (D 0 fun z => S.F.v j z i)", "∀ i, Soft 0 J (D 0 fun z => S.F.v j z i)", "Fits", BASE),
    ("the class: matter as fast as light", "D 0 (fun z => S.F.v j z b) e < S.N", "D 0 (fun z => S.F.v j z b) e ≤ S.N", "Fits", EVEN),
    ("the class: a helper that need not fit the box", "Glued A S.h ∧ Glued A S.l ∧", "Glued A S.h ∧ Glued A S.h ∧", "Fits", BASE),
    ("the class: a threshold without a slope", "thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 w.thr", "thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 0 w.thr", "Fits", BASE),
    ("the class: the action asked away from one moment only", "obeys : LCC12.Steady w K J S.F S.l", "obeys : LCC12.Steady w K (J \\ {0}) S.F S.l", "Motion", SLIP),
    ("X0: every motion of the wider class is one of the narrower", *at("X0", "LCC13.Motion w K J A S → Motion w K J A S", "Motion w K J A S → LCC13.Motion w K J A S"), "X0", PROOF),
    ("X1: slices numbered alike at the one moment only", *at("X1", "(∀ s ∈ J, Pace A s S S')", "Pace A t S S'"), "X1", COURSE),
    ("X1: within the limits at the one moment only", *at("X1", "(∀ s ∈ J, Within w K A s S)", "Within w K A t S"), "X1", COURSE),
    ("X1: only the shape alike at that moment", *at("X1", "Look K t S S'", "(∀ e, e 0 = t → S'.h e = S.h e)"), "X1", COURSE),
    ("X1: a threshold with one continuous slope", *at("X1", "ContDiffAt ℝ 2", "ContDiffAt ℝ 1"), "X1", COURSE),
    ("X1: charge without rest mass", *at("X1", "Carried K B", "Stuff K A"), "X1", COURSE),
    ("X1: times with a gap", *at("X1", "IsPreconnected J", "IsOpen J"), "X1", COURSE),
    ("X1: the second world need not be flat", *at("X1", "Sheets K J S'", "Sheets K J S"), "X1", COURSE),
    ("X2: at any distance", *at("X2", "Close eta t S S'", "Pace A t S S'"), "X2", COURSE),
    ("X2: the wave not given", *at("X2", "Wave t S S'", "LCC18.Box A t S S'"), "X2", COURSE),
    ("X2: the matter not given", *at("X2", "Matter K t S S'", "LCC18.Box A t S S'"), "X2", COURSE),
    ("X3: without the clock's rate", *at("X3", "S.root z / S.N z * D 0 (wave S) z", "S.root z * D 0 (wave S) z"), "X3", WAVE),
    ("X3: twice the pace of light", *at("X3", "S.N z * S.root z / S.h z 0 0 * D 1 (wave S) z", "4 * (S.N z * S.root z / S.h z 0 0) * D 1 (wave S) z"), "X3", WAVE),
    ("X4: how fast the two lengths grow not given", *at("X4", "stretch S e 1 = stretch S e 2", "stretch S e 1 = stretch S e 1"), "X4", STILL),
    ("X4: times with a gap", *at("X4", "IsPreconnected J", "IsOpen J"), "X4", STILL),
    ("X5: a universe without matter", *at("X5", "0 < ∑ j, M j →", "0 ≤ ∑ j, M j →"), "X5", PROOF),
    ("X5: eps up to 2", *at("X5", "w.c.eps ≤ 1", "w.c.eps ≤ 2"), "X5", PROOF),
    ("X5: lengths that part half as fast", *at("X5", "2 * p / room", "p / room"), "X5", PROOF),
    ("X5: neighbours at any distance", *at("X5", "Close eta t U S", "Pace A t U S"), "X5", PROOF),
    ("X6: the same box means there that one world has its own", *at("X6", "LCC15.Box A t S S')) ∧", "LCC15.Box A t S S)) ∧"), "X6", PROOF),
    ("X6: within the limits at the one moment only", *at("X6", "(∀ s ∈ J, Within w K A s S)", "Within w K A t S"), "X6", PROOF),
    ("the push acts at the threshold too", "LCC9.door (w.par (S.F.mu e)) < len", "LCC9.door (w.par (S.F.mu e)) ≤ len", "Acts", ACTS),
    ("the push's door read at no charge", "LCC9.door (w.par (S.F.mu e)) < len", "LCC9.door (w.par 0) < len", "Acts", ACTS),
    ("X7: worlds that look alike and no more", *at("X7", "One w K t S S'", "Look K t S S'"), "X7", ACTS),
    ("X7: slices numbered alike at the one moment only", *at("X7", "(∀ s ∈ J, Pace A s S S')", "Pace A t S S'"), "X7", ACTS),
    ("X8: k_ij with two slopes", *at("X8", "Soft 1 J S.bend", "Soft 2 J S.bend"), "X8", PROOF),
    ("X8: the helper's spreading with two slopes", *at("X8", "Soft 1 J (LCC9.spread S.l)", "Soft 2 J (LCC9.spread S.l)"), "X8", PROOF),
    ("X8: the helper itself with two slopes", *at("X8", "Soft 1 J (LCC9.spread S.l)", "Soft 2 J S.l"), "X8", PROOF),
    ("X9: without limits", *at("X9", "Reach w K A t S lo hi d C", "0 < A"), "X9", PROOF),
    ("X9: slices numbered at another pace", *at("X9", "Pace A t S S'", "0 < A"), "X9", PROOF),
    ("X9: from k_ij without the usual bending (LCC13's G2)", *at("X9", "(Seen t S S' →", "(Same t S S' →"), "X9", PROOF),
    ("X10: countably many moments", *at("X10", "Z.Finite", "Z.Countable"), "X10", MOMENT),
    ("X10: smooth only between the moments", *at("X10", "Fits w J A S", "Fits w (J \\ Z) A S"), "X10", MOMENT),
    ("X10: stationary at no moment", *at("X10", "LCC12.Steady w K (J \\ Z) S.F S.l", "LCC12.Steady w K ∅ S.F S.l"), "X10", MOMENT),
    ("F8: every motion of the narrower class is one of the wider", *at("F8", "Motion w K J A S → LCC13.Motion w K J A S", "LCC13.Motion w K J A S → Motion w K J A S"), "F8", "LCC19_Wider"),
]
changes = [("LCC19_Statement", *c) for c in changes]
# 2b. the second frozen text
text = every["LCC19_Statement_2"].read_text()
S1_, F_, G_, FORM, MOV, Y_, YY, GA, GB = "LCC19_Shut", "LCC19_ShutF", "LCC19_ShutG", "LCC19_ShutForm2", "LCC19_ShutMov", "LCC19_ShutY", "LCC19_ShutY0", "LCC19_ShutG1", "LCC19_ShutG2"
changes += [("LCC19_Statement_2", *c) for c in [
    ("Z: moments that pile up at one of them", "(J Z : Set ℝ) : Prop := ∀ s ∈ J, ∀ᶠ", "(J Z : Set ℝ) : Prop := ∀ s ∈ J \\ Z, ∀ᶠ", "Apart", S1_),
    ("closing up from before only", "Tendsto f (𝓝[{u | u 0 ∉ Z}] e) (𝓝 y)", "Tendsto f (𝓝[{u | u 0 ∉ Z ∧ u 0 < e 0}] e) (𝓝 y)", "Closes", S1_),
    ("passing: between the moments another law obeyed", "between : Motion w K (J \\ Z) A S", "between : Motion { w with Lam := 0 } K (J \\ Z) A S", "Joined", G_),
    ("passing: a clock's rate that jumps", "ContinuousAt S.N e ∧ 0 < S.N e", "ContinuousAt S.F.y e ∧ 0 < S.N e", "Joined", F_),
    ("passing: a clock's rate that may be zero", "ContinuousAt S.N e ∧ 0 < S.N e", "ContinuousAt S.N e ∧ 0 ≤ S.N e", "Joined", F_),
    ("passing: slopes of the clock's rate that jump", "Closes J Z (D c.succ S.N)", "Closes J Z S.N", "Joined", G_),
    ("passing: a shape that jumps", "ContinuousAt S.h e ∧ Real3 (S.h e)", "ContinuousAt S.N e ∧ Real3 (S.h e)", "Joined", F_),
    ("passing: first slopes of the shape that jump", "Closes J Z (D c.succ fun z => S.h z i j) ∧ ∀ d", "Closes J Z (fun z => S.h z i j) ∧ ∀ d", "Joined", G_),
    ("passing: second slopes of the shape that jump", "Closes J Z (D c.succ (D d.succ fun z => S.h z i j))", "Closes J Z (D c.succ fun z => S.h z i j)", "Joined", G_),
    ("passing: a shape that changes as fast as it likes", "|D 0 (fun z => S.h z i j) e| ≤ B", "|D 1 (fun z => S.h z i j) e| ≤ B", "Joined", MOV),
    ("passing: a potential that jumps", "ContinuousAt S.F.y e ∧ ContinuousAt S.F.P e", "ContinuousAt S.N e ∧ ContinuousAt S.F.P e", "Joined", F_),
    ("passing: a flux that jumps", "ContinuousAt S.F.y e ∧ ContinuousAt S.F.P e", "ContinuousAt S.F.y e ∧ ContinuousAt S.F.y e", "Joined", F_),
    ("passing: a mean charge that jumps", "ContinuousAt S.F.kap e ∧ ContinuousAt S.F.mu e", "ContinuousAt S.F.kap e ∧ ContinuousAt S.F.kap e", "Joined", F_),
    ("passing: speeds that jump", "ContDiffAt ℝ 1 (S.F.v j) e", "ContDiffAt ℝ 0 (S.F.v j) e", "Joined", F_),
    ("passing: matter as fast as light", "D 0 (fun z => S.F.v j z b) e < S.N", "D 0 (fun z => S.F.v j z b) e ≤ S.N", "Joined", F_),
    ("passing: k_ij that jumps", "Closes J Z (fun z => S.bend z i j) ∧", "Closes J Z (fun z => S.h z i j) ∧", "Passes", G_),
    ("passing: slopes of k_ij that jump", "Closes J Z (D c.succ fun z => S.bend z i j)", "Closes J Z (D c.succ fun z => S.h z i j)", "Passes", G_),
    ("no limits at the moments", "Within { w with Lam := 0 } K A t S", "0 < A", "Inside", FORM),
    ("meeting: the usual bending too", "shape : ∀ e, e 0 = t → S'.h e = S.h e", "shape : ∀ e, e 0 = t → S'.usual e = S.usual e", "Meet", Y_),
    ("Y0: moments that pile up", *at("Y0", "IsOpen J → Apart J Z →", "IsOpen J → IsOpen J →"), "Y0", YY),
    ("Y0: moments taken away", *at("Y0", "Passes w K J (Z ∪ Z') A S", "Passes w K J (Z ∩ Z') A S"), "Y0", YY),
    ("Y1: moments that pile up", *at("Y1", "Apart J Z", "IsOpen J"), "Y1", Y_),
    ("Y1: told at a moment of Z", *at("Y1", "t ∈ J \\ Z", "t ∈ J"), "Y1", Y_),
    ("Y1: times with a gap", *at("Y1", "IsPreconnected J", "IsOpen J"), "Y1", Y_),
    ("Y1: charge without rest mass", *at("Y1", "Carried K B", "Stuff K A"), "Y1", Y_),
    ("Y1: a threshold with one continuous slope", *at("Y1", "ContDiffAt ℝ 2", "ContDiffAt ℝ 1"), "Y1", Y_),
    ("Y1: the second world need not close up in k_ij", *at("Y1", "Passes w K J Z A S'", "Joined w K J Z A S'"), "Y1", Y_),
    ("Y1: the second world need not be flat", *at("Y1", "Sheets K J S'", "Sheets K J S"), "Y1", Y_),
    ("Y1: only the shape alike at that moment", *at("Y1", "Look K t S S'", "(∀ e, e 0 = t → S'.h e = S.h e)"), "Y1", Y_),
    ("Y1: slices numbered alike at the one moment only", *at("Y1", "(∀ s ∈ J \\ Z, Pace A s S S')", "Pace A t S S'"), "Y1", Y_),
    ("Y1: within the limits at the one moment only", *at("Y1", "(∀ s ∈ J \\ Z, Within w K A s S)", "Within w K A t S"), "Y1", Y_),
    ("Y1: no limits at the moments", *at("Y1", "(∀ s ∈ J ∩ Z, Inside w K A s S)", "0 < A"), "Y1", Y_),
    ("Y1: one at the moments too", *at("Y1", "(∀ s ∈ J \\ Z, One w K s S S')", "(∀ s ∈ J, One w K s S S')"), "Y1", Y_),
    ("Y2: the first world need not close up in k_ij", *at("Y2", "Passes w K J Z A S → Passes", "Joined w K J Z A S → Passes"), "Y2", Y_),
    ("Y2: no limits at the moments", *at("Y2", "(∀ s ∈ J ∩ Z, Inside w K A s S)", "0 < A"), "Y2", Y_),
    ("Y3: at any distance", *at("Y3", "Close eta t S S'", "Pace A t S S'"), "Y3", YY),
    ("Y3: the wave not given", *at("Y3", "Wave t S S'", "LCC18.Box A t S S'"), "Y3", YY),
    ("Y3: the matter not given", *at("Y3", "Matter K t S S'", "LCC18.Box A t S S'"), "Y3", YY),
    ("Y3: told at a moment of the other world", *at("Y3", "t ∉ Z'", "t ∈ I"), "Y3", YY),
    ("Y3: moments of the other world that pile up", *at("Y3", "Apart I Z'", "IsOpen I"), "Y3", YY),
    ("Y3: within the limits at the one moment only", *at("Y3", "(∀ s ∈ I \\ (Z ∪ Z'), Within w K A s S)", "Within w K A t S"), "Y3", YY),
    ("G1: where k_ij closes up", *at("G1", "Joined w K J Z A S → Joined w K J Z A S'", "Passes w K J Z A S → Passes w K J Z A S'"), "G1", GA),
    ("G2: every motion passes", *at("G2", "Passes w K J Z A S → Motion w K J A S", "Motion w K J A S → Passes w K J Z A S"), "G2", GB),
    ]]
batches = []
def words(n): return re.sub(r"(?m)^open .*$", "", every[n].read_text())
for k, (FROZEN, _, a, b, name, target) in enumerate(changes):
    text = every[FROZEN].read_text(); assert text.count(a) == 1 and a != b, (text.count(a), a)
    d = top / f"changed{k}"; d.mkdir(); (d / (FROZEN + ".lean")).write_text(text.replace(a, b))
    files = {FROZEN: d / (FROZEN + ".lean"), **{n: every[n] for n in sorted(deep(target) | {target}) if n != FROZEN and FROZEN in deep(n) and (n == target or re.search(rf"\b{name}\b", words(n)))}}
    batches.append((d, [whole], files))
for FROZEN, a, b in (("LCC19_Statement", "LCC19, frozen statements", "LCC19, the frozen statements"), ("LCC19_Statement_2", "LCC19, second set of statements", "LCC19, the second set of statements")):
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
