#!/usr/bin/env python3
"""Compiles LCC23 and every file it rests on (earlier LCC lanes, as far as they are used) from source into a new empty folder and judges LCC23. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3] [a folder in which to keep the compiled files]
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
    "LCC19_Statement": ("0210c25968", "8eeb845bddff6e27b1cdcfc4ca7c791551bc2c21ea3be506e064da141105e2f7"),
    "LCC22_Statement": ("a960e3268b", "ee5aa3466cbcbfd7566407633d10133d03e32f509ef3bc779e549ffeb62a8ea7"),
    "LCC23_Statement": ("9c7b06bc70", "9e071fc3d3472abc865b19340df3afcd85e9bd80df210a0aa6548b21c0886a0c")}
TARGETS = [("W1_holds", "W1"), ("W2_holds", "W2"), ("F1_false", "¬ F1"), ("F2_false", "¬ F2")]
BESIDE = ["ball_steady", "parts_ex", "fit_ex", "galaxy", "not_exact"]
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
WRONG, HOLES = 49, 2

def needs(text): return [i for i in re.findall(r"^import (\S+)", text, re.M) if i.startswith("LCC")]

# every file of the lanes below this one
root = here.parent.parent
folders = sorted((root / "closure_2026_12_24").glob("LCC[1-6]_*")) + sorted((root / "closure_2026_12_25").glob("LCC[89]_*")) + sorted((root / "closure_2026_12_26").glob("LCC1[0123589]_*")) + sorted((root / "closure_2026_12_27").glob("LCC2[01]_*")) + sorted((root / "closure_2026_12_28").glob("LCC22_*")) + [here]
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

# 1. everything LCC23 rests on, from source
ok, count = True, 0
mathlib = kit / ".lake/packages/mathlib"
def git(*a): return subprocess.run(["git", "-C", str(mathlib), *a], capture_output=True, text=True).stdout.strip()
version, head, touched = subprocess.run([lean, "--version"], capture_output=True, text=True).stdout.strip(), git("rev-parse", "HEAD"), git("status", "--porcelain", "--untracked-files=no")
fine = PIN[0] in version and head == PIN[1] and not touched; ok &= fine
print(version); print(f"Mathlib {head}{'' if not touched else ', CHANGED'}: {'both as pinned' if fine else 'NOT as pinned'}")
for n, (c, h) in MEANING.items():
    same = hashlib.sha256(every[n].read_bytes()).hexdigest() == h
    print(f"{n}: {f'as committed in {c}, byte for byte' if same else 'NOT the committed text'}"); ok &= same
src = {n: every[n] for n in sorted(set().union(*[{n} | deep(n) for n in every if n.startswith("LCC23_")]))}
check = top / "check"; check.mkdir(); every["LCC23_CHECK"] = src["LCC23_CHECK"] = check / "LCC23_CHECK.lean"
long = lambda t: re.sub(r"\b([WF]\d+)\b", r"LCC23.\1", t)
src["LCC23_CHECK"].write_text("import LCC23_All\n" + "".join(f"example : {long(t)} := LCC23.{p}\n" for p, t in TARGETS) + "".join(f"#print axioms LCC23.{p}\n" for p in [p for p, _ in TARGETS] + BESIDE)
    + WHERE.replace("GOALS", ", ".join("``" + long(t).replace("¬ ", "") for _, t in TARGETS)))
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
lines = re.sub(r",\n\s*", ", ", got["LCC23_CHECK"][1]).splitlines()
good = [p for p, _ in TARGETS if f"'LCC23.{p}' {AX}" in lines]
print(f"LCC23: {len(good)} of {len(TARGETS)} targets proved as frozen, each on the three standard axioms alone"); ok &= len(good) == len(TARGETS)
near = [p for p in BESIDE if f"'LCC23.{p}' {AX}" in lines]; ok &= len(near) == len(BESIDE)
print(f"LCC23: {len(near)} of {len(BESIDE)} theorems beside the frozen text on the same three axioms")
said = re.search(r"meaning written in: (.*)", got["LCC23_CHECK"][1]); fine = bool(said) and set(said[1].split()) == set(MEANING); ok &= fine
print(f"Lean says that the meaning of the {len(TARGETS)} statements is written in {len(said[1].split()) if said else 0} files: {'the ones above, no other' if fine else 'NOT the ones above'}")
code, m = got["LCC23_MUTATE"]; bad, hole = len(re.findall(r"error: (?:Type|Application type) mismatch", m)), m.count("sorryAx")
print(f"LCC23: wrong proofs refused {bad} of {WRONG}, hole seen {hole} of {HOLES}"); ok &= bad == WRONG and hole == HOLES and code != 0

# 2. one place of the frozen text changed at a time: (what, words, new words, the changed name, the file that must be refused)
text = every["LCC23_Statement"].read_text()
def at(name, a, b):
    """the whole statement `name`, and the same with b for a, which stands in it once"""
    body = text[text.index(f"def {name} : Prop"):].split("\n\n")[0]; assert body.count(a) == 1, (name, a, body.count(a))
    return body, body.replace(a, b)
WORLD, ENDS = "LCC23_World", "LCC23_Targets"
changes = [
    ("area radius: with the square of the rods", ": ℝ := r * b.B r", ": ℝ := r * b.B r ^ 2", "area", WORLD),
    ("speed: its square taken for it", "√(r * deriv b.N r / b.N r / (1 + r * deriv b.B r / b.B r))", "(r * deriv b.N r / b.N r / (1 + r * deriv b.B r / b.B r))", "circ", WORLD),
    ("the world: a helper that is not zero", "allowed : LCC12.Steady w b.stuff univ b.story.F b.story.l", "allowed : LCC12.Steady w b.stuff univ b.story.F (fun _ => EuclideanSpace.single (0 : Fin 3) (1 : ℝ))", "Galaxy", WORLD),
    ("the world: the threshold reads twice the number", "reads : b.mu = mu0", "reads : b.mu = 2 * mu0", "Galaxy", WORLD),
    ("the world: clocks faster than far away", "∀ r, 0 < b.N r ∧ 0 < b.B r", "∀ r, 1 < b.N r ∧ 0 < b.B r", "Galaxy", WORLD),
    ("the world: a slope at the centre too", "slopes : (∀ r, 0 < r → ContDiffAt ℝ 1 b.N r", "slopes : (∀ r, 0 ≤ r → ContDiffAt ℝ 1 b.N r", "Galaxy", WORLD),
    ("the world: two slopes, not one", "slopes : (∀ r, 0 < r → ContDiffAt ℝ 1 b.N r", "slopes : (∀ r, 0 < r → ContDiffAt ℝ 2 b.N r", "Galaxy", WORLD),
    ("the edges: the halo starts within the core", "0 < R1 ∧ R1 < R2 ∧", "0 < R1 ∧ R2 < R1 ∧", "Galaxy", WORLD),
    ("the edges: the push ends within the halo", "R2 < R3 ∧ R3 < R4", "R2 < R3 ∧ R4 < R3", "Galaxy", WORLD),
    ("the sizes: a core twice as large", "w.c.a0 * area b R1 = c1", "w.c.a0 * area b R1 = 2 * c1", "Galaxy", WORLD),
    ("the sizes: a gap of a tenth of the core", "area b R2 ≤ 5 / 4 * area b R1", "area b R2 ≤ 11 / 10 * area b R1", "Galaxy", WORLD),
    ("the sizes: the push ends at the halo's edge", "w.thr mu0 * area b R4 ^ 2 ≤ area b R3 ^ 2", "area b R4 ^ 2 ≤ area b R3 ^ 2", "Galaxy", WORLD),
    ("the core: matter at the centre too", "∀ r, 0 < r → r ≤ R1 → 0 < b.m r", "∀ r, 0 ≤ r → r ≤ R1 → 0 < b.m r", "Galaxy", WORLD),
    ("the core: three times the charge", "b.M r = 2 * b.m r", "b.M r = 3 * b.m r", "Galaxy", WORLD),
    ("the gap: from the core's own edge on", "∀ r, R1 < r → r < R2 →", "∀ r, R1 ≤ r → r < R2 →", "Galaxy", WORLD),
    ("the halo: from the core on", "∀ r, R2 ≤ r → r ≤ R3 → 0 < b.m r ∧ b.M r = b.m r", "∀ r, R1 ≤ r → r ≤ R3 → 0 < b.m r ∧ b.M r = b.m r", "Galaxy", WORLD),
    ("the halo: more rest mass than charge", "∀ r, R2 ≤ r → r ≤ R3 → 0 < b.m r ∧ b.M r = b.m r", "∀ r, R2 ≤ r → r ≤ R3 → 0 < b.m r ∧ b.m r < b.M r", "Galaxy", WORLD),
    ("no matter from the halo's inner edge on", "outside : ∀ r, R3 < r →", "outside : ∀ r, R2 < r →", "Galaxy", WORLD),
    ("the matter: no jump at the centre", "ContinuousOn b.m (Ioc 0 R1)", "ContinuousOn b.m (Icc 0 R1)", "Galaxy", WORLD),
    ("the matter: a density with an upper limit", "r * b.M r ≤ C", "b.M r ≤ C", "Galaxy", WORLD),
    ("the push acts at the centre too", "Acts w b.story e ↔ 0 < far e ∧ far e < R4", "Acts w b.story e ↔ far e < R4", "Galaxy", WORLD),
    ("the push acts out to the halo's edge alone", "Acts w b.story e ↔ 0 < far e ∧ far e < R4", "Acts w b.story e ↔ 0 < far e ∧ far e < R3", "Galaxy", WORLD),
    ("the push on the rest mass, the pull on the charge", "b.M r * b.pull r = b.m r * b.push r", "b.M r * b.push r = b.m r * b.pull r", "Galaxy", WORLD),
    ("the push: strong out to its very end", "∀ r, 0 < r → r ≤ R3 → w.c.a0 * w.thr mu0 / (1 - w.thr mu0) ≤ b.push r", "∀ r, 0 < r → r ≤ R4 → w.c.a0 * w.thr mu0 / (1 - w.thr mu0) ≤ b.push r", "Galaxy", WORLD),
    ("the push: 3.1 a0 in the core", "29 / 10 * w.c.a0 ≤ b.push r", "31 / 10 * w.c.a0 ≤ b.push r", "Galaxy", WORLD),
    ("the halo's start: a pull above 1.1 a0", "9 / 10 * w.c.a0 ≤ b.pull R2", "11 / 10 * w.c.a0 < b.pull R2", "Galaxy", WORLD),
    ("the halo's pull: at most 0.9 a0", "b.pull r ≤ 11 / 10 * w.c.a0", "b.pull r ≤ 9 / 10 * w.c.a0", "Galaxy", WORLD),
    ("the mass in the middle: all its rest mass", "4 * Real.pi * r ^ 2 * (b.M r - b.m r)", "4 * Real.pi * r ^ 2 * b.M r", "Galaxy", WORLD),
    ("the mass in the middle: less of it", "w.c.a0 * (w.c.G * Mc) ≤ 9 / 10 * c1 ^ 2", "w.c.a0 * (w.c.G * Mc) ≤ 7 / 10 * c1 ^ 2", "Galaxy", WORLD),
    ("the law of galaxies: without eps", "law : ∀ r, R2 ≤ r → r ≤ R3 → |b.pull r ^ 2 / (w.c.a0 + b.pull r) - w.c.eps * b.pull r - ", "law : ∀ r, R2 ≤ r → r ≤ R3 → |b.pull r ^ 2 / (w.c.a0 + b.pull r) - ", "Galaxy", WORLD),
    ("the law of galaxies: Newton's in its place", "law : ∀ r, R2 ≤ r → r ≤ R3 → |b.pull r ^ 2 / (w.c.a0 + b.pull r) - w.c.eps * b.pull r - ", "law : ∀ r, R2 ≤ r → r ≤ R3 → |b.pull r - ", "Galaxy", WORLD),
    ("the law of galaxies: with no error", "≤ 2 * w.c.a0 ^ 2 * area b r", "≤ 0 * w.c.a0 ^ 2 * area b r", "Galaxy", WORLD),
    ("the speeds: without the pull's share", "6 / 5 * (w.c.G * Mc * (w.c.a0 + b.pull r))", "6 / 5 * (w.c.G * Mc * w.c.a0)", "Galaxy", WORLD),
    ("outside: no mass seen", "alone : 0 < mass ∧", "alone : mass = 0 ∧", "Galaxy", WORLD),
    ("outside: Schwarzschild's metric from the halo's edge on", "∀ r, R4 ≤ r → b.N r =", "∀ r, R3 ≤ r → b.N r =", "Galaxy", WORLD),
    ("outside: another power of the rods", "b.B r = (1 + mass / (2 * r)) ^ 2", "b.B r = (1 + mass / (2 * r)) ^ 4", "Galaxy", WORLD),
    ("outside: a potential", "∧ b.y r = 0", "∧ b.y r = 1", "Galaxy", WORLD),
    ("W1: a threshold up to 1/2", *at("W1", "w.thr mu0 ≤ 1 / 8", "w.thr mu0 ≤ 1 / 2"), "W1", ENDS),
    ("W1: eps up to the threshold", *at("W1", "8 * w.c.eps ≤ w.thr mu0", "w.c.eps ≤ w.thr mu0"), "W1", ENDS),
    ("W1: no core", *at("W1", "0 < c1", "0 ≤ c1"), "W1", ENDS),
    ("W1: a halo that starts at the core", *at("W1", "5 / 4 * c1 < c3", "c1 < c3"), "W1", ENDS),
    ("W1: a halo twice as far out", *at("W1", "w.thr mu0 * c3 ≤ 4 / 5 * c1", "w.thr mu0 * c3 ≤ 8 / 5 * c1"), "W1", ENDS),
    ("W1: a halo near the length c^2/a0", *at("W1", "c3 ≤ w.thr mu0 ^ 2 / 100", "c3 ≤ w.thr mu0"), "W1", ENDS),
    ("W1: Lambda above zero let in", *at("W1", "w.Lam = 0", "0 ≤ w.Lam"), "W1", ENDS),
    ("W1: a threshold rule without a slope", *at("W1", "ContDiffAt ℝ 1 w.thr mu0", "ContinuousAt w.thr mu0"), "W1", ENDS),
    ("W2: a halo out to twenty cores", *at("W2", "c3 ≤ 10 * c1", "c3 ≤ 20 * c1"), "W2", ENDS),
    ("W2: the threshold itself a constant plus a multiple", *at("W2", "w.thr x ^ 2 = p + q * x", "w.thr x = p + q * x"), "W2", ENDS),
    ("W2: Lambda above zero", *at("W2", "w.Lam = 0", "0 < w.Lam"), "W2", ENDS),
    ("W2: speeds within a tenth of each other", *at("W2", "circ b r ≤ 13 / 10 * circ b s", "circ b r ≤ 11 / 10 * circ b s"), "W2", ENDS),
    ("F1: a limit of four a0 (it stays open)", *at("F1", "b.push r ≤ w.c.a0 * w.thr b.mu / (1 - w.thr b.mu)", "b.push r ≤ 4 * w.c.a0"), "F1", ENDS),
    ("F2: the error let in (it is true then)", *at("F2", "- w.c.eps * b.pull r = w.c.G * Mc / area b r ^ 2", "- w.c.eps * b.pull r ≤ w.c.G * Mc / area b r ^ 2 + 2 * w.c.a0 ^ 2 * area b r"), "F2", ENDS),
]
changes = [("LCC23_Statement", *c) for c in changes]
CONTROL = '/-- the area radius at distance r: the girth of the sphere there over 2 pi -/'
batches = []
def words(n): return re.sub(r"(?m)^open .*$", "", every[n].read_text())
for k, (FROZEN, _, a, b, name, target) in enumerate(changes):
    text = every[FROZEN].read_text(); assert text.count(a) == 1 and a != b, (text.count(a), a)
    d = top / f"changed{k}"; d.mkdir(); (d / (FROZEN + ".lean")).write_text(text.replace(a, b))
    files = {FROZEN: d / (FROZEN + ".lean"), **{n: every[n] for n in sorted(deep(target) | {target}) if n != FROZEN and FROZEN in deep(n) and (n == target or re.search(rf"\b{name}\b", words(n)))}}
    batches.append((d, [whole], files))
for FROZEN, a, b in (("LCC23_Statement", CONTROL, CONTROL.replace(" ", "  ", 1)),):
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
