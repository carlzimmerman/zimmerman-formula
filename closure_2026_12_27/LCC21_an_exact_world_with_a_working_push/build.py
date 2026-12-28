#!/usr/bin/env python3
"""Compiles LCC21 and every file it rests on (LCC1 to LCC6, LCC8 to LCC13, LCC15, LCC18 and LCC19, as far as they are used) from source into a new empty folder and judges LCC21. Usage: python3 -I build.py [folder with the Lean packages] [files at a time, 3] [a folder in which to keep the compiled files]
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
    "LCC21_Statement": ("88ae2e010f", "ed8f2fa8e030a681732d99d516a71b99189af3e7df8d4190230ca4d0400c5b55")}
TARGETS = [(f"w{n}", f"W{n}") for n in (1, 2, 3)] + [(f"not_f{n}", f"¬ F{n}") for n in (1, 2, 3)]
BESIDE = ["ways_meant", "flat_price", "w1_pays"]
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
WRONG, HOLES = 35, 2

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

# 1. everything LCC21 rests on, from source
ok, count = True, 0
mathlib = kit / ".lake/packages/mathlib"
def git(*a): return subprocess.run(["git", "-C", str(mathlib), *a], capture_output=True, text=True).stdout.strip()
version, head, touched = subprocess.run([lean, "--version"], capture_output=True, text=True).stdout.strip(), git("rev-parse", "HEAD"), git("status", "--porcelain", "--untracked-files=no")
fine = PIN[0] in version and head == PIN[1] and not touched; ok &= fine
print(version); print(f"Mathlib {head}{'' if not touched else ', CHANGED'}: {'both as pinned' if fine else 'NOT as pinned'}")
for n, (c, h) in MEANING.items():
    same = hashlib.sha256(every[n].read_bytes()).hexdigest() == h
    print(f"{n}: {f'as committed in {c}, byte for byte' if same else 'NOT the committed text'}"); ok &= same
src = {n: every[n] for n in sorted(set().union(*[{n} | deep(n) for n in every if n.startswith("LCC21_")]))}
check = top / "check"; check.mkdir(); every["LCC21_CHECK"] = src["LCC21_CHECK"] = check / "LCC21_CHECK.lean"
long = lambda t: re.sub(r"\b([WF]\d+)\b", r"LCC21.\1", t)
src["LCC21_CHECK"].write_text("import LCC21_Beside\n" + "".join(f"example : {long(t)} := LCC21.{p}\n" for p, t in TARGETS) + "".join(f"#print axioms LCC21.{p}\n" for p in [p for p, _ in TARGETS] + BESIDE)
    + WHERE.replace("GOALS", ", ".join("``" + long(t).replace("¬ ", "") for _, t in TARGETS)))
whole = top / "whole"; whole.mkdir()
got = {n: v for (_, n), v in compile_all([(whole, [], src)]).items()}
for f in src:
    if f.endswith("_MUTATE"): continue
    s = sum("sorry" in l for l in got[f][1].splitlines()); count += 1
    print(f"{f}: exit {got[f][0]}, lines with sorry {s}"); ok &= got[f][0] == 0 and s == 0
lines = re.sub(r",\n\s*", ", ", got["LCC21_CHECK"][1]).splitlines()
good = [p for p, _ in TARGETS if f"'LCC21.{p}' {AX}" in lines]
print(f"LCC21: {len(good)} of {len(TARGETS)} targets proved as frozen, each on the three standard axioms alone"); ok &= len(good) == len(TARGETS)
near = [p for p in BESIDE if f"'LCC21.{p}' {AX}" in lines]; ok &= len(near) == len(BESIDE)
print(f"LCC21: {len(near)} of {len(BESIDE)} theorems beside the frozen text on the same three axioms")
said = re.search(r"meaning written in: (.*)", got["LCC21_CHECK"][1]); fine = bool(said) and set(said[1].split()) == set(MEANING); ok &= fine
print(f"Lean says that the meaning of the {len(TARGETS)} statements is written in {len(said[1].split()) if said else 0} files: {'the ones above, no other' if fine else 'NOT the ones above'}")
code, m = got["LCC21_MUTATE"]; bad, hole = len(re.findall(r"error: (?:Type|Application type) mismatch", m)), m.count("sorryAx")
print(f"LCC21: wrong proofs refused {bad} of {WRONG}, hole seen {hole} of {HOLES}"); ok &= bad == WRONG and hole == HOLES and code != 0

# 2. one place of the frozen text changed at a time: (what, words, new words, the changed name, the file that must be refused)
text = every["LCC21_Statement"].read_text()
def at(name, a, b):
    """the whole statement `name`, and the same with b for a, which stands in it once"""
    body = text[text.index(f"def {name} : Prop"):].split("\n\n")[0]; assert body.count(a) == 1, (name, a, body.count(a))
    return body, body.replace(a, b)
WORLD, LIMITS, COST, REST = "LCC21_World11", "LCC21_W2", "LCC21_W3", "LCC21_F1"
changes = [
    ("at rest: the same at all places, not at all times", "e 1 = e' 1 → S.N e = S.N e'", "e 0 = e' 0 → S.N e = S.N e'", "Rests", WORLD),
    ("at rest: no lengths along the axes", "i ≠ j → S.h e i j = 0", "i = j → S.h e i j = 0", "Rests", WORLD),
    ("at rest: a clock that stands still", "helper : ∀ e, S.l e = 0", "helper : ∀ e, S.N e = 0", "Rests", WORLD),
    ("at rest: nothing runs along e 2", "S.F.v j e = e 0 • u j ∧ u j 0 = 0", "S.F.v j e = e 0 • u j ∧ u j 1 = 0", "Rests", WORLD),
    ("the world: Lambda zero", "law : w.c = c ∧ w.lam = 0", "law : w.c = c ∧ w.Lam = 0", "Held", WORLD),
    ("the world: matter that fits half the box", "stuff : Stuff K (2 * Real.pi)", "stuff : Stuff K Real.pi", "Held", WORLD),
    ("the world: half the box glued", "motion : LCC13.Motion w K univ (2 * Real.pi) S", "motion : LCC13.Motion w K univ Real.pi S", "Held", WORLD),
    ("the world: thicker layers", "acts : ∀ e, Acts w S e ↔ 4 * Real.cos (e 1) ^ 2 < 1", "acts : ∀ e, Acts w S e ↔ 4 * Real.cos (e 1) ^ 2 < 2", "Held", WORLD),
    ("the world: the push acts at the layers' edges too", "acts : ∀ e, Acts w S e ↔ 4 * Real.cos (e 1) ^ 2 < 1", "acts : ∀ e, Acts w S e ↔ 4 * Real.cos (e 1) ^ 2 ≤ 1", "Held", WORLD),
    ("the world: the second kind rests", "body : u 0 = 0", "body : u 1 = 0", "Held", WORLD),
    ("the world: the resting kind without rest mass", "∀ x, 0 < (K 0).M x ∧ 0 < (K 0).m x", "∀ x, (K 0).M x = 0 ∧ 0 < (K 0).m x", "Held", WORLD),
    ("the world: a pull along the sheets", "pulls : ∀ e, Acts w S e → D 1 S.N e ≠ 0", "pulls : ∀ e, Acts w S e → D 2 S.N e ≠ 0", "Held", WORLD),
    ("the world: a pull everywhere", "pulls : ∀ e, Acts w S e → D 1 S.N e ≠ 0", "pulls : ∀ e, True → D 1 S.N e ≠ 0", "Held", WORLD),
    ("the world: the push with gravity, not against it", "(K 0).M (place e) * D 1 S.N e + (K 0).m (place e) * D 1 S.Y e = 0", "(K 0).M (place e) * D 1 S.N e - (K 0).m (place e) * D 1 S.Y e = 0", "Held", WORLD),
    ("the world: the push without the clock's rate", "(K 0).m (place e) * D 1 S.Y e = 0", "(K 0).m (place e) * D 1 S.F.y e = 0", "Held", WORLD),
    ("the world: kap itself the same everywhere", "even : ∀ e e', S.N e * S.F.kap e = S.N e' * S.F.kap e'", "even : ∀ e e', S.F.kap e = S.F.kap e'", "Held", WORLD),
    ("the world: streams that do not run against each other", "∧ u 2 = -u 1 ∧", "∧ u 2 = u 1 ∧", "Held", WORLD),
    ("the world: streams of another pace", "ways : ∃ r > 0,", "ways : ∃ r > 1,", "Held", WORLD),
    ("the world: weaker streams", "(K j.succ).M x ≤ om * (K 0).M x", "(K j.succ).M x ≤ om ^ 3 * (K 0).M x", "Held", WORLD),
    ("the world: streams with less calm charge", "(K j.succ).m x ≤ om * (K 0).m x", "(K j.succ).m x ≤ om ^ 3 * (K 0).m x", "Held", WORLD),
    ("the world: streams outside the layers", "(4 * Real.cos (x 0) ^ 2 < 1 → 0 < (K j.succ).M x)", "(4 * Real.cos (x 0) ^ 2 < 2 → 0 < (K j.succ).M x)", "Held", WORLD),
    ("the world: no streams at all", "(1 ≤ 4 * Real.cos (x 0) ^ 2 → (K j.succ).M x = 0", "(0 ≤ 4 * Real.cos (x 0) ^ 2 → (K j.succ).M x = 0", "Held", WORLD),
    ("the world: flatter than it is", "S.N e ≤ (1 + om) * L", "S.N e ≤ (1 + om / 4) * L", "Held", WORLD),
    ("the world: deeper than it is", "deep : ∃ e e', (1 + om / 3) * S.N e ≤ S.N e'", "deep : ∃ e e', (1 + om) * S.N e ≤ S.N e'", "Held", WORLD),
    ("the world: another value of the threshold", "reads : ∀ e, w.thr (S.F.mu e) = c.D0", "reads : ∀ e, w.thr (S.F.mu e) = 2 * c.D0", "Held", WORLD),
    ("the world: the threshold reads twice the mean charge", "S.F.mu e = charge K (2 * Real.pi) (e 0) S", "S.F.mu e = 2 * charge K (2 * Real.pi) (e 0) S", "Held", WORLD),
    ("the world: Lambda above zero", "below : w.Lam < 0", "below : 0 < w.Lam", "Held", WORLD),
    ("the world: a threshold steeper still", "steep : ∀ e, w.thr (S.F.mu e) / om ^ 2 ≤", "steep : ∀ e, w.thr (S.F.mu e) / om ^ 3 ≤", "Held", WORLD),
    ("the world: a threshold as in proportion at the most", "steep : ∀ e, w.thr (S.F.mu e) / om ^ 2 ≤ S.F.mu e * deriv w.thr (S.F.mu e)", "steep : ∀ e, S.F.mu e * deriv w.thr (S.F.mu e) ≤ w.thr (S.F.mu e)", "Held", WORLD),
    ("W1: ten times as deep", *at("W1", "om ≤ 1 / 1000", "om ≤ 1 / 100"), "W1", WORLD),
    ("W1: no depth", *at("W1", "0 < om", "0 ≤ om"), "W1", WORLD),
    ("W1: one law for all depths", *at("W1", "∀ (c : Par) (om : ℝ), 0 < om → om ≤ 1 / 1000 → ∃ (w : Law)", "∀ (c : Par), ∃ (w : Law), ∀ (om : ℝ), 0 < om → om ≤ 1 / 1000 → ∃"), "W1", WORLD),
    ("W2: eps up to 2", *at("W2", "c.eps ≤ 1", "c.eps ≤ 2"), "W2", LIMITS),
    ("W2: numbered at any pace", *at("W2", "Pace (2 * Real.pi) t S S' →", "0 < Real.pi →"), "W2", LIMITS),
    ("W2: only the shape alike", *at("W2", "Same t S S' →", "(∀ e, e 0 = t → S'.h e = S.h e) →"), "W2", LIMITS),
    ("W2: a world that the action need not allow", *at("W2", "LCC13.Motion w K J (2 * Real.pi) S' →", "Stuff K (2 * Real.pi) →"), "W2", LIMITS),
    ("W2: the same clock's rate at all moments", *at("W2", "Told w t S S' ∧", "(∀ e, S'.N e = S.N e) ∧"), "W2", LIMITS),
    ("W3: Lambda up to 1", *at("W3", "w.Lam ≤ 0 →", "w.Lam ≤ 1 →"), "W3", COST),
    ("W3: a spreading that changes with time", *at("W3", "D 0 S.grow e = 0", "D 1 S.grow e = 0"), "W3", COST),
    ("W3 (a): no acting push asked for", *at("W3", "((∃ e, e 0 = t ∧ Acts w S e) →", "(0 < A →"), "W3", COST),
    ("W3 (a): the power 1", *at("W3", "2 * w.thr (S.F.mu e) < 3 *", "3 * w.thr (S.F.mu e) < 3 *"), "W3", COST),
    ("W3 (b): a threshold in proportion to the mean charge", *at("W3", "w.thr m ^ 2 = a + b * m)", "w.thr m ^ 2 = a + b * m ^ 2)"), "W3", COST),
    ("W3 (b): a mean charge of any sign", *at("W3", "(∀ e, e 0 = t → 0 < S.F.mu e) →", "0 < A →"), "W3", COST),
    ("W3 (b): at all moments", *at("W3", "→ ∀ e, e 0 = t → ¬ Acts w S e", "→ ∀ e, ¬ Acts w S e"), "W3", COST),
    ("F1 for Lambda above zero (it is true then)", *at("F1", "Rests S u →", "Rests S u → 0 < w.Lam →"), "F1", REST),
    ("F2: the push acts somewhere (it is true then)", *at("F2", "∀ e, e 0 = t → Acts w S e", "∃ e, e 0 = t ∧ Acts w S e"), "F2", COST),
    ("F3: a threshold that does not fall (it is true then)", *at("F3", "(∀ m m', w.thr m = w.thr m')", "(∀ m m', m ≤ m' → w.thr m ≤ w.thr m')"), "F3", COST),
    ("F3: Lambda above zero", *at("F3", "w.Lam ≤ 0", "0 < w.Lam"), "F3", COST),
]
changes = [("LCC21_Statement", *c) for c in changes]
batches = []
def words(n): return re.sub(r"(?m)^open .*$", "", every[n].read_text())
for k, (FROZEN, _, a, b, name, target) in enumerate(changes):
    text = every[FROZEN].read_text(); assert text.count(a) == 1 and a != b, (text.count(a), a)
    d = top / f"changed{k}"; d.mkdir(); (d / (FROZEN + ".lean")).write_text(text.replace(a, b))
    files = {FROZEN: d / (FROZEN + ".lean"), **{n: every[n] for n in sorted(deep(target) | {target}) if n != FROZEN and FROZEN in deep(n) and (n == target or re.search(rf"\b{name}\b", words(n)))}}
    batches.append((d, [whole], files))
for FROZEN, a, b in (("LCC21_Statement", "LCC21, frozen statements", "LCC21, the frozen statements"),):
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
