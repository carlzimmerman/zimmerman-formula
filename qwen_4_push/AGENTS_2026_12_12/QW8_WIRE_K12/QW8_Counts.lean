/-
# QW8_WIRE_K12 — QW8_Counts.lean : the audit commands (counts and the environment axiom walk)

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12`, qwen_4_push wave 2026-12-12.
**Information only: this module adopts nothing and changes no gate word.**
kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

Three commands, used by the audit module and the twins:

  * `#premises id` — walks the constant's TYPE telescope and prints the number of EXPLICIT
    binders (binder info `.default`) and of implicit ones. Explicit binders are the premises in
    the sense of `QW6_MASTER_CERT/REPORT.md` (the fitted parameters `Lam kappa share` count as
    three; the data binders `{Qm Cm} {eta u1 u2}` are implicit data and are counted separately).
  * `#conjuncts id` — counts the top-level `And` nodes of the conclusion (after stripping the
    type telescope). QW6's master is 25; the wired variant is 26.
  * `#audit_axioms NS` — walks the environment over the namespace `NS` and reports `collectAxioms`
    for EVERY theorem under it, so no theorem can hide from the axiom gate.

No theorem of this file is part of the certificate; the commands only read the environment.
-/
import Lean

open Lean Elab Command

/-- `#premises id`: explicit (premise) and implicit (data) binders of the constant's type. -/
elab "#premises " id:ident : command => do
  let env ← getEnv
  let some ci := env.find? id.getId | throwError "unknown identifier '{id.getId}'"
  let rec go (fuel : Nat) (t : Expr) (expl impl : Nat) : Nat × Nat :=
    match fuel with
    | 0 => (expl, impl)
    | n + 1 =>
      match t with
      | .forallE _ _ b bi =>
        match bi with
        | .default => go n b (expl + 1) impl
        | _ => go n b expl (impl + 1)
      | _ => (expl, impl)
  let (e, i) := go 256 ci.type 0 0
  logInfo m!"PREMISES {id.getId} explicit {e} implicit {i}"

/-- `#conjuncts id`: the number of top-level conjuncts (leaves of the `And` tree) of the
conclusion of the constant's type. -/
elab "#conjuncts " id:ident : command => do
  let env ← getEnv
  let some ci := env.find? id.getId | throwError "unknown identifier '{id.getId}'"
  let rec strip (fuel : Nat) (t : Expr) : Expr :=
    match fuel with
    | 0 => t
    | n + 1 =>
      match t with
      | .forallE _ _ b _ => strip n b
      | _ => t
  let rec leaves (fuel : Nat) (t : Expr) : Nat :=
    match fuel with
    | 0 => 0
    | n + 1 =>
      match t with
      | .app f b =>
        match f with
        | .app (.const ``And _) a => leaves n a + leaves n b
        | _ => 1
      | _ => 1
  let body := strip 256 ci.type
  let n :=
    match body with
    | .app (.app (.const ``And _) _) _ => leaves 256 body
    | _ => 0
  logInfo m!"CONJUNCTS {id.getId} top-level {n}"

/-- `#mark name`: prints a `MARK <name>` line, so a capture can be split into segments. -/
elab "#mark " id:ident : command => logInfo m!"MARK {id.getId}"

/-- `#audit_axioms NS`: `collectAxioms` for every theorem whose name is prefixed by `NS`. -/
elab "#audit_axioms " pre:ident : command => do
  let env ← getEnv
  let p := pre.getId
  let mut names : Array Name := #[]
  for (n, ci) in env.constants.toList do
    if p.isPrefixOf n && !n.isInternal then
      match ci with
      | .thmInfo _ => names := names.push n
      | _ => pure ()
  let sorted := names.qsort (fun a b => Name.lt a b)
  let mut bad : Nat := 0
  for n in sorted do
    let ax ← liftCoreM (collectAxioms n)
    let axs := (ax.qsort (fun a b => Name.lt a b)).toList
    let good := axs.all (fun a => a == ``propext || a == ``Classical.choice || a == ``Quot.sound)
    if !good then bad := bad + 1
    logInfo m!"{n} : {axs}{if good then "" else "  <-- NON-STANDARD"}"
  logInfo m!"AUDIT {p}: theorems {sorted.size}, non-standard {toString bad}"

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
