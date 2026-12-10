#!/usr/bin/env python3
"""DRV1: classify the record's existing Lean certificates in fable_independent_2026/lean_2026 (all .lean files outside
.lake and DRV1) as real proofs or numeric spot checks. A syntactic classifier, stated as such:

  per theorem / lemma / example:
    GENERAL  the statement has variable binders before its top-level ':' (a claim for all values of its variables;
             proved by real analysis or algebra over Mathlib's reals)
    CLOSED   no binders: a claim about specific numbers or literals (a numeric spot check, or a fixed finite fact)
  per file flags: native_decide, decide, #eval, sorry, admit, axiom declarations.

A file is labelled
  REAL-PROOF      >= 1 GENERAL theorem and no sorry / admit / native_decide
  NUMERIC-ONLY    only CLOSED statements (spot checks), or #eval with no GENERAL theorem
  MIXED           GENERAL and CLOSED theorems, no sorry / native_decide
  UNSOUND-FLAG    sorry / admit present, or native_decide (trusts the compiler), or an `axiom` declaration
                  (axioms are listed; some are named physics premises, which is legitimate but must be read)
Output: drv1_cert_inventory.tsv (one row per file) and drv1_cert_inventory.out (summary + the files DRV1 reuses).
"""
import os, re, collections

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.abspath(os.path.join(HERE, "..", "..", "fable_independent_2026", "lean_2026"))

REUSED = {  # source file -> DRV1 theorem(s) that re-prove it
    "ChainCert/Action.lean": "Law.flux_from_F (aqual_momentum), Field.gauss_form, Field.spherical_law (spherical_kernel)",
    "ChainCert/Gauss.lean": "Field.gauss_flux_deriv",
    "ChainCert/Certificates.lean": "Scale.btfr (C2_deep_mond_flat_speed), Scale.dim_unique (C1_a0_form_iff)",
    "ChainCert/Footing.lean": "Scale.Zfoot_eq (footing_Z_factor)",
    "ChainCert/Chain.lean": "Scale.a0_const (a0_flat)",
    "L279_lensing_algebra.lean": "Lensing.lensing_equals_dynamics",
    "L280_alpha_ppn.lean": "Solar.alpha1_clock, alpha2_clock, alpha2_zero_locus",
    "L297_complete_action.lean": "Cosmo.Y_gating",
    "QX17B_field_equations.lean": "Law (mu = x/(1+x), cf. mu_from_P), Cosmo.frw_dust_QX17B, ac2q_frw_stress_zero",
    "L283_frw_dust.lean": "read; not needed (its stiff/radiation corrections belong to other carriers)",
    "L341_frw_certificates.lean": "read; floor_is_dS_unruh is the a0 = cH/Z identity, superseded by Scale.a0_alt_general",
    "FRW_correction.lean": "read; not on form B's spine (legacy-vs-corrected stress of another sector)",
    "KM_khronon_momentum.lean": "read; K7 gamma = 1 / K8 beta = 1 are aether-sector PPN algebra (G3 rests on V3W numerics)",
    "L298_phantom_stress_tensor.lean": "read; superseded for form B by Phantom.phantom_density",
}

decl_re = re.compile(r"^\s*(?:private\s+|protected\s+)?(theorem|lemma|example)\b(.*)$")


def header_of(lines, i):
    """the declaration header from line i up to its ':=' (or 'where' / '|'), joined"""
    buf = []
    for j in range(i, min(i + 40, len(lines))):
        buf.append(lines[j])
        if ":=" in lines[j] or re.search(r"\bwhere\b", lines[j]):
            break
    h = " ".join(buf)
    return h.split(":=")[0]


def has_binders(h):
    m = decl_re.match(h)
    rest = m.group(2) if m else h
    rest = rest.strip()
    # drop the name (example has none)
    if m and m.group(1) != "example":
        rest = rest.split(None, 1)[1] if len(rest.split(None, 1)) > 1 else ""
    # a binder group appears before the first top-level ':'
    depth, k = 0, 0
    for k, ch in enumerate(rest):
        if ch in "([{⦃":
            if depth == 0:
                return True
            depth += 1
        elif ch in ")]}⦄":
            depth -= 1
        elif ch == ":" and depth == 0:
            return False
    return False


rows, files = [], []
for root, dirs, fs in os.walk(LEAN):
    dirs[:] = [d for d in dirs if d not in (".lake", "DRV1", "build")]
    for f in fs:
        if f.endswith(".lean") and not f.startswith("DRV1"):
            files.append(os.path.join(root, f))
files.sort()
labels = collections.Counter()
for path in files:
    rel = os.path.relpath(path, LEAN)
    lines = open(path, errors="replace").read().splitlines()
    code = [re.sub(r"--.*$", "", ln) for ln in lines]
    txt = "\n".join(code)
    txt_nocomment = re.sub(r"/-.*?-/", "", txt, flags=re.S)
    gen = clo = 0
    for i, ln in enumerate(code):
        if decl_re.match(ln):
            if has_binders(header_of(code, i)):
                gen += 1
            else:
                clo += 1
    nd = len(re.findall(r"\bnative_decide\b", txt_nocomment))
    dec = len(re.findall(r"\bdecide\b", txt_nocomment)) - nd
    ev = len(re.findall(r"^\s*#eval\b", txt_nocomment, flags=re.M))
    so = len(re.findall(r"\bsorry\b", txt_nocomment))
    ad = len(re.findall(r"\badmit\b", txt_nocomment))
    ax = len(re.findall(r"^\s*axiom\s", txt_nocomment, flags=re.M))
    mut = "MUTATE" in rel.upper() or "MUTANT" in rel.upper() or rel.endswith("_twin.lean")
    if mut:
        label = "MUTATE-TWIN (meant to fail)"
    elif so or ad or nd or ax:
        label = "UNSOUND-FLAG"
    elif gen == 0 and (clo > 0 or ev > 0):
        label = "NUMERIC-ONLY"
    elif gen > 0 and clo == 0:
        label = "REAL-PROOF"
    elif gen > 0:
        label = "MIXED"
    else:
        label = "NO-THEOREMS"
    labels[label] += 1
    rows.append((rel, label, gen, clo, nd, dec, ev, so + ad, ax, REUSED.get(rel, "")))

with open(os.path.join(HERE, "drv1_cert_inventory.tsv"), "w") as fh:
    fh.write("file\tlabel\tgeneral_thms\tclosed_thms\tnative_decide\tdecide\teval\tsorry_admit\taxiom_decls\tDRV1_use\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")

out = [f"DRV1 certificate inventory: {len(rows)} .lean files in fable_independent_2026/lean_2026 (outside .lake, DRV1)",
       "(syntactic classifier; see the docstring for the rules)", ""]
for k, v in sorted(labels.items(), key=lambda kv: -kv[1]):
    out.append(f"  {k:<28s} {v}")
tot = collections.Counter()
for r in rows:
    tot["general"] += r[2]; tot["closed"] += r[3]; tot["native_decide"] += r[4]; tot["eval"] += r[6]
    tot["sorry_admit"] += r[7]; tot["axiom"] += r[8]
out.append("")
out.append(f"  theorems: GENERAL {tot['general']}, CLOSED {tot['closed']}; native_decide uses {tot['native_decide']};"
           f" #eval lines {tot['eval']}; sorry/admit {tot['sorry_admit']}; axiom declarations {tot['axiom']}")
out.append("")
out.append("Files DRV1 read or re-proves (label, general/closed):")
byrel = {r[0]: r for r in rows}
for rel_, use in REUSED.items():
    r = byrel.get(rel_)
    lab = f"{r[1]}, {r[2]}/{r[3]}" if r else "not found"
    out.append(f"  {rel_:<36s} [{lab}] -> {use}")
out.append("")
out.append("Files with sorry/admit or native_decide or axiom declarations (outside MUTATE twins):")
for r in rows:
    if r[1] == "UNSOUND-FLAG":
        out.append(f"  {r[0]}: native_decide {r[4]}, sorry/admit {r[7]}, axiom {r[8]}")
open(os.path.join(HERE, "drv1_cert_inventory.out"), "w").write("\n".join(out) + "\n")
print("\n".join(out[:20]))
