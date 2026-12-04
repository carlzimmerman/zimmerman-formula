#!/usr/bin/env python3
"""KHS1 sources: every number, word and quoted sentence the kappa = 1/2 status note uses, read from the cited lanes'
committed files.

Stdlib only. Run as `python3 -I -B KHS1_sources.py` from the repository root; prints a JSON dict {fact_id: value}.
`facts(root)` returns the same dict. No value is typed in: each is read by a regex on a table row or sentence of a
committed file listed in SOURCES. The audit checks those files are committed at HEAD and unchanged on disk.
Bookkeeping only; interprets nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, re, subprocess, sys

C3 = "closure_2026_12_03/"
KFP1 = C3 + "KFP1_kappa_half_formula_chain/FORMULAS.md"
KFP1_LEAN = C3 + "KFP1_kappa_half_formula_chain/KappaHalf.lean"
KFP1_AUD = C3 + "KFP1_kappa_half_formula_chain/kfp1_audit.out"
KFP1_RUN = C3 + "KFP1_kappa_half_formula_chain/lean_run.txt"
KVR1 = C3 + "KVR1_vacuum_energy_rules/RESULT.md"
KAV1 = C3 + "KAV1_action_vacuum_energy/RESULT.md"
KAV1_CRIT = C3 + "KAV1_action_vacuum_energy/FROZEN_CRITERIA.md"
KME1 = C3 + "KME1_premise_mutation_engine/RESULT.md"
KME1_LEAN = C3 + "KME1_premise_mutation_engine/KME1.lean"
KME1_RUN = C3 + "KME1_premise_mutation_engine/lean_run.txt"
PAS_REC = "closure_2026_12_02/paper_premise_a_steradian/DEPOSIT_RECORD.md"
PAS_TEX = "closure_2026_12_02/paper_premise_a_steradian/PAS_premise_a_is_a_unit_2026_v1_0.tex"
KBC_REC = "closure_2026_11_30/deposit_kappa_branch_closure_v1_2/DEPOSIT_RECORD.md"
SOURCES = [KFP1, KFP1_LEAN, KFP1_AUD, KFP1_RUN, KVR1, KAV1, KAV1_CRIT, KME1, KME1_LEAN, KME1_RUN, PAS_REC, PAS_TEX, KBC_REC]
NUM = r"[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?"


def _clean(s):
    return s.replace("**", "").replace("`", "").strip()


def _row(text, first):
    """Cells of the first table row whose first cell is `first`."""
    for l in text.splitlines():
        if l.startswith("|"):
            cells = [_clean(c) for c in l.strip().strip("|").split("|")]
            if cells and cells[0] == first:
                return cells
    raise KeyError(f"row {first!r} not found")


def _one(text, pat, g=1, conv=float):
    m = re.search(pat, text, re.S)
    if not m:
        raise KeyError(f"pattern not found: {pat!r}")
    return conv(m.group(g))


def _num(s):
    return float(s.replace(",", ""))


def facts(root):
    R = lambda rel: open(os.path.join(root, rel), encoding="utf-8").read()
    F = {}
    flat = lambda t: " ".join(_clean(t).split())

    # ---------------- KFP1: the conditional chain
    t = R(KFP1); tf = flat(t)
    F["kfp1.word"] = _one(t, r"\*\*(CONDITIONAL DERIVATION): kappa = 1/2 follows from premise A", conv=str)
    F["kfp1.word_line"] = _one(t, r"\*\*(CONDITIONAL DERIVATION: kappa = 1/2 follows from premise A; premise A is not derived; kappa = 1/2 stays FITTED\.)\*\*", conv=str)
    m = re.search(rf"measured ({NUM}) \+- ({NUM}) canonical, ({NUM}) \+- ({NUM}) alt; CFG493", t)
    F["meas.c"], F["meas.c_err"], F["meas.a"], F["meas.a_err"] = (float(x) for x in m.groups())
    F["kfp1.premise_name"] = _one(t, r"named `(VacuumSourcedPerSteradian)` in Lean", conv=str)
    F["kfp1.premise_text"] = " ".join(_one(t, r"in Lean: \*(there is a length L .*?over that L\.)\*", conv=str).split())
    F["kfp1.T6e"] = flat(_row(t, "T6e")[1])
    for r in ("R1", "R2", "R3", "R4", "R5", "R6", "R7"):
        c = _row(t, r)
        F[f"kfp1.{r}.name"] = c[1].split(":")[0].split(",")[0].strip()
        F[f"kfp1.{r}.closed"] = c[4]
        F[f"kfp1.{r}.kappa"] = float(c[5])
    F["kfp1.K3.v"] = _one(t, rf"v = \(sqrt\(5\)/3\) c = ({NUM}) c")
    F["kfp1.C3.kappa"] = _one(t, rf"with P1, kappa = sqrt\(pi\) = ({NUM})")
    F["kfp1.range_lo"] = _one(tf, rf"every standard isotropic length gives kappa from ({NUM}) to ({NUM}) and never 1/2")
    F["kfp1.range_hi"] = _one(tf, rf"every standard isotropic length gives kappa from ({NUM}) to ({NUM}) and never 1/2", g=2)
    F["kfp1.a0.c"] = _one(t, rf"\| canonical, rho = rho_DE \| {NUM} \| {NUM} \| ({NUM}) \|")
    F["kfp1.a0.a"] = _one(t, rf"\| alt, rho = rho_crit \| {NUM} \| {NUM} \| ({NUM}) \|")
    F["kfp1.one_sr"] = _one(R(KFP1_LEAN), r"def PerSteradianLength \(G ρ c L : ℝ\) : Prop := (SolidAngleLength 1) G ρ c L", conv=str)
    F["kfp1.n_theorems"] = float(len(re.findall(r"^theorem ", R(KFP1_LEAN), re.M)))
    a = R(KFP1_AUD)
    F["kfp1.audit_checks"] = _one(a, r"(\d+) checks, (\d+) failed")
    F["kfp1.audit_failed"] = _one(a, r"(\d+) checks, (\d+) failed", g=2)
    run = R(KFP1_RUN)
    F["kfp1.lean_exit"] = _one(run, r"\nexit (\d+)")
    F["kfp1.mutant_exit"] = float(re.findall(r"\nexit (\d+)", run)[-1])

    # ---------------- KVR1: nineteen rules
    t = R(KVR1)
    F["kvr1.word"] = _one(t, r"## Word, as frozen: \*\*(NO INDEPENDENT RULE GIVES ONE HALF)\*\*", conv=str)
    ids = re.findall(r"^\| (R\d\d) \|", t, re.M)
    F["kvr1.n_rules"] = float(len(ids))
    det = []
    for r in ids:
        c = _row(t, r)
        cls = c[3]
        if cls.startswith("DETERMINATE") and "NOT INDEPENDENT" not in cls:
            det.append(r)
            F[f"kvr1.{r}.kappa.c"] = float(c[5]); F[f"kvr1.{r}.kappa.a"] = float(c[6]); F[f"kvr1.{r}.closed"] = c[4]
            F[f"kvr1.{r}.name"] = c[1]
    F["kvr1.det_ids"] = " ".join(det)
    F["kvr1.n_det"] = float(len(det))
    c = _row(t, "R09"); F["kvr1.R09.kappa.c"] = float(c[5]); F["kvr1.R09.class"] = "NOT INDEPENDENT"
    c = _row(t, "R08"); m = re.match(rf"({NUM}) or ({NUM})", c[5])
    F["kvr1.verlinde.c_hi"], F["kvr1.verlinde.c_lo"] = float(m.group(1)), float(m.group(2)); F["kvr1.R08.class"] = c[3].split(" ")[0]
    c = _row(t, "R02"); F["kvr1.cube.c"] = float(c[5].split(",")[-1]); F["kvr1.R02.class"] = c[3].split(" ")[0]
    F["kvr1.n_no_number"] = float(sum(1 for r in ids if _row(t, r)[3].startswith("NO NUMBER")))
    F["kvr1.n_trade"] = float(sum(1 for r in ids if _row(t, r)[3].startswith("TRADE")))
    F["kvr1.n_menu"] = float(sum(1 for r in ids if _row(t, r)[3].startswith("MENU")))
    F["kvr1.sensitivity"] = " ".join(_clean(_one(t, r"\*\*Sensitivity, stated plainly:\*\* (if Verlinde's literal .*?while the formula is written with H0\.)", conv=str)).split())
    F["kvr1.n_distinct_det"] = float(len({F[f"kvr1.{r}.kappa.c"] for r in det}))
    dupcl = _one(" ".join(t.split()), r"Four duplicate register rows by mechanism and value: (.*?)\. So they add no trial", conv=str)
    F["kvr1.n_dup"] = float(len(re.findall(r"R\d\d", dupcl)))
    F["kvr1.new_trial"] = _one(t, r"\*\*One new trial: (R19)\*\*", conv=str)
    F["kvr1.posit1"] = _one(t, r"1\. \*(The dark energy inside a length l weighs exactly c\^2 l / G\.)\*", conv=str)
    F["kvr1.posit2"] = _one(t, r"2\. \*(a0 is the surface gravity c\^2/\(2 l\) of a black hole of radius l\.)\*", conv=str)
    F["kvr1.posit_verdict"] = _one(t, r"\*\*(Stating them is a posit, not a derivation\.)\*\*", conv=str)
    F["kvr1.provisional"] = _one(t, r"(Every citation below is from memory and PROVISIONAL\.)", conv=str)

    # ---------------- KAV1: the action's own vacuum
    t = R(KAV1); tf = flat(t)
    F["kav1.word"] = _one(t, r"# KAV1 result: (ACTION SUPPLIES NO RULE)", conv=str)
    F["kav1.not_blind"] = _one(t, r"\*\*(Not blind):\*\*", conv=str)
    F["kav1.rar.c"] = _one(tf, rf"so kappa = ({NUM}) \(rho_DE\), ({NUM}) \(rho_crit\)\. MISS on both footings")
    F["kav1.rar.a"] = _one(tf, rf"so kappa = ({NUM}) \(rho_DE\), ({NUM}) \(rho_crit\)\. MISS on both footings", g=2)
    F["kav1.exp.c"] = _one(tf, rf"so kappa = ({NUM}) / ({NUM})\. MISS on both footings")
    F["kav1.exp.a"] = _one(tf, rf"so kappa = ({NUM}) / ({NUM})\. MISS on both footings", g=2)
    F["kav1.delta_need"] = _one(tf, rf"the needed Delta is 32 pi = ({NUM})")
    F["kav1.delta_rar"] = _one(tf, rf"The RAR kernel gives ({NUM}), a factor of ({NUM}) short")
    F["kav1.delta_factor"] = _one(tf, rf"The RAR kernel gives ({NUM}), a factor of ({NUM}) short", g=2)
    F["kav1.checks_pass"] = _one(t, r"with (\d+) of (\d+) checks passing")
    F["kav1.checks_all"] = _one(t, r"with (\d+) of (\d+) checks passing", g=2)
    F["kav1.dust_p9"] = _one(tf, rf"Today it is ({NUM}) of rho_DE at P9")
    F["kav1.rar_dup"] = _one(tf, r"This is k01's constant \((K205)\), so it is no new trial", conv=str)
    F["kav1.premiseA"] = _one(tf, r"Premise A \(xi = 1, kappa = 1/2\): (a0\^2 = c\^4 Lambda / \(32 pi\))\.", conv=str)
    F["kav1.law"] = _one(tf, r"The law in these constants: (a0\^2 = kappa\^2 c\^4 Lambda / \(8 pi\))\.", conv=str)
    F["kav1.b_status"] = _one(tf, r"b stays an (ADOPTED IDENTIFICATION)", conv=str)
    F["kav1.a0_order"] = _one(tf, r"a0 first appears at (third) order", conv=str)
    F["kav1.zero_mode"] = _one(tf, r"(J\(0\) is a free zero mode)", conv=str)
    F["kav1.sector_vacuum_zero"] = _one(tf, r"(The sector's vacuum is 0)\.", conv=str)
    F["kav1.adopted_diverges"] = _one(tf, r"(no finite vacuum exists)", conv=str)

    # ---------------- KME1: the mutation engine
    t = R(KME1)
    F["kme1.word_engine"] = _one(t, r"- Engine: \*\*(ONLY RESTATEMENTS)\.\*\*", conv=str)
    F["kme1.word_lean"] = _one(t, r"- Lean: \*\*(INDEPENDENCE CERTIFIED)\.\*\*", conv=str)
    F["kme1.n_mutants"] = _one(t, r"\| mutants per footing \| ([\d,]+) \|", conv=_num)
    F["kme1.n_consistent"] = _one(t, r"\| consistent \| ([\d,]+) \|", conv=_num)
    F["kme1.n_half_all"] = _one(t, r"\| exact 1/2, canonical footing, all mutants \| ([\d,]+) \|", conv=_num)
    F["kme1.n_half_consistent"] = _one(t, r"\| exact 1/2, consistent \| \*\*(\d+)\*\* \|", conv=_num)
    F["kme1.n_trivialA"] = _one(t, r"\| of which TRIVIAL-A [^|]*\| (\d+) \|", conv=_num)
    F["kme1.n_nontrivial"] = _one(t, r"\| of which non-trivial \| (\d+) \|", conv=_num)
    F["kme1.n_surplus"] = _one(t, r"\| with surplus [^|]*\| (\d+) \|", conv=_num)
    F["kme1.n_half_inconsistent"] = _one(t, r"\| inconsistent mutants landing on 1/2 [^|]*\| (\d+) \|", conv=_num)
    F["kme1.null_mean"] = _one(t, rf"Exact hits observed: 5; null mean ({NUM}); P\(>= 5\) = ({NUM})")
    F["kme1.null_p"] = _one(t, rf"Exact hits observed: 5; null mean ({NUM}); P\(>= 5\) = ({NUM})", g=2)
    m = re.search(r"Decoy ranks among consistent canonical mutants: 1 \((\d+)\), 2 \((\d+)\), \*\*1/2 \((\d+)\)\*\*", t)
    F["kme1.decoy_1"], F["kme1.decoy_2"], F["kme1.decoy_half"] = (float(x) for x in m.groups())
    F["kme1.frozen_level"] = _one(t, rf"The frozen level is P <= ({NUM}), so nothing reaches it", conv=str)
    tfl = " ".join(t.split())
    F["kme1.mix_example"] = _one(tfl, r"removes the combinations that mix incompatible pictures, (such as a sphere's mass counted over a cone's angle)\.", conv=str)
    F["kme1.rule_judgement"] = _one(tfl, r"(The consistency rule is a judgement fixed in advance\. Loosening it admits the 337 mixed-picture landings, and every one of them is still a single equation in a0, so it would still be a restatement \(M3\)\.)", conv=str)
    F["kme1.T7"] = _one(tfl, r"\| T7 second footing \| [^|]*\| (one premise cannot give 1/2 on both footings for one a0; read on rho_DE it implies kappa_alt = sqrt\(Omega_L\) / 2 = 0\.4137, which is the law, not surplus) \|", conv=str)
    F["kme1.kappa_alt"] = _one(tfl, rf"kappa_alt = sqrt\(Omega_L\) / 2 = ({NUM})")
    F["kme1.lib_a0"] = " ".join(_one(R(KME1_LEAN), r"(a0 enters only through its definition\s+and the Unruh temperature it names\.)", conv=str).split())
    F["kme1.n_theorems"] = float(len(re.findall(r"^theorem ", R(KME1_LEAN), re.M)))
    run = R(KME1_RUN)
    F["kme1.lean_exit"] = float(re.findall(r"\nexit (\d+)", run)[0])
    F["kme1.mutant_exit"] = float(re.findall(r"\nexit (\d+)", run)[-1])
    F["kme1.limit"] = " ".join(_one(t, r"(The\s+theorem says these relations do not fix kappa\. It does not say that no relation could\.)", conv=str).split())

    # ---------------- related deposits
    # ---------------- commits on the main branch (criteria added; result file added), and the local twin of the criteria
    def added(ref, rel):
        out = subprocess.run(["git", "-C", root, "log", ref, "--diff-filter=A", "--format=%h", "--", rel], capture_output=True, text=True).stdout.split()
        return out[-1][:10] if out else "none"
    for lid, res in (("KFP1", KFP1), ("KVR1", KVR1), ("KAV1", KAV1), ("KME1", KME1)):
        crit = os.path.dirname(res) + "/FROZEN_CRITERIA.md"
        F[f"lane.{lid}.crit"] = added("origin/main", crit); F[f"lane.{lid}.res"] = added("origin/main", res)
        F[f"lane.{lid}.crit_local"] = added("HEAD", crit)

    F["pas.doi"] = _one(R(PAS_REC), r"DOI (10\.5281/zenodo\.\d+)", conv=str)
    F["pas.title"] = _one(R(PAS_REC), r"- Title: ([^\n]+)", conv=str).strip()
    F["pas.finding"] = _one(R(PAS_TEX), r"(So premise A's length is a choice of unit for solid angle\.)", conv=str)
    m = re.search(r"\(\$\+(\d\.\d+)\\sigma\$ canonical, \$\+(\d\.\d+)\\sigma\$ alt\)", R(PAS_TEX))
    F["pas.sig.c"], F["pas.sig.a"] = float(m.group(1)), float(m.group(2))
    F["kbc.doi"] = _one(R(KBC_REC), r"DOI (10\.5281/zenodo\.\d+)", conv=str)
    F["kbc.word"] = " ".join(_one(R(KBC_REC), r"- Word: (kappa = 1/2 NOT DERIVED;.*?The branch is closed as a boundary\. The theory is NOT closed\.)", conv=str).split())
    F["kbc.title"] = _one(R(KBC_REC), r"- Title: ([^\n]+)", conv=str).strip()
    return F


if __name__ == "__main__":
    root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    print(json.dumps(facts(root), indent=1, sort_keys=True))
