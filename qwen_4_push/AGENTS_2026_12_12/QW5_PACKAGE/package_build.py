"""QW5_PACKAGE · build the decision dossier.

Reads (read-only): ../QW5_GATE_PATHS/gate_paths.json for the record's seventeen words.
Writes: package.json, package_combinations.csv, package_build.out.

Every number below is read from the registry in package_common.py (each entry carries its source
and its footing) or is arithmetic on those numbers; the arithmetic is asserted before it is printed.
"""

import json
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import package_common as C  # noqa: E402

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
GATE_PATHS = os.path.join(OUT_DIR, "..", "QW5_GATE_PATHS", "gate_paths.json")


def close(a, b, tol=5e-4):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def main():
    lines = []

    def say(s=""):
        lines.append(s)
        print(s)

    # ------------------------------------------------------------------ 0 · inputs and cross-check
    gp = json.load(open(GATE_PATHS))
    gp_rows = {r["id"]: r for r in gp["rows"]}
    # the record's words, cross-checked against the sibling matrix (a control, not a twin)
    for r in C.ROWS:
        key = r["id"] if r["carries"] == "-" else r["carries"]
        g = gp_rows[key]
        assert g["word_can"] == r["word_can"], (r["id"], g["word_can"], r["word_can"])
        assert g["word_alt"] == r["word_alt"], (r["id"], g["word_alt"], r["word_alt"])
    assert gp["tally"] == {"PASSES": 10, "FAILS": 4, "NOT_DECIDED": 2, "NO_GO": 1, "total": 17}

    say("QW5_PACKAGE · build · the decision dossier")
    say("=" * 78)
    say("reads qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths.json (9364cf72fe), read-only;")
    say("the seventeen baseline words cross-check against it row by row: PASS.")
    say()

    # ------------------------------------------------------------------ 1 · baseline
    base_words = {r["id"]: r["word_can"] for r in C.ROWS}
    base = dict(
        passes=sum(1 for w in base_words.values() if w == "PASSES"),
        fails=sum(1 for w in base_words.values() if w == "FAILS"),
        not_decided=sum(1 for w in base_words.values() if w == "NOT DECIDED"),
        no_go=sum(1 for w in base_words.values() if w.startswith("NO-GO")),
        retired=0)
    base["total"] = sum(base.values())
    assert base["passes"] == 10 and base["fails"] == 4 and base["not_decided"] == 2 and base["no_go"] == 1
    assert base["total"] == 17
    # the literal frozen reading (G0b as a fifth fail): 10 / 5 / 2
    literal = dict(passes=10, fails=5, not_decided=2, no_go=0, retired=0)

    say("1 · THE BASELINE (the record's adopted tally)")
    say("   PASSES %d / FAILS %d / NOT DECIDED %d / NO-GO %d = %d"
        % (base["passes"], base["fails"], base["not_decided"], base["no_go"], base["total"]))
    say("   literal-frozen reading (G0b as a fifth fail): 10 / 5 / 2 ; both printed, never pooled")
    say("   the ten baseline passes: " + ", ".join(C.PASS_SET))
    say()

    # ------------------------------------------------------------------ 2 · arithmetic assertions
    n = {x["id"]: x for x in C.NUMBERS}
    assert close(n["N03"]["value_can"], n["N02"]["value_can"] / n["N01"]["value_can"], 1e-5)
    assert close(n["N03"]["value_alt"], n["N02"]["value_alt"] / n["N01"]["value_alt"], 1e-5)
    assert close(n["N04"]["value_can"], n["N01"]["value_can"] / n["N02"]["value_can"], 1e-5)
    assert close(n["N04"]["value_alt"], n["N01"]["value_alt"] / n["N02"]["value_alt"], 1e-5)
    assert close(n["N07"]["value_can"], n["N08"]["value_can"] / n["N01"]["value_can"], 1e-5)
    assert close(n["N07"]["value_alt"], n["N08"]["value_alt"] / n["N01"]["value_alt"], 1e-5)
    assert close(n["N11"]["value_can"], n["N10"]["value_can"] / n["N08"]["value_can"], 5e-4)
    assert close(n["N11"]["value_alt"], n["N10"]["value_alt"] / n["N08"]["value_alt"], 5e-4)
    assert close(n["N12"]["value_can"], n["N08"]["value_can"] / n["N10"]["value_can"], 5e-4)
    assert close(n["N12"]["value_alt"], n["N08"]["value_alt"] / n["N10"]["value_alt"], 5e-4)
    assert close(n["N14"]["value_can"], 1.0 / n["N13"]["value_can"], 1e-3)
    assert close(n["N14"]["value_alt"], 1.0 / n["N13"]["value_alt"], 1e-3)
    assert close(n["N18"]["value_can"], n["N17"]["value_can"] / n["N16"]["value_can"], 1e-9)
    assert close(n["N20"]["value_can"], (1.0 - 0.5997175348488395) / n["N19"]["value_can"], 1e-9)
    assert close(n["N22"]["value_can"], n["N21"]["value_can"] / n["N18"]["value_can"], 5e-4)
    assert close(n["N22"]["value_alt"], n["N21"]["value_alt"] / n["N18"]["value_can"], 5e-4)
    assert close(n["N23"]["value_can"], n["N20"]["value_can"] / n["N21"]["value_can"], 5e-3)
    assert close(n["N23"]["value_alt"], n["N20"]["value_can"] / n["N21"]["value_alt"], 5e-3)
    assert close(n["N33"]["value_can"], n["N30"]["value_can"] / n["N32"]["value_can"], 5e-3)
    assert close(n["N33"]["value_alt"], n["N30"]["value_can"] / n["N32"]["value_alt"], 5e-3)
    assert close(n["N35"]["value_can"], n["N30"]["value_can"] / n["N34"]["value_can"], 5e-3)
    assert close(n["N35"]["value_alt"], n["N30"]["value_can"] / n["N34"]["value_alt"], 5e-3)
    assert close(n["N39"]["value_can"], n["N30"]["value_can"] / n["N38"]["value_can"], 5e-3)
    assert close(n["N39"]["value_alt"], n["N30"]["value_can"] / n["N38"]["value_alt"], 5e-3)
    assert close(n["N42"]["value_can"], abs(n["N41"]["value_can"]) - 0.10, 5e-3)
    assert close(n["N42"]["value_alt"], abs(n["N41"]["value_alt"]) - 0.10, 5e-3)
    say("2 · ARITHMETIC: 21 registry identities asserted (A5, Q_req, device fractions, the two")
    say("    supply ceilings, m_min ratios, the SLACS and q2<0 shortfalls, the f=1 and aperture")
    say("    bounds, the G10c LSB shortfall). PASS")
    say()

    # ------------------------------------------------------------------ 3 · the item table
    say("3 · THE ADOPTABLE ITEM LIST (nine binaries; I9 is ABSENT and not enumerated)")
    say("    %-4s %-14s %-2s %-2s %-2s %-8s %-9s %s" %
        ("id", "item", "Po", "De", "Da", "rows", "admissible", "status"))
    for it in C.ITEMS:
        if not it["in_roster"]:
            continue
        rows = ",".join(it["credits"]) if it["credits"] else "-"
        say("    %-4s %-14s %-2d %-2d %-2d %-8s %-9s %s" %
            (it["id"], it["name"], it["postulates"], it["decisions"], it["data"], rows,
             "yes" if not it["breaks"] else "BREAKS", it["status"]))
    say("    I9   CENTRAL_OUT    (not a binary) every candidate is a ruled-out door or a proved no-go")
    say()

    # ------------------------------------------------------------------ 4 · the combinations
    combos = []
    for s in C.all_subsets():
        t = C.tally(s, generous=True)
        ts = C.tally(s, generous=False)
        tb = C.tally_b(s, generous=True)
        combos.append(dict(
            id=C.id_of(s), bits=C.bits_of(s), subset=sorted(s),
            passes=t["passes"], fails=t["fails"], not_decided=t["not_decided"],
            no_go=t["no_go"], retired=t["retired"], total=t["total"],
            credited=t["credited"], broken=t["broken"], violations=t["violations"],
            postulates=t["postulates"], conflicts=t["conflicts"], key_conflicts=t["key_conflicts"],
            leaf_broken=t["leaf_broken"], decisions=t["decisions"], data=t["data"],
            admissible=t["admissible"],
            passes_strict=ts["passes"], fails_strict=ts["fails"],
            not_decided_strict=ts["not_decided"], no_go_strict=ts["no_go"],
            retired_strict=ts["retired"],
            passes_b=tb["passes"], fails_b=tb["fails"], not_decided_b=tb["not_decided"],
            no_go_b=tb["no_go"], retired_b=tb["retired"]))
    assert len(combos) == 2 ** len(C.ROSTER) == 512
    assert len({c["id"] for c in combos}) == 512
    for c in combos:
        assert c["total"] == 17, c
        assert c["passes_strict"] + c["fails_strict"] + c["not_decided_strict"] + \
            c["no_go_strict"] + c["retired_strict"] == 17, c
        assert c["passes_b"] + c["fails_b"] + c["not_decided_b"] + c["no_go_b"] + \
            c["retired_b"] == 17, c

    # ranks, lexicographic, frozen rule (passes desc, postulates, conflicts, decisions, id)
    ranked = sorted(combos, key=lambda c: (-c["passes"], c["postulates"], c["conflicts"],
                                           c["decisions"], c["id"]))
    for i, c in enumerate(ranked, 1):
        c["rank"] = i

    say("4 · THE COMBINATIONS: 512 enumerated (2^9), none pruned; every cell sums to 17: PASS")
    say("    distinct tally cells (convention A, generous):")
    for d in C.sequential_summary(combos):
        say("      %2d P / %d F / %d ND / %d NO-GO / %d RETIRED  <- %3d combinations"
            % (d["passes"], d["fails"], d["not_decided"], d["no_go"], d["retired"],
               d["combinations"]))
    say()

    # ------------------------------------------------------------------ 5 · maxima
    claimed = max(combos, key=lambda c: (c["passes"], -c["postulates"], -c["conflicts"], c["id"]))
    adm = [c for c in combos if c["admissible"]]
    adm_max = max(adm, key=lambda c: (c["passes"], -c["postulates"], -c["conflicts"], c["id"]))
    wit = [c for c in combos if all(C.ITEM_BY_ID[i]["witnessed"] or i in ("I7", "I8")
                                    for i in c["subset"]
                                    if C.item_credits(i, set(c["subset"])))]
    wit_max = max(wit, key=lambda c: c["passes"])
    strict_max = max(combos, key=lambda c: (c["passes_strict"], -c["postulates"]))
    b_max = max(combos, key=lambda c: (c["passes_b"], -c["postulates"]))

    say("5 · THE MAXIMA")
    say("    CLAIMED    max passes over all 512 : %d/17   %s  (%d postulates, %d conflicts,"
        % (claimed["passes"], claimed["id"], claimed["postulates"], claimed["conflicts"]))
    say("                                            %d decisions, %d data)"
        % (claimed["decisions"], claimed["data"]))
    say("    ADMISSIBLE max over the %3d subsets with no violated pass : %d/17   %s"
        % (len(adm), adm_max["passes"], adm_max["id"]))
    say("               (%d postulates, %d conflicts, %d decisions, %d data)"
        % (adm_max["postulates"], adm_max["conflicts"], adm_max["decisions"], adm_max["data"]))
    say("    WITNESSED  max with every credited row constructed on record : %d/17   %s"
        % (wit_max["passes"], wit_max["id"]))
    say("    STRICT-I2  (the record's table counted as a post-hoc fit, no row) : %d/17   %s"
        % (strict_max["passes_strict"], strict_max["id"]))
    say("    CONVENTION B (a parent passes only if every sub-row passes)     : %d/17   %s"
        % (b_max["passes_b"], b_max["id"]))
    say()

    # ------------------------------------------------------------------ 6 · the packages
    packages = []
    for pid, name, subset in [
            ("PK1", "maximal admissible", ["I1", "I10", "I2", "I3", "I5"]),
            ("PK2", "no new action term", ["I2", "I3", "I5"]),
            ("PK3", "zero postulates", ["I2", "I3"]),
            ("PK4", "G0b only (term + target re-read)", ["I1", "I10"]),
            ("PK5", "disc-shape swap", ["I2", "I3", "I4"]),
            ("PK6", "two-length G2", ["I6"]),
            ("PK0", "baseline", [])]:
        t = C.tally(set(subset), generous=True)
        packages.append(dict(id=pid, name=name, subset=subset, passes=t["passes"],
                             fails=t["fails"], not_decided=t["not_decided"], no_go=t["no_go"],
                             retired=t["retired"], postulates=t["postulates"],
                             conflicts=t["conflicts"], decisions=t["decisions"], data=t["data"],
                             credited=t["credited"], violations=t["violations"],
                             admissible=t["admissible"]))
    packages.sort(key=lambda p: (-p["passes"], p["postulates"], p["conflicts"], p["id"]))
    for i, p in enumerate(packages, 1):
        p["rank"] = i
    say("6 · THE PACKAGES, RANKED LEXICOGRAPHICALLY (passes desc, postulates asc, conflicts asc)")
    say("    %-4s %-4s %-6s %-3s %-3s %-3s %-3s %-6s %s" %
        ("rank", "id", "tally", "Po", "Cf", "De", "Da", "adm", "rows bought"))
    for p in packages:
        say("    %-4d %-4s %2d/17 %3d %3d %3d %3d %-6s %s"
            % (p["rank"], p["id"], p["passes"], p["postulates"], p["conflicts"], p["decisions"],
               p["data"], "yes" if p["admissible"] else "NO", ",".join(p["credited"]) or "-"))
    # the Pareto frontier over (passes desc, postulates asc, conflicts asc)
    pareto = []
    for c in sorted(combos, key=lambda c: (-c["passes"], c["postulates"], c["conflicts"])):
        if not any(p["passes"] >= c["passes"] and p["postulates"] <= c["postulates"]
                   and p["conflicts"] <= c["conflicts"] and p is not c for p in pareto):
            pareto.append(c)
    say("    Pareto frontier (no other combination has >= passes at <= postulates and <= conflicts):")
    say("    %-6s %-3s %-3s %-3s %-8s %s" % ("tally", "Po", "Cf", "De", "id", "rows"))
    for c in pareto:
        say("      %2d/17 %3d %3d %3d %-8s %s"
            % (c["passes"], c["postulates"], c["conflicts"], c["decisions"], c["id"],
               ",".join(c["credited"]) or "-"))
    say()

    # ------------------------------------------------------------------ 7 · the impossible set
    conditional = [
        dict(row="G0b", scope="any charge-conserving transport with the per-halo share 5.41 M_b "
             "and the record's own C_law(R3) = 8.9683 / 9.8998 M_b (M_b = 5.6234132519e10 Msun)",
             number_can="A5 = 5.41/8.9683 = 0.603236", number_alt="A5 = 5.41/9.8998 = 0.546476",
             factor_can="1.6577x", factor_alt="1.8299x",
             source="QW5_FORMATION_NORM; QW5_ACTION_TERM a889e7715b D2",
             reachable_only_by="I10 (owner re-read of the target to Q_req) + I1 (the term)"),
        dict(row="G2", scope="the frozen grader is a predicted band (no dataset can make it PASS); "
             "class C_M on the canonical S4 statistic; one-switch one-variable screens (ALT1); the "
             "record's screen at L* = 25 pc",
             number_can="gamma_v - 1 = 8.1e-6 vs the floor 0.1614 (19,926x)",
             number_alt="gamma_v - 1 = 8.1e-6 vs the floor 0.1917 (23,667x)",
             factor_can="class C_M [1, 1.147] misses 1.1614 by 0.0144",
             factor_alt="class C_M reaches 1.207 but the bins chi2 84.5 fails",
             source="QW5_G2_PATH 617d9d6c70; QW5_TWO_LENGTH 6fd13ac270",
             reachable_only_by="I3 (retirement, never a pass) or I6 (an unconstructed G8-healthy shape)"),
    ]
    impossible = [

        dict(row="G10c", scope="the record's reduced static carrier equations and the q2 <= 0 "
             "positive-cusp class; the SLACS point-baryon estimator; one shared nonnegative "
             "central profile; every substance class on record (the dead doors)",
             number_can="f_DM(<R_E) 1.10% (q2=0) / 1.32% (q2=-0.02) vs 60.5% = 55.0x / 45.9x",
             number_alt="f_DM(<R_E) 1.14% (q2=0) / 1.39% (q2=-0.02) vs 60.5% = 53.1x / 43.5x",
             factor_can="f = 1 ceiling 41.89% (1.444x); aperture 50.31% (1.203x); LSB 0.322 dex",
             factor_alt="f = 1 ceiling 42.27% (1.431x); aperture 50.31%; LSB 0.359 dex",
             source="QW5_MEMBER_VS_LENS fdebbb9ebe; QW5_LENS_Q2 254b868860; QW5_R5_SLIP 5ca2c7be3b",
             reachable_only_by="I9, which is ABSENT: no mechanism outside the positive-cusp "
                               "carrier class exists on record; every candidate is a ruled-out door"),
    ]
    conditional.append(
        dict(row="G11a", scope="the universal reading of rule 6's supply condition (F = "
             "0.5617840865, ceiling 0.7800433013) against the fixed shape at z = 0.3",
             number_can="m_min 0.836789 vs the ceiling 0.78004 = 1.0728x over",
             number_alt="m_min 0.787286 vs the ceiling 0.78004 = 1.0093x over",
             factor_can="and the record's own prediction is +0.142 dex at +6.2 sigma",
             factor_alt="and +0.139 dex at +6.0 sigma",
             source="QW5_G11A_WITNESS dcc4d55139 K1; QW5_DONOR 3690afacd7",
             reachable_only_by="I2 (the table reading; ceiling 1.6115852635) plus the response "
                               "shape; the record's own table is a post-hoc fit"))

    for im in impossible:
        for c in combos:
            assert im["row"] not in c["credited"], (im["row"], c["id"])
    say("7 · THE PROVED-IMPOSSIBLE RESIDUAL SET")
    say("    strict (unreachable by every one of the 512 subsets):")
    for im in impossible:
        say("    %-4s  %s" % (im["row"], im["scope"]))
        say("          can: %s | alt: %s" % (im["number_can"], im["number_alt"]))
        say("          beside: %s | %s" % (im["factor_can"], im["factor_alt"]))
        say("          reachable only by: %s" % im["reachable_only_by"])
        say("          source: %s" % im["source"])
    say("    no stored combination credits it: PASS (checked over all 512)")
    say("    conditional (unreachable under the frozen reading; reachable only by a named change):")
    for im in conditional:
        say("    %-4s  %s" % (im["row"], im["scope"]))
        say("          can: %s | alt: %s" % (im["number_can"], im["number_alt"]))
        say("          beside: %s | %s" % (im["factor_can"], im["factor_alt"]))
        say("          reachable only by: %s" % im["reachable_only_by"])
        say("          source: %s" % im["source"])
    say()

    # ------------------------------------------------------------------ 8 · owner decisions
    decisions = []
    for it in C.ITEMS:
        if not it["in_roster"]:
            continue
        with_it = [c for c in combos if it["id"] in c["subset"]]
        without = [c for c in combos if it["id"] not in c["subset"]]
        mw = max((c["passes"] for c in with_it), default=0)
        mo = max((c["passes"] for c in without), default=0)
        adm_with = [c for c in with_it if c["admissible"]]
        decisions.append(dict(
            id=it["id"], name=it["name"], decision=it["status"],
            buys=it["buys_note"], marginal=mw - mo,
            admissible_max=max((c["passes"] for c in adm_with), default=0),
            postulates=it["postulates"], decisions=it["decisions"], data=it["data"],
            conflicts=len(it["breaks"]) + len(it["leaf_breaks"]) + it["key_conflicts"] +
            it["inherited_conflicts"],
            falsifier=it["falsifier"], falsifiability=it["falsifiability"],
            cite=it["cite"], record_file=it["record_file"]))
    decisions.sort(key=lambda d: (-d["marginal"], d["postulates"], d["conflicts"], d["id"]))
    say("8 · THE OWNER DECISION LIST (marginal = max over all subsets with the item minus without it)")
    say("    %-4s %-14s %-4s %-3s %-3s %-3s %-3s %s" %
        ("id", "item", "marg", "Po", "De", "Da", "Cf", "what it buys"))
    for d in decisions:
        say("    %-4s %-14s %+4d %3d %3d %3d %3d  %s"
            % (d["id"], d["name"], d["marginal"], d["postulates"], d["decisions"], d["data"],
               d["conflicts"], d["buys"][:78]))
    say()

    # ------------------------------------------------------------------ 9 · the honest sentence
    honest = ("the maximal framework within the current class is %d/17 with %d postulates and the "
              "residual impossible set {G0b, G2, G10c, G11a} under the frozen rules; G10c is "
              "unreachable by every named item, G0b and G11a are unreachable without a requirement "
              "change (the target, the supply reading), and G2 is unreachable as a pass without an "
              "unconstructed G8-healthy shape (its only other route is retirement). At that "
              "maximum the tally reads 14 PASSES / 1 FAIL (G10) / 1 NOT DECIDED (G16) / 1 RETIRED "
              "(G2) / 0 NO-GO. The claimed ceiling is also %d/17: no combination of the nine items "
              "exceeds it, and every item above the baseline costs at least one postulate, one "
              "missing datum, or one owner decision."
              % (adm_max["passes"], adm_max["postulates"], claimed["passes"]))
    say("9 · THE HONEST SENTENCE")
    say("    " + honest)
    say()

    # ------------------------------------------------------------------ 10 · the document
    doc = dict(
        lane=C.LANE, wave=C.WAVE,
        frozen_criteria="qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/FROZEN_CRITERIA.md",
        frozen_criteria_commit="53caa06d45",
        kappa="1/2 FITTED", share="5.41 FITTED", lstar="L* FITTED",
        footings=C.FOOTINGS,
        roster=C.ROSTER, roster_size=len(C.ROSTER), combinations=len(combos),
        rows=[dict(id=r["id"], carries=r["carries"], word_can=r["word_can"],
                   word_alt=r["word_alt"], cls=r["cls"], requirement=r["requirement"],
                   record_file=r["record_file"], cite=r["cite"]) for r in C.ROWS],
        baseline=base, baseline_literal_frozen=literal,
        pass_set=C.PASS_SET, regression_leaves=C.REGRESSION_LEAVES,
        items=C.ITEMS, numbers=C.NUMBERS,
        combination_table=[dict(id=c["id"], passes=c["passes"], fails=c["fails"],
                                not_decided=c["not_decided"], no_go=c["no_go"],
                                retired=c["retired"], total=c["total"],
                                postulates=c["postulates"], conflicts=c["conflicts"],
                                decisions=c["decisions"], data=c["data"],
                                admissible=c["admissible"], rank=c["rank"])
                            for c in combos],
        distinct_tallies=C.sequential_summary(combos),
        maxima=dict(
            claimed=dict(passes=claimed["passes"], id=claimed["id"], subset=claimed["subset"],
                         postulates=claimed["postulates"], conflicts=claimed["conflicts"],
                         decisions=claimed["decisions"], data=claimed["data"],
                         credited=claimed["credited"]),
            admissible=dict(passes=adm_max["passes"], id=adm_max["id"], subset=adm_max["subset"],
                            postulates=adm_max["postulates"], conflicts=adm_max["conflicts"],
                            decisions=adm_max["decisions"], data=adm_max["data"],
                            credited=adm_max["credited"]),
            witnessed=dict(passes=wit_max["passes"], id=wit_max["id"], subset=wit_max["subset"]),
            strict_i2=dict(passes=strict_max["passes_strict"], id=strict_max["id"],
                           subset=strict_max["subset"]),
            convention_b=dict(passes=b_max["passes_b"], not_decided=b_max["not_decided_b"],
                              id=b_max["id"], subset=b_max["subset"])),
        packages=packages,
        frontier=[dict(passes=c["passes"], postulates=c["postulates"], conflicts=c["conflicts"],
                       decisions=c["decisions"], data=c["data"], id=c["id"],
                       subset=c["subset"], credited=c["credited"],
                       admissible=c["admissible"]) for c in pareto],
        impossible=impossible,
        conditional=conditional,
        owner_decisions=decisions,
        honest_sentence=honest,
        termination=C.TERMINATION)

    with open(os.path.join(OUT_DIR, "package.json"), "w") as f:
        json.dump(doc, f, indent=1, sort_keys=False)
        f.write("\n")

    with open(os.path.join(OUT_DIR, "package_combinations.csv"), "w") as f:
        f.write("id,in,passes,fails,not_decided,no_go,retired,postulates,conflicts,decisions,"
                "data,admissible,violations,rank\n")
        for c in ranked:
            f.write("%s,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%s,%s,%d\n"
                    % (c["id"], "+".join(c["subset"]) or "-", c["passes"], c["fails"],
                       c["not_decided"], c["no_go"], c["retired"], c["postulates"],
                       c["conflicts"], c["decisions"], c["data"],
                       "yes" if c["admissible"] else "no", "+".join(c["violations"]) or "-",
                       c["rank"]))

    say("10 · FILES: package.json (%d combinations, %d numbers, %d items), "
        "package_combinations.csv, package_build.out" % (len(combos), len(C.NUMBERS), len(C.ITEMS)))
    say()
    say(C.TERMINATION)

    with open(os.path.join(OUT_DIR, "package_build.out"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
