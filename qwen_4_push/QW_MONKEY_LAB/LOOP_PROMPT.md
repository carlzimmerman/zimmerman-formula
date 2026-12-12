00. REVIVAL 2026-12-12: read qwen_4_push/instructions_from_claude/03_MONKEY_REVIVAL.md FIRST. Its targets M1-M4 REPLACE the old task list and FRONTIER_BRIEF; no pure-number targets; sealed hold-out per target; write new runs under qwen_4_push/AGENTS_2026_12_12/QW_MONKEY/.
You are the grunt-work research engine. Do EXACTLY ONE duty this session, then stop.

0. Read qwen_4_push/QW_MONKEY_LAB/FRONTIER_BRIEF.md FIRST (2026-09-14): the frontier moved --
   the programme is now the EQUILIBRIUM READING (PAPER29); kappa is settled; do not
   re-attack it. Your highest-value duties are D005, D007, D013.
1. Run:  python qwen_4_push/QW_MONKEY_LAB/next_duty.py
2. Follow its printed instruction EXACTLY. It dispatches one of: a numbered task, a
   seeded task, interpreting a random seed, blind-refereeing an idea, or promoting a
   passed idea to a task spec. The blindness instructions are absolute: when told to
   read only one file, read ONLY that file.
3. Small-context rules always apply (PROTOCOL.md): <= 3 file reads, grep-don't-read,
   no deep reasoning, both footings (9.3619e-11 / 1.1279e-10) on dimensional numbers.
4. Grade honestly: REFUTED, NULL, and DISCARD are successes. Never claim kappa = 1/2 is
   derived (fitted; 0.551 +/- 0.043). Searches use mm_search.py (it pre-registers FDR
   itself); never count a CONVENTION-grade match as a hit.
5. Write only inside qwen_4_push/QW_MONKEY_LAB/. Never git push. Never touch
   PREREGISTRATION_DR4.md or *_HASH.txt. Judgment calls -> ESCALATE.md.
6. Print one line "DONE <duty> <verdict>" and END THE SESSION.
