# Carl's decision 2026-12-09d: PRX1 addendum A2 adopted with rule EC

Carl, in chat on 2026-12-09, was shown the built PRX1 addendum A2 draft (`PRX1_ADDENDUM_A2_DRAFT.md`, commit d708127e9a), its three disagreement rules (ER, EC, EW) with EC recommended, and two sentences to send: "Yes, adopt PRX1 addendum A2 with rule EC" and "publish CLN1", followed by the question "Do you want to send both?". He answered verbatim: "Send both".

DECISION: PRX1 addendum A2 is ADOPTED as drafted at d708127e9a, sections 1-5 unchanged, with:

1. RAW2's raw-astrometry pipeline (cc65903a71, pinned by checksum in section 1) CO-REGISTERED for D15 beside the registered estimator, never replacing it.
2. Disagreement rule **EC (concordance)**: G15 and G2 take a data word only where both estimators reach the same side; otherwise G15 reads CANNOT BE DECIDED (ESTIMATORS DISAGREE) and G2 stays FAILS. A RAW2 NOT EVALUABLE leaves the registered label deciding alone, flagged. EC can only withhold a word the registered estimator would give, never give one it would not.
3. The control-offset check of section 3 is part of EC as drafted.

Written before any Gaia DR5 data exist on the record; nothing fetched. Changes no gate word today (10/5/2). PRX1's adopted text, addendum A1 and the frozen Gaia DR4 pre-registration are unchanged. The CLN1 part of the same answer is recorded in its own file under the CLN1 kit's rules. kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled.
