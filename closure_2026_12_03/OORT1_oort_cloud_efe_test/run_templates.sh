#!/bin/bash
# OORT1 template and forward-validation runs (2 workers). Outputs: runs/*.npz (not committed), runs/*.json
cd "$(dirname "$0")"
T() { caffeinate -i nice -n 17 python3 -I -B oort1_templates.py "$@"; }
F() { caffeinate -i nice -n 17 python3 -I -B oort1_forward.py "$@"; }
(
T newton canonical blend 200000 101 runs/tpl_newton.npz 0.10 > runs/tpl_newton.json
T newton canonical blend 200000 102 runs/tpl_newton_rho008.npz 0.08 > runs/tpl_newton_rho008.json
T newton canonical blend 200000 103 runs/tpl_newton_rho012.npz 0.12 > runs/tpl_newton_rho012.json
T formb canonical blend 50000 104 runs/tpl_formb_canonical.npz 0.10 > runs/tpl_formb_canonical.json
T unscreened canonical blend 100000 111 runs/tpl_unscreened_canonical.npz > runs/tpl_unscreened_canonical.json
T unscreened alt blend 100000 112 runs/tpl_unscreened_alt.npz > runs/tpl_unscreened_alt.json
T unscreened canonical flip 100000 113 runs/tpl_unscreened_canonical_flip.npz > runs/tpl_unscreened_canonical_flip.json
T unscreened canonical outer 100000 114 runs/tpl_unscreened_canonical_outer.npz > runs/tpl_unscreened_canonical_outer.json
T slight canonical blend 100000 121 runs/tpl_slight_canonical.npz > runs/tpl_slight_canonical.json
T slight alt blend 100000 122 runs/tpl_slight_alt.npz > runs/tpl_slight_alt.json
) &
(
F newton canonical blend 60000 25 150 201 runs/fwd_newton.npz > runs/fwd_newton.json
F unscreened canonical blend 60000 25 150 202 runs/fwd_unscreened_canonical.npz > runs/fwd_unscreened_canonical.json
F unscreened alt blend 60000 25 150 203 runs/fwd_unscreened_alt.npz > runs/fwd_unscreened_alt.json
F slight canonical blend 60000 25 150 204 runs/fwd_slight_canonical.npz > runs/fwd_slight_canonical.json
F slight alt blend 60000 25 150 205 runs/fwd_slight_alt.npz > runs/fwd_slight_alt.json
) &
wait
echo done
