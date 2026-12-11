# COPY_MANIFEST: `gravcert_src/` against lane GRAVCERT's committed files

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

`gravcert_src/` is a copy of `deepseek_push/AGENTS_2026_12_10/GRAVCERT/` as committed at d8c5351902 (criteria fef4f798ba,
result bbb026dea7, addendum d8c5351902), taken with `git archive`. It exists so that this lane builds from a clone that
does not hold that folder. Every file is byte-identical to the committed one except the two build logs marked below,
in which absolute paths of the machine that produced them were replaced by repository-relative ones; no Lean source,
script, criteria or result text is changed. Lane GCW1 edits nothing in the original folder.

| file | SHA-256 committed at d8c5351902 | SHA-256 of the copy | status |
|---|---|---|---|
| `GRAVCERT.lean` | 5d41bd32b543bd39609554212e356882819159c7426681b0d3c40798a6edd57f | 5d41bd32b543bd39609554212e356882819159c7426681b0d3c40798a6edd57f | identical |
| `GRAVCERT.md` | 870aeee52ca87ef0f08e2983ce7829cb354664eee82e40517db2aafc72d68ee5 | 870aeee52ca87ef0f08e2983ce7829cb354664eee82e40517db2aafc72d68ee5 | identical |
| `GRAVCERT_Axioms.lean` | 77308e684c6545c3b4e904a7fea545528575cf56ca886e16b0eaf7e3b9f24a3d | 77308e684c6545c3b4e904a7fea545528575cf56ca886e16b0eaf7e3b9f24a3d | identical |
| `GRAVCERT_FROZEN_CRITERIA.md` | bad1fe3af7139b8c629d05a644c1723721db1dd0134effac528c15c521bba5f6 | bad1fe3af7139b8c629d05a644c1723721db1dd0134effac528c15c521bba5f6 | identical |
| `GRAVCERT_Horizon.lean` | 6361863d213c592abc9d99888e3ef27736c95a263cfee9b74263ee937d6b6706 | 6361863d213c592abc9d99888e3ef27736c95a263cfee9b74263ee937d6b6706 | identical |
| `GRAVCERT_Jstress.lean` | f2a230ff0f7c95251a26600961b47a87cdf7233968a04376178d89c83fc1e46a | f2a230ff0f7c95251a26600961b47a87cdf7233968a04376178d89c83fc1e46a | identical |
| `GRAVCERT_axioms.out` | 08974b536b0beacf980434e7c2d5941b85a128c88388e6fd9781ad9ac7f1d096 | 08974b536b0beacf980434e7c2d5941b85a128c88388e6fd9781ad9ac7f1d096 | identical |
| `GRAVCERT_build.out` | 577a723e121d2ba32419d0f58bccb6155929326ab6204b2a01630f904038026e | fff58ce77baff623ba8201dae83206a2295a0763f3e82e48c689d980d32084e9 | REDACTED (absolute paths removed) |
| `GRAVCERT_k0.out` | deeec343fc5d93f1aa82c02d1804ae60d979ac0b9344cb022617ec962c4ce1c8 | deeec343fc5d93f1aa82c02d1804ae60d979ac0b9344cb022617ec962c4ce1c8 | identical |
| `GRAVCERT_mutate.out` | cc1985a1b226043428b533b06989bd561ae665fc8a1b628d40fab4863871fb08 | fbc8e02107e8765a16546621c65f54efca7f2012c0aa0564663c9ce3cabe51f1 | REDACTED (absolute paths removed) |
| `GRAVCERT_time.txt` | 32d40a64e231439d30d1b5ec574f2a09a29a0fa8b0c67c191143aacc26fbdae7 | 32d40a64e231439d30d1b5ec574f2a09a29a0fa8b0c67c191143aacc26fbdae7 | identical |
| `build_gravecert.sh` | 13deb0a27376f5ae0533ddb54f7b1505577afc92b1ea8d0d34a8bee1afd7a022 | 13deb0a27376f5ae0533ddb54f7b1505577afc92b1ea8d0d34a8bee1afd7a022 | identical |
| `gravecert_k0.json` | 5d87e7b08b024b956b6d8bc5a9032e4458c948b758ab19e63efa97f1c4632490 | 5d87e7b08b024b956b6d8bc5a9032e4458c948b758ab19e63efa97f1c4632490 | identical |
| `gravecert_k0.py` | ccea9cbdcf52183a6fc45b187848e6fb954afa925b28d90e5c8355e36e136406 | ccea9cbdcf52183a6fc45b187848e6fb954afa925b28d90e5c8355e36e136406 | identical |
| `mutate/GRAVCERT_MUTATE_M1.lean` | 0284c8ed35a932a01fab6ecf01b03c82fb0ab99494f70e5521fd637b5eef3c81 | 0284c8ed35a932a01fab6ecf01b03c82fb0ab99494f70e5521fd637b5eef3c81 | identical |
| `mutate/GRAVCERT_MUTATE_M2.lean` | 6b454221d00d0f2fc26adb760f0a14a7019a93d164226ef763f06d66ceb0d604 | 6b454221d00d0f2fc26adb760f0a14a7019a93d164226ef763f06d66ceb0d604 | identical |
| `mutate/GRAVCERT_MUTATE_M3.lean` | 14a6aa203079c989791f6765cd0eee38119657cfa3d08d0986577d6e530c23a7 | 14a6aa203079c989791f6765cd0eee38119657cfa3d08d0986577d6e530c23a7 | identical |
| `mutate/GRAVCERT_MUTATE_M4.lean` | e276882628c1869f9aeb9767431f98241cc6a86bfa019d99e21b0436d37c975b | e276882628c1869f9aeb9767431f98241cc6a86bfa019d99e21b0436d37c975b | identical |
| `mutate/GRAVCERT_MUTATE_M5.lean` | 3836d22e9568e78b02390fd7b4eac342224b99ed182cf7cad89403f990ccb651 | 3836d22e9568e78b02390fd7b4eac342224b99ed182cf7cad89403f990ccb651 | identical |
| `mutate/GRAVCERT_MUTATE_M6.lean` | 12b4f2b2d74a92cc5cc1ea016bcf3db2eb7d8e7422c0baca24a1701d39c81adc | 12b4f2b2d74a92cc5cc1ea016bcf3db2eb7d8e7422c0baca24a1701d39c81adc | identical |

Files: 20; identical: 18; redacted: 2.
