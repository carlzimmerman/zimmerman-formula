# U320 SEAL

Sealed 2026-11-19, BEFORE the paper's rotation-curve figure (Fig. 9) or Table 5 or SPARC DDO 161's rotmod file was read in this lane
(the lane is not blind: LIT3's note quoting the cored fit's rough outer level was seen; see PREDICTION.md). SHA-256 (`shasum -a 256`).
`python3 u320.py` reproduces u320.out, prediction_table.csv and u320_results.json byte for byte (checked twice).

| file | SHA-256 |
|---|---|
| PREDICTION.md | 897fce180f61bf72e9bc0e9256ba20fb715c84e3fda69b57e4b8936b3bc0cfa8 |
| prediction_table.csv | 8e5f17e389ab3d735d255f71c79c5607835e3f125251179c3a111817ef5596f3 |
| u320.py | 8678e95169526062efe049038e2a4d63476df95a913fe4cfc676cb2a5dd24f66 |
| u320_grade.py | 03e7f00ceac4569bf4107b8a8f54dbe2b02314081c9ef5e82856bab629c2da45 |
| u320.out | 2468018bfdcb44625972e47a140b92f2a55a2b9b0f7ee78add5c84b318b9746a |
| u320_mut.out | 7450236ed73a85d6573b985c1bac4f9923aabea5c4acd9bfae698b4cf0e9b24f |
| u320_results.json | 337918a2985434ad98c270db7d3054c26c6ffed27319db91b93af983ea887c8e |
| extract_gas_profile.py | 9b423df9074a26a939a555fde91bdb452d26c4758a77054b26667c0822da7e26 |
| inputs/sigma_gas_fig.csv | a2bc140643f6cf19463703a57a54da4b15cbf12f0402539656178b6053c53bee |
| ../../_external_data/u320/src/figures/combined_gas_massdens.pdf | 7ef236c1bdd77459c275efb455b148860ef35c105068369a11538e9d8f282a7f |

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
