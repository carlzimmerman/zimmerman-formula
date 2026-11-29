# FRD1 SEAL

Sealed 2026-11-19, before any FRIDA rotation curve is public. SHA-256 (`shasum -a 256`). Re-running
`python3 frd1.py` reproduces the tables and logs byte for byte (checked twice). A commit of this folder
fixes the date in the repository; until then these hashes are the seal.

| file | SHA-256 |
|---|---|
| PREDICTION.md | 9ca24e1f453c1de8d98d7644d49b33fd4bed928c4a8089a9468289cc9ccf8154 |
| prediction_table.csv | 6bc28f77ac26598d5e7600a16a775324166e3bbe66e6386257ef880620345a82 |
| prediction_curves.csv | 3a4779933f0bbd1f4e32b3c01230b294a97ea8f3a93544900c1d5e93af2d6bbd |
| frd1.py | e56e0aec38dbaf95a47ddaf335d8bcca00166035049c8b6d3cce2b0761b9ecb6 |
| frd1_grade.py | a2372299854e71e2c3729e9a0bc7cedcd8393337a75c15870d68363803e2c1a1 |
| frd1.out | 3fb6b2f7f7b2dfe8a72a0d897c37d35722a351113788e5435893bd4708d6e92f |
| frd1_mut.out | e4f051269fb3f1d4b8c245a3861afe5a94f5467bd3ae2d3ab665a250b6ecc51f |
| frd1_results.json | 347ffc7783d7cad84d1080114a2db9e21a4827f6e7355a4bd1c6cd4560b3bc6f |
| inputs/leisman2017_table1_mrt.txt | a5a1926664b5330dc7ab3e71dceb77ade89cc9e24b56b3977fb170aab9662c24 |
| inputs/janowiecki2019_tableA_rows.tex | afde37c4cfa2863e903de048cc850a78028d24869d652e4461d5366b0baac4b5 |
| inputs/sigma_hi/AGC103435_SigmaHI.dat | f77924eaf03be25a7027bee66f4afdc00b266d5ef4f64e45b36890f2decf761f |
| inputs/sigma_hi/AGC114905_SigmaHI.dat | 59574aa8d9260376702ef39aac758583670eb631f40059e08fde42d7c74684ee |
| inputs/sigma_hi/AGC121790_SigmaHI.dat | ab126405db2d9d76c81fffb4067bfb16a75fb30c9b2599cf14ec96fd958d30f5 |
| inputs/sigma_hi/AGC189096_SigmaHI.dat | 7b4fea37cc4d1f7e94eb98d2cd8724da51c56563d8677fdad7928b5196644a23 |
| inputs/sigma_hi/AGC198477_SigmaHI.dat | 83937bc1da6005fb0470dcad458fce8e490891cdc759c17b696668def40ee76e |
| inputs/sigma_hi/AGC198540_SigmaHI.dat | 565a4f5214a582225650b2faca2d75b749140107b3f1fbc7580b60198562f486 |
| inputs/sigma_hi/AGC219199_SigmaHI.dat | 1c6e1b0ab6c3276999c45b23700f5b5f13f710a810f700fdf84504a32b7b13e0 |
| inputs/sigma_hi/AGC226721_SigmaHI.dat | ace9ad3246ee883435779196abf7b161003090f2d73dc5b29487cbaadb4a2cbf |
| inputs/sigma_hi/AGC238961_SigmaHI.dat | 71ac9d83c10479416d845a81b17f661052f7c75d9c50cc63c0f2e962bb433d2b |
| inputs/sigma_hi/AGC238984_SigmaHI.dat | e9ffaed01fc5dfa649bad81195b947b49892b7729a217fa6315b614104b214e6 |
| inputs/sigma_hi/AGC242019_SigmaHI.dat | 5a46edd8e678e19dfffb9f4cdf60071b9fae150f556bb80811b79d8a48c3ea1e |
| inputs/sigma_hi/AGC258576_SigmaHI.dat | 3c7e0815e6a8b4e7389c3f4760f552c5e6f678b93081caca65412c5d8a4cd096 |

Sources: the Sigma_HI files are the FRIDA programme website's downloads, as linked in FRIDA I (arXiv 2611.14635,
Sect. 3.3); the Leisman+2017 table is the journal's machine-readable Table 1 (ApJ 842, 133); the Janowiecki+2019
rows are copied from the arXiv source of 1906.11543 (Table A).

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
