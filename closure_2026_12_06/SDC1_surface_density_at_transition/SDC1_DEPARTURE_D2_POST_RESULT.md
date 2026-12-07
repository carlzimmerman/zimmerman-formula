# SDC1 departure D2 (POST RESULT): the frozen criteria named the wrong function as "the record's law"

SDC1_CRITERIA.md called g = g_bar / (1 - exp(-sqrt(g_bar/a0))) "the record's law". That is the RAR fitting kernel (README key
equations). The standing law is g^2/(a0 + g) = g_N (STANDING.md), i.e. nu = 1/2 + sqrt(1/4 + 1/y) (PA11 RESULT says so too).
Fix forward: sdc1.py takes LAW=simple for the standing law; the default (LAW unset) reproduces sdc1.out byte for byte (checked,
SHA-256 prefix dc835010d1f3030e, after removing the added "law" key). New outputs sdc1_simple.out / sdc1_simple_MUTATE.out.
The SPARC medians are unchanged (they do not depend on the law); only the law's predicted value moves.
Standing law: nu(1) = (1 + sqrt 5)/2, column (nu(1) - 1) a0/(pi G) = (sqrt 5 - 1) a0/(2 pi G) = 1.2361 a0/(2 pi G);
log10 = 2.121 (canonical) / 2.203 (alt). Words with the standing law: canonical PRIMARY LAW PREFERRED (d_law 0.071,
d_half 0.163, SE 0.040), BRACKET a0/2piG PREFERRED -> NOT DECIDED (UPSILON); alt PRIMARY NOT DECIDED (d_law -0.019,
d_half 0.073, SE 0.073), BRACKET a0/2piG PREFERRED -> NOT DECIDED (UPSILON). Same words as the RAR-kernel run, which is now
information. Mutation: NO WORD. Lean SDC1_D2.lean: sqrt 5 - 1 > 1 (5 > 4); SDC1_D2_MUTATE.lean must fail.
