# SYN16 blind second program (parts A and B)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. SYN16's own code was not opened.

## Part A as coded (cover.py, fitA.py, robust.py)
- Pull: SYN14 repeat's shell integral, reach screen off: h = Int dlnr <F - 3 n(n.F)>, F = W(|g_N|/a0) g_N, W(y) = sqrt(1/4+1/y) - 1/2, out to 12 Mpc, sources = the disc's own mass and the covering neighbours only (2 kpc softening). Newton's part of the neighbour's pull is left out, as in SYN15.
- R_3 = 52.7 kpc (M_b/1e10)^(1/3). own: d < R_3(neighbour). either: or d < R_3(disc). group: or neighbour and disc both within R_3(whole group mass, disc included) of the drawn centre of mass, for groups of 2 or more with (G M a0)^(1/4) <= 668.5 / 807.9 km/s. Pairs closer than 5 kpc on the sky left out.
- Depths, 24 draws, H0 70: disc's group of 5+: disc and members each from (R^2 + s^2 + rc^2)^-1.4, rc = max(50 kpc, Rg/4), cut at 3 max(Rg, 0.3 Mpc). Smaller own groups and other groups' centres: (1 + (r/7 Mpc)^-1.8) exp(-(H0 s - dv)^2 / 2 (280 km/s)^2). Members of other groups of 5+: the group profile; of 2 to 4: Gaussian of width Rg. Groups with |dv| > 1500 km/s left out.
- Forecast f = B(q,h) (h_v/a0) x seeing loss, h_v = pull along the disc's sky normal; mean and scatter over draws. B from SYN15's blind table, log-log in q. The table starts at q 0.3; I ran the same solver at q 0.01, 0.03, 0.1, 100 (low.out) because 1206 / 1567 discs lie below 0.3.
- Fit: SYN14 repeat's fit.py; error = larger of likelihood and 400 sign flips. Taken out: median pull over all 24 draws above 0.2 of the law's own pull at 3 R_d (N/2 + sqrt(N^2/4 + N a0), exponential disc).

### Results
== canonical q 16/50/84 [0.219 0.459 2.828] beyond B table: 5 0 ; below 0.3: 1206
-- own: covered in >=half of draws 75, in any 254, mean per draw 84; median pull of covered/a0 0.0737 (16/84 0.0373 0.1104) = 6.9e-12 m/s2; per covered draw 0.0835; ditto over law at 3Rd 0.201; taken out 38; covered left 37
  h 0.1 A -0.000 +- 0.021 (lik 0.021 flips 0.004) 0.55/err 26.7 (0.55-A)/err 26.8 RULED OUT  max|f| 0.0543
     top 1% out: A -0.066 +- 0.186, (0.55-A)/err 3.3
     turned 90: +0.007 +- 0.053
     wrong disc: +0.007 +- 0.014
     mock 0: mean +0.003 +- 0.003 scatter 0.019 stated(lik) 0.024
     mock 1: mean +1.008 +- 0.020 scatter 0.129 stated(lik) 0.113
  h 0.2 A -0.000 +- 0.020 (lik 0.020 flips 0.007) 0.55/err 27.6 (0.55-A)/err 27.6 RULED OUT  max|f| 0.056
  h 0.3 A -0.000 +- 0.019 (lik 0.019 flips 0.003) 0.55/err 28.4 (0.55-A)/err 28.4 RULED OUT  max|f| 0.0578
-- either: covered in >=half of draws 104, in any 329, mean per draw 116; median pull of covered/a0 0.0519 (16/84 0.0135 0.1017) = 4.86e-12 m/s2; per covered draw 0.0629; ditto over law at 3Rd 0.121; taken out 40; covered left 64
  h 0.1 A -0.001 +- 0.022 (lik 0.022 flips 0.009) 0.55/err 24.6 (0.55-A)/err 24.6 RULED OUT  max|f| 0.0543
     top 1% out: A -0.280 +- 0.266, (0.55-A)/err 3.1
     turned 90: +0.009 +- 0.040
     wrong disc: +0.010 +- 0.013
     mock 0: mean +0.002 +- 0.003 scatter 0.018 stated(lik) 0.031
     mock 1: mean +1.068 +- 0.019 scatter 0.121 stated(lik) 0.118
  h 0.2 A -0.001 +- 0.022 (lik 0.022 flips 0.004) 0.55/err 25.3 (0.55-A)/err 25.4 RULED OUT  max|f| 0.056
  h 0.3 A -0.001 +- 0.021 (lik 0.021 flips 0.003) 0.55/err 26.0 (0.55-A)/err 26.0 RULED OUT  max|f| 0.0578
-- group: covered in >=half of draws 190, in any 485, mean per draw 199; median pull of covered/a0 0.0354 (16/84 0.0139 0.0913) = 3.32e-12 m/s2; per covered draw 0.0420; ditto over law at 3Rd 0.102; taken out 57; covered left 133
  h 0.1 A -0.121 +- 0.082 (lik 0.067 flips 0.082) 0.55/err 6.7 (0.55-A)/err 8.2 RULED OUT  max|f| 0.00527
     top 1% out: A +0.017 +- 0.293, (0.55-A)/err 1.8
     turned 90: -0.243 +- 0.207
     wrong disc: +0.033 +- 0.024
     mock 0: mean +0.019 +- 0.014 scatter 0.088 stated(lik) 0.075
     mock 1: mean +1.054 +- 0.011 scatter 0.073 stated(lik) 0.093
  h 0.2 A -0.117 +- 0.080 (lik 0.064 flips 0.080) 0.55/err 6.9 (0.55-A)/err 8.4 RULED OUT  max|f| 0.00546
  h 0.3 A -0.113 +- 0.080 (lik 0.062 flips 0.080) 0.55/err 6.9 (0.55-A)/err 8.3 RULED OUT  max|f| 0.00565

== alt q 16/50/84 [0.181 0.38  2.34 ] beyond B table: 7 0 ; below 0.3: 1567
-- own: covered in >=half of draws 75, in any 254, mean per draw 84; median pull of covered/a0 0.0676 (16/84 0.0342 0.1018) = 7.64e-12 m/s2; per covered draw 0.0766; ditto over law at 3Rd 0.205; taken out 38; covered left 37
  h 0.1 A -0.001 +- 0.023 (lik 0.023 flips 0.009) 0.55/err 24.2 (0.55-A)/err 24.2 RULED OUT  max|f| 0.0499
     top 1% out: A -0.044 +- 0.173, (0.55-A)/err 3.4
     turned 90: +0.008 +- 0.054
     wrong disc: +0.007 +- 0.014
     mock 0: mean +0.003 +- 0.003 scatter 0.018 stated(lik) 0.026
     mock 1: mean +1.007 +- 0.020 scatter 0.126 stated(lik) 0.111
  h 0.2 A -0.001 +- 0.022 (lik 0.022 flips 0.009) 0.55/err 24.9 (0.55-A)/err 25.0 RULED OUT  max|f| 0.0515
  h 0.3 A -0.001 +- 0.021 (lik 0.021 flips 0.007) 0.55/err 25.7 (0.55-A)/err 25.7 RULED OUT  max|f| 0.0531
-- either: covered in >=half of draws 104, in any 329, mean per draw 116; median pull of covered/a0 0.0475 (16/84 0.0123 0.0933) = 5.37e-12 m/s2; per covered draw 0.0576; ditto over law at 3Rd 0.125; taken out 41; covered left 63
  h 0.1 A -0.002 +- 0.028 (lik 0.028 flips 0.011) 0.55/err 19.5 (0.55-A)/err 19.6 RULED OUT  max|f| 0.0499
     top 1% out: A -0.260 +- 0.254, (0.55-A)/err 3.2
     turned 90: +0.007 +- 0.054
     wrong disc: -0.034 +- 0.029
     mock 0: mean -0.001 +- 0.004 scatter 0.025 stated(lik) 0.028
     mock 1: mean +1.078 +- 0.017 scatter 0.111 stated(lik) 0.116
  h 0.2 A -0.002 +- 0.028 (lik 0.028 flips 0.007) 0.55/err 20.0 (0.55-A)/err 20.1 RULED OUT  max|f| 0.0515
  h 0.3 A -0.002 +- 0.027 (lik 0.027 flips 0.013) 0.55/err 20.4 (0.55-A)/err 20.5 RULED OUT  max|f| 0.0531
-- group: covered in >=half of draws 190, in any 485, mean per draw 199; median pull of covered/a0 0.0324 (16/84 0.0127 0.0837) = 3.66e-12 m/s2; per covered draw 0.0384; ditto over law at 3Rd 0.105; taken out 57; covered left 133
  h 0.1 A -0.118 +- 0.080 (lik 0.065 flips 0.080) 0.55/err 6.9 (0.55-A)/err 8.4 RULED OUT  max|f| 0.00539
     top 1% out: A +0.082 +- 0.243, (0.55-A)/err 1.9
     turned 90: -0.233 +- 0.208
     wrong disc: -0.010 +- 0.018
     mock 0: mean -0.017 +- 0.013 scatter 0.080 stated(lik) 0.072
     mock 1: mean +1.056 +- 0.013 scatter 0.085 stated(lik) 0.090
  h 0.2 A -0.114 +- 0.077 (lik 0.063 flips 0.077) 0.55/err 7.1 (0.55-A)/err 8.6 RULED OUT  max|f| 0.00558
  h 0.3 A -0.110 +- 0.072 (lik 0.060 flips 0.072) 0.55/err 7.6 (0.55-A)/err 9.1 RULED OUT  max|f| 0.00578

### What carries the words (post hoc, h 0.1)
== canonical
-- own : information shares of the first 1,3,10,30 discs [0.04 0.12 0.32 0.68] ; effective number 51.1
    disc 3669 q 0.009 covered 0.46 median pull/law3Rd 0.000 (when covered 5.662) forecast -0.0543 +- 0.0659 measured -0.0003 +- 0.0001
    disc 1298 q 0.210 covered 0.46 median pull/law3Rd 0.000 (when covered 0.405) forecast -0.0041 +- 0.0046 measured +0.0009 +- 0.0000
    disc  111 q 0.190 covered 0.46 median pull/law3Rd 0.000 (when covered 0.357) forecast -0.0036 +- 0.0040 measured +0.0037 +- 0.0003
    disc 1644 q 0.393 covered 0.38 median pull/law3Rd 0.000 (when covered 0.641) forecast +0.0047 +- 0.0065 measured +0.0030 +- 0.0002
    disc 2971 q 0.312 covered 0.46 median pull/law3Rd 0.000 (when covered 0.462) forecast +0.0025 +- 0.0027 measured +0.0007 +- 0.0001
    disc 3614 q 0.180 covered 0.33 median pull/law3Rd 0.000 (when covered 0.621) forecast -0.0053 +- 0.0075 measured +0.0018 +- 0.0001
   cut on pull when covered (left out 127, covered-half left 28):  A -0.245 +- 0.232  0.55/err 2.4  (0.55-A)/err 3.4
   without the 1 discs that count most:  A -0.081 +- 0.080  0.55/err 6.9  (0.55-A)/err 7.9
   without the 3 discs that count most:  A -0.033 +- 0.086  0.55/err 6.4  (0.55-A)/err 6.8
   without the 10 discs that count most:  A -0.030 +- 0.075  0.55/err 7.4  (0.55-A)/err 7.8
   q below 0.3 read as 0.3:  A -0.042 +- 0.089  0.55/err 6.2  (0.55-A)/err 6.6
-- either : information shares of the first 1,3,10,30 discs [0.04 0.11 0.3  0.64] ; effective number 57.2
    disc 3669 q 0.009 covered 0.46 median pull/law3Rd 0.000 (when covered 5.662) forecast -0.0543 +- 0.0659 measured -0.0003 +- 0.0001
    disc 1298 q 0.210 covered 0.46 median pull/law3Rd 0.000 (when covered 0.405) forecast -0.0041 +- 0.0046 measured +0.0009 +- 0.0000
    disc  111 q 0.190 covered 0.46 median pull/law3Rd 0.000 (when covered 0.357) forecast -0.0036 +- 0.0040 measured +0.0037 +- 0.0003
    disc 2909 q 0.105 covered 0.50 median pull/law3Rd 0.119 (when covered 0.334) forecast -0.0028 +- 0.0030 measured +0.0013 +- 0.0001
    disc 2276 q 0.137 covered 0.46 median pull/law3Rd 0.000 (when covered 0.237) forecast -0.0028 +- 0.0031 measured +0.0009 +- 0.0001
    disc 1644 q 0.393 covered 0.38 median pull/law3Rd 0.000 (when covered 0.641) forecast +0.0047 +- 0.0065 measured +0.0030 +- 0.0002
   cut on pull when covered (left out 126, covered-half left 55):  A -0.387 +- 0.224  0.55/err 2.5  (0.55-A)/err 4.2
   without the 1 discs that count most:  A -0.093 +- 0.076  0.55/err 7.3  (0.55-A)/err 8.5
   without the 3 discs that count most:  A -0.051 +- 0.079  0.55/err 7.0  (0.55-A)/err 7.7
   without the 10 discs that count most:  A -0.036 +- 0.073  0.55/err 7.5  (0.55-A)/err 8.0
   q below 0.3 read as 0.3:  A -0.077 +- 0.089  0.55/err 6.2  (0.55-A)/err 7.0
-- group : information shares of the first 1,3,10,30 discs [0.03 0.08 0.23 0.51] ; effective number 84.7
    disc 2719 q 0.391 covered 0.92 median pull/law3Rd 0.148 (when covered 0.150) forecast +0.0028 +- 0.0014 measured -0.0005 +- 0.0002
    disc 3110 q 0.186 covered 0.58 median pull/law3Rd 0.183 (when covered 0.239) forecast +0.0032 +- 0.0030 measured -0.0003 +- 0.0002
    disc  111 q 0.190 covered 0.50 median pull/law3Rd 0.126 (when covered 0.357) forecast -0.0038 +- 0.0039 measured +0.0037 +- 0.0003
    disc 2959 q 0.734 covered 0.58 median pull/law3Rd 0.185 (when covered 0.209) forecast +0.0027 +- 0.0023 measured +0.0015 +- 0.0001
    disc   16 q 0.389 covered 0.83 median pull/law3Rd 0.113 (when covered 0.127) forecast -0.0022 +- 0.0013 measured +0.0023 +- 0.0001
    disc 1298 q 0.210 covered 0.46 median pull/law3Rd 0.000 (when covered 0.405) forecast -0.0041 +- 0.0046 measured +0.0009 +- 0.0000
   cut on pull when covered (left out 147, covered-half left 121):  A -0.195 +- 0.138  0.55/err 4.0  (0.55-A)/err 5.4
   without the 1 discs that count most:  A -0.121 +- 0.085  0.55/err 6.5  (0.55-A)/err 7.9
   without the 3 discs that count most:  A -0.091 +- 0.076  0.55/err 7.3  (0.55-A)/err 8.5
   without the 10 discs that count most:  A -0.092 +- 0.083  0.55/err 6.6  (0.55-A)/err 7.7
   q below 0.3 read as 0.3:  A -0.130 +- 0.093  0.55/err 5.9  (0.55-A)/err 7.3

== alt
-- own : information shares of the first 1,3,10,30 discs [0.04 0.12 0.31 0.68] ; effective number 52.6
    disc 3669 q 0.007 covered 0.46 median pull/law3Rd 0.000 (when covered 5.728) forecast -0.0499 +- 0.0607 measured -0.0003 +- 0.0001
    disc 1298 q 0.174 covered 0.46 median pull/law3Rd 0.000 (when covered 0.410) forecast -0.0042 +- 0.0048 measured +0.0009 +- 0.0000
    disc  111 q 0.158 covered 0.46 median pull/law3Rd 0.000 (when covered 0.362) forecast -0.0037 +- 0.0041 measured +0.0037 +- 0.0003
    disc 2971 q 0.258 covered 0.46 median pull/law3Rd 0.000 (when covered 0.468) forecast +0.0025 +- 0.0028 measured +0.0007 +- 0.0001
    disc 1644 q 0.325 covered 0.38 median pull/law3Rd 0.000 (when covered 0.651) forecast +0.0049 +- 0.0067 measured +0.0030 +- 0.0002
    disc 3614 q 0.149 covered 0.33 median pull/law3Rd 0.000 (when covered 0.628) forecast -0.0054 +- 0.0076 measured +0.0018 +- 0.0001
   cut on pull when covered (left out 129, covered-half left 28):  A -0.256 +- 0.216  0.55/err 2.6  (0.55-A)/err 3.7
   without the 1 discs that count most:  A -0.079 +- 0.077  0.55/err 7.1  (0.55-A)/err 8.2
   without the 3 discs that count most:  A -0.033 +- 0.083  0.55/err 6.6  (0.55-A)/err 7.0
   without the 10 discs that count most:  A -0.030 +- 0.072  0.55/err 7.6  (0.55-A)/err 8.1
   q below 0.3 read as 0.3:  A -0.048 +- 0.097  0.55/err 5.7  (0.55-A)/err 6.2
-- either : information shares of the first 1,3,10,30 discs [0.04 0.11 0.3  0.64] ; effective number 58.2
    disc 3669 q 0.007 covered 0.46 median pull/law3Rd 0.000 (when covered 5.728) forecast -0.0499 +- 0.0607 measured -0.0003 +- 0.0001
    disc 1298 q 0.174 covered 0.46 median pull/law3Rd 0.000 (when covered 0.410) forecast -0.0042 +- 0.0048 measured +0.0009 +- 0.0000
    disc  111 q 0.158 covered 0.46 median pull/law3Rd 0.000 (when covered 0.362) forecast -0.0037 +- 0.0041 measured +0.0037 +- 0.0003
    disc 2909 q 0.087 covered 0.50 median pull/law3Rd 0.120 (when covered 0.338) forecast -0.0029 +- 0.0030 measured +0.0013 +- 0.0001
    disc 2276 q 0.113 covered 0.46 median pull/law3Rd 0.000 (when covered 0.239) forecast -0.0029 +- 0.0032 measured +0.0009 +- 0.0001
    disc 2719 q 0.324 covered 0.54 median pull/law3Rd 0.150 (when covered 0.170) forecast +0.0022 +- 0.0021 measured -0.0005 +- 0.0002
   cut on pull when covered (left out 127, covered-half left 55):  A -0.370 +- 0.211  0.55/err 2.6  (0.55-A)/err 4.4
   without the 1 discs that count most:  A -0.100 +- 0.073  0.55/err 7.5  (0.55-A)/err 8.9
   without the 3 discs that count most:  A -0.061 +- 0.076  0.55/err 7.2  (0.55-A)/err 8.0
   without the 10 discs that count most:  A -0.049 +- 0.074  0.55/err 7.5  (0.55-A)/err 8.1
   q below 0.3 read as 0.3:  A -0.101 +- 0.093  0.55/err 5.9  (0.55-A)/err 7.0
-- group : information shares of the first 1,3,10,30 discs [0.04 0.08 0.22 0.5 ] ; effective number 86.5
    disc 2719 q 0.324 covered 0.92 median pull/law3Rd 0.150 (when covered 0.152) forecast +0.0029 +- 0.0015 measured -0.0005 +- 0.0002
    disc 3110 q 0.154 covered 0.58 median pull/law3Rd 0.184 (when covered 0.241) forecast +0.0033 +- 0.0030 measured -0.0003 +- 0.0002
    disc  111 q 0.158 covered 0.50 median pull/law3Rd 0.127 (when covered 0.361) forecast -0.0038 +- 0.0040 measured +0.0037 +- 0.0003
    disc 2959 q 0.607 covered 0.58 median pull/law3Rd 0.188 (when covered 0.212) forecast +0.0028 +- 0.0024 measured +0.0015 +- 0.0001
    disc   16 q 0.321 covered 0.83 median pull/law3Rd 0.115 (when covered 0.128) forecast -0.0022 +- 0.0014 measured +0.0023 +- 0.0001
    disc 1298 q 0.174 covered 0.46 median pull/law3Rd 0.000 (when covered 0.410) forecast -0.0042 +- 0.0048 measured +0.0009 +- 0.0000
   cut on pull when covered (left out 150, covered-half left 119):  A -0.208 +- 0.138  0.55/err 4.0  (0.55-A)/err 5.5
   without the 1 discs that count most:  A -0.118 +- 0.076  0.55/err 7.2  (0.55-A)/err 8.8
   without the 3 discs that count most:  A -0.089 +- 0.069  0.55/err 8.0  (0.55-A)/err 9.3
   without the 10 discs that count most:  A -0.097 +- 0.085  0.55/err 6.5  (0.55-A)/err 7.6
   q below 0.3 read as 0.3:  A -0.138 +- 0.085  0.55/err 6.5  (0.55-A)/err 8.1

### Shell pull against the two-body force (deep-limit value minus half Newton; only approximate at the closest pair)
1e+10 1e+10 r 0.04 pull/a0 0.0488 over exact(deep - half Newton) 1.004 scatter 0.002; Newton part left out/a0 0.0093
1e+10 1e+11 r 0.08 pull/a0 0.1130 over exact(deep - half Newton) 1.004 scatter 0.002; Newton part left out/a0 0.0233
1e+10 1e+11 r 0.03 pull/a0 0.2579 over exact(deep - half Newton) 1.039 scatter 0.001; Newton part left out/a0 0.1655
3e+09 1e+12 r 0.20 pull/a0 0.1676 over exact(deep - half Newton) 1.001 scatter 0.001; Newton part left out/a0 0.0372
1e+11 1e+10 r 0.08 pull/a0 0.0113 over exact(deep - half Newton) 1.008 scatter 0.012; Newton part left out/a0 0.0023

## Part B as coded (shield.py, fem.py of the SYN15 repeat)
Push p(R) = u inside R_s, e(R) + (u - e(R_s))(R_s/R)^3 outside; S c = Int m B_i (p - mean p), S the unshielded stiffness; w1 per a0 of outside pull. Entries are R_s:w1. h 0.2.
q 0.3 h 0.2 unshielded, 2-D load -0.15982, ring load -0.15982
q 0.3 u 1 0.01:-0.15974 0.5:-0.11006 1:-0.08778 2:-0.08012 3:-0.04659 5:-0.00986 8:-0.00072 12:-0.00002 100:-0.00000  mean push 0.955 0.941 0.996 1.000
q 0.3 u 0 0.01:-0.15948 0.5:0.07971 1:0.26919 2:0.25306 3:0.12372 5:0.02630 8:0.00215 12:0.00005 100:0.00000  mean push 0.783 0.197 0.011 0.000
q 1 h 0.2 unshielded, 2-D load -0.07173, ring load -0.07173
q 1 u 1 0.01:-0.07170 0.5:-0.05063 1:-0.04060 2:-0.03732 3:-0.02238 5:-0.00492 8:-0.00037 12:-0.00001 100:-0.00000  mean push 0.963 0.948 0.996 1.000
q 1 u 0 0.01:-0.07157 0.5:0.04620 1:0.14234 2:0.13498 3:0.06658 5:0.01424 8:0.00117 12:0.00003 100:0.00000  mean push 0.791 0.203 0.012 0.000
q 3 h 0.2 unshielded, 2-D load -0.03007, ring load -0.03007
q 3 u 1 0.01:-0.03006 0.5:-0.02202 1:-0.01782 2:-0.01655 3:-0.01043 5:-0.00244 8:-0.00019 12:-0.00000 100:-0.00000  mean push 0.972 0.957 0.996 1.000
q 3 u 0 0.01:-0.03000 0.5:0.02780 1:0.07695 2:0.07403 3:0.03710 5:0.00804 8:0.00067 12:0.00002 100:0.00000  mean push 0.800 0.212 0.012 0.000
q 10 h 0.2 unshielded, 2-D load -0.00913, ring load -0.00913
q 10 u 1 0.01:-0.00913 0.5:-0.00706 1:-0.00582 2:-0.00549 3:-0.00377 5:-0.00100 8:-0.00009 12:-0.00000 100:-0.00000  mean push 0.984 0.970 0.997 1.000
q 10 u 0 0.01:-0.00910 0.5:0.01490 1:0.03643 2:0.03594 3:0.01862 5:0.00416 8:0.00035 12:0.00001 100:0.00000  mean push 0.812 0.226 0.013 0.000

Finer mesh and 36 in place of 20 radial intervals, q 1; R_s 0.5, 1, 2, 3, 5 for u 1, then u 0. The fourth combination (fine mesh, 36) is reported only if a line is there:
{} 20 [-0.05063, -0.0406, -0.03732, -0.02238, -0.00492, 0.0462, 0.14234, 0.13498, 0.06658, 0.01424]
{} 36 [-0.05063, -0.04059, -0.03733, -0.0224, -0.00492, 0.04619, 0.14237, 0.13504, 0.06662, 0.01423]
{'nR': 170, 'nz': 110} 20 [-0.05065, -0.04059, -0.03732, -0.02238, -0.00492, 0.04608, 0.14243, 0.13498, 0.06656, 0.01424]
{'nR': 170, 'nz': 110} 36 [-0.05065, -0.04059, -0.03733, -0.02239, -0.00492, 0.04607, 0.14247, 0.13503, 0.0666, 0.01423]

Low q and q 100, unshielded:
q 0.01 h 0.1 unshielded, 2-D load -1.03065, ring load -1.03065
q 0.01 h 0.2 unshielded, 2-D load -1.06358, ring load -1.06358
q 0.01 h 0.3 unshielded, 2-D load -1.09717, ring load -1.09717
q 0.03 h 0.1 unshielded, 2-D load -0.57606, ring load -0.57606
q 0.03 h 0.2 unshielded, 2-D load -0.59499, ring load -0.59499
q 0.03 h 0.3 unshielded, 2-D load -0.61431, ring load -0.61431
q 0.1 h 0.1 unshielded, 2-D load -0.29604, ring load -0.29604
q 0.1 h 0.2 unshielded, 2-D load -0.30629, ring load -0.30629
q 0.1 h 0.3 unshielded, 2-D load -0.31679, ring load -0.31679
q 100 h 0.1 unshielded, 2-D load -0.00036, ring load -0.00036
q 100 h 0.2 unshielded, 2-D load -0.00038, ring load -0.00038
q 100 h 0.3 unshielded, 2-D load -0.00041, ring load -0.00041

## Not done
- The control with R_3 = 6 Mpc against SYN15's reach-free pulls.
- SYN15's other checks (i band, lone discs, thinned halos), and R_s in units of sqrt(G M_b/g_out).

## Failures on the way
- fine.py first crashed (it reused the stiffness of the other radial grid); mended.

## Doubts
- The frozen cut uses the median over all draws. A disc covered in fewer than half of them has median 0 and is never taken out, however strong its pull when covered. Disc 3669 (q 0.007 / 0.009, so a doubtful mass or size) has a pull of 5.7 times the law's own when covered, where the linear bend means nothing, and it alone gives the very small errors of own and either.
- With the cut made on the median of the covered draws, own and either read NO POWER; group keeps RULED OUT, 5.4 / 5.5.
- With the top 1 per cent of forecasts out (39 or 40 discs) group too falls to 1.8 / 1.9: NO POWER. The whole test rests on some 50 to 90 discs.
- Whether a close neighbour covers a disc is a draw from a depth model, not a measurement.
