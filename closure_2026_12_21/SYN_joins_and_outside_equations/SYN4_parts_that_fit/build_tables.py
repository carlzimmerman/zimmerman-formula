#!/usr/bin/env python3
"""SYN4: writes PARTS.tsv, CONFLICTS.tsv and GATES.tsv from the lists below (hand-made; every phrase is checked by syn4.py)."""
import os
HERE = os.path.dirname(os.path.abspath(__file__)); D = "closure_2026_12_21/"; N = D + "NWT_new_ways_to_a_theory/"; S = D + "SHO_shutoff_swing/"
P = dict(N3=N+"NWT3_instant_field/RESULT.md", N4=N+"NWT4_density_band/RESULT.md", N6=N+"NWT6_three_potentials/RESULT.md", N7=N+"NWT7_capped_cold/RESULT.md", N8=N+"NWT8_preferred_nonlocal/RESULT.md",
  N9=N+"NWT9_baryon_only_action/RESULT.md", N14=N+"NWT14_inverse_profile/RESULT.md", N15=N+"NWT15_ceiling_any_theory/RESULT.md", N16=N+"NWT16_origin_of_541/RESULT.md", N23=N+"NWT23_lorentz_gauge_clock/RESULT.md",
  N26=N+"NWT26_shrinking_reach/RESULT.md", N26o=N+"NWT26_shrinking_reach/nwt26.out", S25=S+"SHO25/RESULT.md", S30=S+"SHO30_healthy_model_a/RESULT.md", B2=S+"SHO39_disc_equation/BRIEF2.md", HSX=D+"HSX_healthy_screen_model_a/SYNTHESIS.md",
  MB=D+"MBF_moving_body_form_b/MBF1_solution/RESULT.md", CC=D+"CCF1_cooling_ceiling_forest/RESULT.md", FL=D+"FLP1_flip_shape_galaxies_clusters/RESULT.md", HB=D+"HBI1_horizon_bandwidth_inertia/RESULT.md",
  DC="closure_2026_12_10/DCS1_decoupled_cold_sector/RESULT.md", RM="README.md")
import glob
R = os.path.abspath(os.path.join(HERE, "../../.."))
P["S25"] = os.path.relpath([p for p in glob.glob(os.path.join(R, S, "SHO25*/RESULT.md"))][0], R)
parts = [ # id slot name does condition gates_met gates_lost source fitted_extra review requires
("FB","law+clock+cold","form B as carded","law on all mass, cold share carried as the clock's own charge","rules 5 and 6 as adopted","G1 G3 G4 G5 G6 G7 G8 G9 G14","G0b G2 G10c G11a","RM:22",0,"card",""),
("MAT","law","all-mass law on the clock's lapse, no screen","the framework's law from a written action","needs a clock rule and a separate cold part","G4 G5 G9","G10c; with LAM or PIC G14","S30:80; N3:35",0,"part",""),
("A9","law","baryon-only law with shrinking reach (NWT9 + NWT26, n 6 to 10)","the law reads baryons only, light bends as mass pulls, waves at c","cold sits on its own lapse; lambda's own growth 0.7 and not 1.4 per cent if LAM is used; wells stay healthy","G4 G5 G9; G14 if the growth condition holds","G10c; G11a with every graded cold part except CPROF on alt","N9:58-72; N26:42-45",2,"part",""),
("T3N","law","nonlocal law on the preferred slice, reach 2 to 3 Mpc","law holds today and in motion","cold must stay out of galaxies; forest scales need more","G4 G5 G14","G10c","N8:37-47",1,"no",""),
("TRI","law","three-potential law (TRIMOND)","meets Cassini; band only when a pair is treated as one body","tuned C and a1, one free function; no relativistic form","G1","G3 (1.4e4 times the Saturn line)","N6:61",2,"yes",""),
("RND","law","round relation with settling cloud","fits clean SPARC discs better than either rule alone","isolated discs only, no action","none (no gate reads it)","none graded","B2:5-28",1,"running",""),
("HBI","law","inertia formula","SPARC with nothing fitted","mechanism needs 93 to 105 Gyr of memory","none","G0b G1 G3 G5","HB:62-70",0,"yes",""),
("LAM","clock","-lambda K^2, lambda 9.2e-4 to 1.3e-3","cures the short-wave fault, keeps the law on bodies up to 600 km/s","cold part not on the clock; own growth 0.56 to 0.71 per cent (provisional, NWT26R)","with SCR: model A's rows","with MAT: G14","S30:55,106",1,"running",""),
("PIC","clock","leaf condition on the momentum (gauge-fixed)","no clock wave, law exact in motion, no resonance","never combined with a baryon-only law on NWT9's cold lapse","G4 G5 G9","with MAT: G14","N3:27-35",0,"no",""),
("GEO","clock+cold","free geometric clock: general relativity plus cold leftover","cold part with a free starting amount, no field added","law must come from outside the clock","none","galaxies reject the leftover (step 6)","N23:28-30",0,"no",""),
("CFREE","cold","separate ordinary cold component","CMB and growth as observed","","none alone","G11a G13a with either law","DC:98-100",0,"record",""),
("CWALL","cold","separate cold, never denser than 60 to 70 rho_crit","rotation, graded cluster key","a cause for the wall","graded G13a key within 2 (no word)","G11a (90.1 / 77.3 with a baryon-only law)","N7:40",1,"no",""),
("CPROF","cold","separate cold in NWT14's fitted profile","passes G11a: all-mass law both footings, baryon-only law alt","nobody knows a cause; fails the second lensing stack","G11a as stated","G11a canonical with a baryon-only law","N14:24",28,"no",""),
("LIQ","add-on","liquid as cause of the wall, heat removed by a further field","makes a wall and keeps structure growth","cluster-sized drop; a heat sink; computed only for a law that reads all mass","none of its own","none of its own","N4:35-42",1,"yes","CWALL"),
("SCR","add-on","model A's two-variable screen","G1, G2, G3, G6 together","field 1.778 to 1.90 and not the measured 2.32","G1 G2 G3 G6","none","S25:28-33",4,"yes","LAM|PIC|STB"),
("STB","add-on","high-pass stabiliser","keeps a clock-borne charge healthy at short waves","moving source, static limit, strong coupling, growth not computed","none shown","none shown","HSX:20-28",2,"part","FB"),
("MBF","add-on","carried charge keeps its law in motion","f at least 0.966 up to 600 km/s","isolated, mu_K 0 or 0.1 per Mpc, lambda 0","none of its own","none","MB:17-24",0,"running","FB"),
("IN16","add-on","one input for 5.41 per baryon","replaces one fitted number by another","mu_K at least 1.8e5 per Mpc","none","none","N16:1",0,"yes","FB"),
("SWI","add-on","constant switch 253/266 to 405/425 km/s","sorts galaxies, discs, groups and clusters","matter-level forest fails at 353/372","none of its own","none of its own","CC:57",1,"no",""),
]
H, Gt, SO, DV = "HARD", "GATE", "SCOPED OUT", "DERIVED"
conf = [ # a b kind src line phrase statement scope
("FB","LAM",H,"S30",28,"no lambda serves a clock-borne cold component","any constant lambda K^2 makes the clock's own cold charge grow at every wavelength","linear, constant lambda, S0 carrier; proved for the formula"),
("MBF","LAM",H,"MB",291,"needs lambda >= 9.2e-4","MBF1's solution has lambda 0; a lambda large enough for galaxies is 170 times over the growth bound for form B","record's numbers, 600 km/s"),
("IN16","LAM",H,"S30",28,"no lambda serves a clock-borne cold component","IN16's cold part is clock charge","as the first row"),
("STB","LAM",H,"HSX",32,"A constant lambda fails (SHO30)","the stabiliser is offered in place of constant lambda","separate and clock-borne branch, constant lambda"),
("FB","IN16",H,"N16",73,"mu_K <= 79 per Mpc","the one-input story needs mu_K at least 1.8e5 (2.5e4 without its plasma line); galaxies allow 79","the candidate as written; the gap is form B's old one"),
("MBF","IN16",H,"MB",28,"NOT EVALUABLE","at large mu_K there is no static law to carry along; MBF1's result stands only at mu_K 0 and 0.1","shown at 1e9; that 1.8e5 behaves the same is my reading"),
("GEO","MAT",H,"N23",39,"K(Q) is a constant","with the geometric clock the lapse gradient that carries the law is zero identically","functions of rate and acceleration only"),
("GEO","A9",H,"N23",40,"J(Y), the coupling to the lapse's gradient that carries the law, is a constant too","the same: A9's law term is A.D eta","functions of rate and acceleration only"),
("GEO","SCR",H,"N23",41,"The action contains no acceleration scale","the screen acts on the clock-carried law term, which is absent","as above"),
("GEO","T3N",H,"N8",58,"T3 would need a cold component that stays out of","T3 wants cold matter kept out of galaxies; GEO has nothing that holds it out (NWT23 line 57)","member T3; reach 2 to 3 Mpc"),
("T3N","CFREE",Gt,"N8",47,"0.105 / 0.120 dex against 0.066","the cold part falls into galaxies and is counted twice","DCS1's halo, read"),
("RND","MAT",H,"B2",32,"the action's disc field at all radii is rejected in clean discs","discs follow the round relation, not the field of the all-mass action","clean SPARC discs, isolated; no gate reads it"),
("RND","A9",H,"B2",32,"the action's disc field at all radii is rejected in clean discs","A9 has the same static field in a disc without cold mass","clean SPARC discs; same static equation"),
("RND","FB",H,"B2",32,"the action's disc field at all radii is rejected in clean discs","form B's static limit is the same kind of field","clean SPARC discs; a strain on form B, not a gate word"),
("FB","SWI",H,"CC",21,"897 FAIL / 650 FAIL","form B carries its own switch v*(z); a constant one in its place fails the matter-level forest","cooling ceiling 353/372 only; the flux forest holds; analytic counts agree"),
("MAT","CFREE",Gt,"DC",98,"1831.8 / 2514.5","the law reads the cold mass too: G11a and G13a lost","halo of 6.41 M_b"),
("MAT","CWALL",Gt,"N4",41,"FAILS at every wall tried","double count: G11a lost at every wall from 3 to 2000 rho_crit","law reads all mass"),
("MAT","LAM",Gt,"S30",80,"growth at z = 2 is 4.4 to 5.8 times","the clock rests on the web, the law is on there","lambda 4e-3 to 0.04; law without a range term"),
("MAT","PIC",Gt,"N3",35,"4.76 / 5.40","the same with an instant clock","NWT3 E4; law without a range term"),
("A9","CFREE",Gt,"DC",98,"130.7 / 149.1","G11a lost; G13a lost at -8.3 / -9.1 (line 100 there)","halo of 6.41 M_b; heavier halos are NWT28's question"),
("A9","CWALL",Gt,"N7",40,"G11a 90.1 / 77.3","G11a lost at the fitted wall","walls 60 to 80 / 50 to 70"),
("A9","CPROF",Gt,"N14",24,"84.10 / **73.54**","G11a lost on canonical for every smooth profile (certified), met on alt by 0.14","at most 5.41 M_b inside r_ta, 0.30 dex"),
("TRI","SCR",SO,"N6",62,"one a0","TRI's planets fail and SCR's cure exists only for a clock-carried law; nobody has joined them, so nobody states a conflict","unknown, not used"),
("A9","PIC",SO,"N3",45,"exclude each other here","NWT3 says a baryon-only law breaks G4. Its second metric carries baryons AND light and bends space. NWT9's second metric carries only the cold part and changes only its lapse (NWT9 line 65: only the trace K enters)","NWT3's constructions E2 and E3; does not cover A9"),
("A9","LIQ",SO,"N4",88,"is outside this model","NWT4's fail comes from the double count, which A9 removes","NWT4 with a law on all mass"),
("A9","T3N",SO,"N8",43,"2.0, 8.3 / 2.0, 9.2","forest scales fail for T3's reach; A9 uses its own range term","both are laws, so the slot rule already parts them"),
("FB","PIC",DV,"N3",39,"This holds because the slicing","PIC removes the clock's own momentum; form B stores its cold share exactly there (a charge that must flow)","my argument; NWT3 always used a separate cold field"),
("GEO","PIC",DV,"N3",39,"This holds because the slicing","the free clock's momentum is the cold leftover; PIC removes it (both sit in the CLOCK slot anyway)","my argument"),
]
card = "G1 G3 G4 G5 G6 G7 G8 G9 G14"
gates = [ # combo gate canonical alt src line basis
*[("FB",g,"HELD","HELD","RM",22,"card") for g in card.split()], ("FB","G0b","LOST","LOST","RM",26,"card"),("FB","G2","LOST","LOST","RM",27,"card"),("FB","G10c","LOST","LOST","RM",28,"card"),("FB","G11a","LOST","LOST","RM",29,"card"),
*[(l,"G10c","LOST","LOST","S25",35,"graded, as the law does") for l in ("MAT","A9")], ("MAT","G10c","LOST","LOST","S25",35,"graded"),
*[(c,g,"HELD","HELD",s,n,b) for c,b in (("MAT+LAM","graded"),("A9+LAM","graded on paper")) for g,s,n in (("G4","S30" if c[0]=="M" else "N9",1 if c[0]=="M" else 65),("G5","N9",63),("G9","N9",66))],
("MAT+LAM","G14","LOST","LOST","S30",80,"graded"),("MAT+PIC","G14","LOST","LOST","N3",35,"graded"),
*[(c,g,"HELD","HELD","N3",n,b) for c,b in (("MAT+PIC","graded"),("A9+PIC","CARRIED")) for g,n in (("G4",32),("G5",33),("G9",34))],
("A9+LAM","G14","HELD","HELD","N26",45,"condition: lambda's own growth 0.7"),("A9+PIC","G14","HELD","HELD","N26o",57,"CARRIED: law part alone, lambda's share none"),
*[(c+"+SCR",g,"HELD","HELD","S25",n,b) for c,b in (("MAT+LAM","graded"),("A9+LAM","carried from model A by identity"),("MAT+PIC","CARRIED"),("A9+PIC","CARRIED")) for g,n in (("G1",28),("G2",29),("G3",31),("G6",32))],
*[("FB+STB+SCR",g,"HELD","HELD","S25",n,"CARRIED; static limit with the charge missing (HSX line 26)") for g,n in (("G1",28),("G2",29),("G3",31),("G6",32))],
*[("FB+STB",g,"OPEN","OPEN","HSX",n,"not computed") for g,n in (("G8",27),("G14",28))],
("MAT+CFREE","G11a","LOST","LOST","DC",98,"graded"),("MAT+CFREE","G13a","LOST","LOST","DC",100,"graded"),("MAT+CWALL","G11a","LOST","LOST","N4",41,"graded"),("MAT+CPROF","G11a","HELD","HELD","N14",24,"fitted target"),
("A9+CFREE","G11a","LOST","LOST","DC",98,"graded"),("A9+CFREE","G13a","LOST","LOST","DC",100,"graded"),("A9+CWALL","G11a","LOST","LOST","N7",40,"graded"),("A9+CPROF","G11a","LOST","HELD","N14",24,"fitted target"),
("TRI","G1","HELD","HELD","N6",3,"step 2 passed"),("TRI","G2","OPEN","OPEN","N6",11,"above the band with the two-body force"),("TRI","G3","LOST","LOST","N6",61,"graded"),("TRI+CFREE","G11a","LOST","LOST","DC",98,"same round law, reads all mass"),
("HBI","G0b","LOST","LOST","HB",70,"no action"),("HBI","G1","LOST","LOST","HB",66,"needs a screen"),("HBI","G3","LOST","LOST","HB",64,"Sun's motion"),("HBI","G5","LOST","LOST","HB",65,"light sees baryons alone"),
("T3N","G4","HELD","HELD","N8",26,"graded"),("T3N","G5","HELD","HELD","N8",26,"graded"),("T3N","G14","HELD","HELD","N8",42,"first clause"),("T3N+CFREE","G11a","LOST","LOST","DC",98,"same round law, reads all mass"),
("T3N+CWALL","G11a","LOST","LOST","N4",41,"same round law, reads all mass"),("TRI+CWALL","G11a","LOST","LOST","N4",41,"same round law, reads all mass"),("T3N","G1","LOST","LOST","N8",51,"unscreened"),
]
def w(name, head, rows):
    with open(os.path.join(HERE, name), "w") as f: f.write("\t".join(head) + "\n" + "\n".join("\t".join(str(c) for c in r) for r in rows) + "\n")
ex = lambda s: "; ".join(P[q.split(":")[0]] + ":" + q.split(":")[1] for q in s.split("; "))
w("PARTS.tsv", "id slot part does conditions gates_met gates_lost source fitted_numbers_beyond_kappa_5.41_Lstar review requires".split(), [r[:7] + (ex(r[7]),) + r[8:] for r in parts])
nm = {r[0]: r[2] for r in parts}
w("CONFLICTS.tsv", "a b kind file line quoted_phrase what_it_means scope_in_the_source a_name b_name".split(), [(a, b, k, P[s], n, ph, m, sc, nm[a], nm[b]) for a, b, k, s, n, ph, m, sc in conf])
seen = []; [seen.append(g) for g in gates if g not in seen]
w("GATES.tsv", "combination gate canonical alt file line basis".split(), [(c, g, x, y, P[s], n, b) for c, g, x, y, s, n, b in seen])
