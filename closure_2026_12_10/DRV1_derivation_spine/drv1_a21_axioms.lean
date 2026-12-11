import BHS1.H.Bifurcation

-- K1 (BHS1 A10, Lambda = 0): PG clocks at the bifurcation sphere
#print axioms BHS1H.A10.pg_metric
#print axioms BHS1H.A10.kruskal_UV
#print axioms BHS1H.A10.Tp_kruskal
#print axioms BHS1H.A10.Tm_kruskal
#print axioms BHS1H.A10.hPG_cont
#print axioms BHS1H.A10.Tp_atBot
#print axioms BHS1H.A10.Tm_atTop
#print axioms BHS1H.A10.bifurcation_path
#print axioms BHS1H.A10.no_limit_Tp
#print axioms BHS1H.A10.no_limit_Tm
#print axioms BHS1H.A10.gPG_hasDeriv
#print axioms BHS1H.A10.gPG_deriv_pos
#print axioms BHS1H.A10.branches_differ
#check @BHS1H.A10.no_limit_Tp
#check @BHS1H.A10.branches_differ
