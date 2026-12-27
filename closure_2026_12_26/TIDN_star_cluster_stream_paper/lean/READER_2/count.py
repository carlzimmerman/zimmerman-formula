R="""stretch squeeze squeeze_near_the_sun energy_kept held two_doors door
tidal_radius tide_over_pull quarter_and_half tide_in_a_spread_cluster spread_cluster_at_a_quarter newtons_doors newtons_door_energy last_surface law_solved law_at_least laws_door laws_door_is_one law_holds newton_door_energy_at_half doors_250 doors_80_to_2900 law_factor_250 laws_doors_250 law_keeps_250
best_line slope_is_growth steady_has_no_slope two_frames upright_and_steady distance_drops_out view depth_drops_out field_stars field_stars_seen
mean_cos2a fifteen_per_cent Q_tells on_a_fixed_circle round_on_a_circle
uneven depthBM_solves depthBM_mass pulls_BM drawn_out longer_everywhere drawn_out_speeds depthM_solves pulls_M depthM_mass law_L law_K numbers_near_the_sun standard_law standard_law_near_the_sun""".split()
W="held_is_not_empty law_keeps_250_is_not_empty thins_is_not_empty a_cluster_in_balance".split()
N=open("names.txt").read().split(); F=[n for n in N if n.startswith("false_")]
assert len(set(N))==121 and set(R+W)<=set(N)
H=[n for n in N if n not in R+W+F]
for k,v in(("RESULTS",R),("HELPERS",H),("EXAMPLES (conditions can be met)",W),("FALSE VERSIONS",F)): print(f"{k}: {len(v)}\n"+", ".join(v)+"\n")
