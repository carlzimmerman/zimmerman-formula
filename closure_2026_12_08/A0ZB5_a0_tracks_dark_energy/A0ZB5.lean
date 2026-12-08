/- A0ZB5 power words (a0zb5.json, run 2). Units 1e-6 of each sample's statistic. UNPOWERED iff |S| / sigma_tot < 2.8416,
   i.e. 10000 |S| < 28416 sigma_tot (the 80 % two-sided 2-sigma rule in the Gaussian limit). decide only. Adopts nothing. -/
namespace A0ZB5
theorem S1Can_unpowered : 10000 * 48805 < 28416 * 336783 := by decide  -- |S| 48805, sigma_tot 336783
theorem S1Alt_unpowered : 10000 * 48805 < 28416 * 336783 := by decide  -- |S| 48805, sigma_tot 336783
theorem S2Can_unpowered : 10000 * 113435 < 28416 * 427653 := by decide  -- |S| 113435, sigma_tot 427653
theorem S2Alt_unpowered : 10000 * 113435 < 28416 * 422827 := by decide  -- |S| 113435, sigma_tot 422827
theorem S3Can_unpowered : 10000 * 5780 < 28416 * 40767 := by decide  -- |S| 5780, sigma_tot 40767
theorem S3Alt_unpowered : 10000 * 6336 < 28416 * 40058 := by decide  -- |S| 6336, sigma_tot 40058
theorem S4Can_unpowered : 10000 * 139382 < 28416 * 1147982 := by decide  -- |S| 139382, sigma_tot 1147982
theorem S4Alt_unpowered : 10000 * 139371 < 28416 * 1139445 := by decide  -- |S| 139371, sigma_tot 1139445
end A0ZB5
