"""Do clusters that end at the very middle stay in the forecast, and are they blurred by the centring error? Run before the distances were opened. Needs BSP_CACHE."""
import numpy as np
import bsp_model as B
import bsp_sample as Q

print("Information only: adopts nothing. No cluster distance is read here.")
want = 1 - np.exp(-0.5 * (0.15 / Q.SIG_C) ** 2)
fine = np.zeros(len(B.X_EDGES))
fine[0] = 1.0                                  # everything inside the first edge, 0.01
seen = Q.BLUR @ fine
print(f"1. all clusters at r < 0.01: kept {seen.sum():.6f}, seen inside 0.15 {seen[:Q.IN].sum():.4f}, exact for r = 0 {want:.4f}")
g = Q.load("canonical")
fake = {"cdf": np.where(np.isnan(g["cdf"]), np.nan, 1.0).astype(np.float32), "mid": g["mid"]}
P = Q.tables(fake)[0]
print(f"2. the same through the whole chain (errors of mass and radius, field): seen inside 0.15 {P[..., :Q.IN].sum(-1).min():.4f} to {P[..., :Q.IN].sum(-1).max():.4f}")
for foot in ("canonical", "alt"):
    c = Q.load(foot)["cdf"]
    u = np.isfinite(c).all((2, 3, 4, 5, 6))
    c = c[u]
    print(f"3. {foot}: share inside the first edge (kept, not dropped) in L, H, S at 10 Gyr, mean over the grid: "
          + " ".join(f"{x:.3f}" for x in c[:, :, :, :, 1, 0].mean((0, 2, 3))) + f"; share inside the last edge, smallest {c[..., 1, -1].min():.5f} (start 6.5)")
# what the forecast would be if they were lost
import bsp_grade as GD
for foot in ("canonical", "alt"):
    g = Q.load(foot)
    a = Q.tables(g)[0]
    b = Q.tables({"cdf": g["cdf"] - g["cdf"][..., :1], "mid": g["mid"]})[0]
    for w, wd in enumerate(B.WORLDS):
        x = [(p[w, 2][:, GD.DB == 1].sum(-1) / p[w, 2][:, Q.IN:].sum(-1)).mean() for p in (a, b)]
        print(f"4. {foot} {wd} start 2: mean share at 0.15 to 0.5 among those beyond 0.15: as committed {x[0]:.3f}; if the innermost were lost {x[1]:.3f}")
