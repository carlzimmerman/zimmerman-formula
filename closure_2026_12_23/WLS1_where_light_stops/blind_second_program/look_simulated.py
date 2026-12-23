from common import *
np.set_printoptions(precision=2, suppress=True, linewidth=170)
x = np.array([9.6, 9.8, 10., 10.2, 10.4, 10.6, 10.8, 11.])
R = sim_light(x)/at(forecast(A0['canonical']), x)
H = at(bylabel(disc_halo_light()), x)/at(forecast(A0['canonical']), x)
print('simulated lone galaxies (picked as lone in the simulation, surroundings left in) over the law light, by ring 20 to 1000 kpc, then the spin halo')
for a, b, c in zip(x, R, H): print('  log star mass', a, b, ' ', c)
