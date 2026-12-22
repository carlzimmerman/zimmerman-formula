# RLH1: published formulas used by both programs

Neutral share of hydrogen, Rahmati et al. 2013 (arXiv:1210.7808):

- Shielding fit A (their equation 14): G/G0 = 0.98 (1 + (n/ns)^1.64)^-2.28 + 0.02 (1 + n/ns)^-0.84.
- Shielding fit B (their Table A2, z = 0): G/G0 = 0.99 (1 + (n/n1)^2.83)^-1.86 + 0.01 (1 + n/n1)^-0.51, log10 n1 = -2.56.
- Shielding fit C (their Table A1, z = 0): G/G0 = 0.99 (1 + (n/n2)^1.29)^-3.98 + 0.01 (1 + n/n2)^-1.09, log10 n2 = -2.94.
- G0 and ns: HM01 8.34e-14 per s, 1.1e-3 per cm^3; HM12 2.27e-14, 5.1e-4; FG09 3.99e-14, 7.7e-4.
- Recombination a = 1.269e-13 L^1.503 / (1 + (L/0.522)^0.470)^1.923 cm^3/s, L = 315614 / T.
- Collisions b = 1.17e-10 sqrt(T) exp(-157809 / T) / (1 + sqrt(T / 1e5)) cm^3/s.
- Share x = (B - sqrt(B^2 - 4 A C)) / (2 A), A = a + b, B = 2 a + G/n + b, C = a.

n is the hydrogen number density per cm^3, T in K. Cold halo (NFW): M(<r) = M200 m(c r / r200) / m(c), m(y) = ln(1 + y) - y / (1 + y), 200 times the critical density with H0 = 67.77 km/s/Mpc; the halo runs on beyond r200 and the gas reaches the cosmic mean density, 10^-6.7 per cm^3, at infinity (their equations A7 to A9).
Flux to mass: M_HI = 2.36e5 D^2 S (D in Mpc, S in Jy km/s).
Heating time for word S: t = 1.5 (n_e + n_H + n_He) k T / (a n_e n_HII E), n_He = 0.0825 n_H, E = 5 eV of heat for each ionisation (3.9 eV for hydrogen in Haardt & Madau 2012, the rest for helium).
