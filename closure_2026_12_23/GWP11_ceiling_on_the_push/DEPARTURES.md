# GWP11 departures and notes

Written before any voting run was started, unless a line says otherwise.

- **D1, known answer (b), the separate minimiser.** It is a cutting-plane method on linear programs. In its first form it stopped 1e-7 short of the least energy, the fixed tolerance of the solver, and its potential differed from the program's by up to 5.5e-3 of y_c. The program's energy was the lower of the two in every case. The minimiser now zooms in on its best point, and the two agree to 1e-7. The program was not touched.
- **D2, the lone ball** has s_c = 60 km/s, so that it passes the ceiling (GWP7's 100 km/s leaves it mostly below), and a heavier ball was added. No step had to be made finer: energy strays by 0.0001 to 0.006, where 0.02 is allowed.
- **D3, the ladder says nothing.** Its known answer KA3 fails: these round halos without any push need 0.39 to 0.82 of what simulated halos need, 1 of 6 bins within 35 per cent, 5 asked. The page says that then the ladder says nothing and the rest stands. The control runs are GWP10's.
- **D4, GWP7's line as its program reads it:** every distance from 2 kpc to R/2, and R itself (as in GWP7 and GWP9).
- **D5, galaxies of 3e11 Msun** have a half-mass radius of 11.1 kpc here (8 kpc x 3^0.3). GWP7's table has 11.0. *(This line first said that GWP7 had used 2 kpc for that weight. It had not. Found before the first grade, put right after it.)*
- **D6,** the stress row "another seed, nodes" is run as two rows, as the page's list has it.
- **D7, rows stopped.** The rows were stopped after 60 of 192 runs (all of "loss time 1 Gyr", nothing complete after it) to make room for the relativistic form. When the blind program came back with another word for the clusters, they were not taken up again.
