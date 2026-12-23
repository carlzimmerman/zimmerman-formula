# RFM2 departures and notes

- **D1, the flow in C7.** The page asks for the unevenness of theta and does not say how fast the charge flows. The first run of the program took the worst that can be thought of, all charge of a group falling at 600 km/s at once down to 1 kpc, and read 1.3e-4 on alt, just over the line of 1e-4; everything else passed. RFM1 had taken a mean flow of a tenth of the body's speed, which its reader did not object to, and that is used now: a body at rest or in balance has no mean flow at all. The worst case is still printed beside each number.
- **D2, a division by zero** in the pairs of bodies of C2, where two bodies both lie below the threshold and have no field energy: the difference is now measured in y_c times the charge. No line was moved.
