# LPF1 departure D1 (POST RESULT; reporting only)
lpf1.py printed each window end as the last passing grid value (grid step 4.7 % in s). The criteria ask for linear
interpolation in log s. lpf1_edges.py reads lpf1.out and interpolates: rms crossing 0.0660, U crossing between 0.50 (passes)
and 0.49 (fails), taken at 0.495; the U crossing on the low side at 0.805. No number in lpf1.out changes.
