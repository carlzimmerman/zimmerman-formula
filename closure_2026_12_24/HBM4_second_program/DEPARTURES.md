# HBM4 second program: failed or changed steps

1. **Line integral, before any planted sky or real line.** On a made-up spectrum the first version gave empty values (5
   of 19,932 table cells), all for Vrot sin i near 250 km/s, where the line's horns cross the window's edge. Repaired
   with finer steps in the centre (every 5 km/s instead of 20) for Vrot sin i of 190 km/s and more. Both versions agree
   elsewhere to 0.0001 in ln L.
2. **First test of the galaxy likelihood** was off by up to 0.4 in ln L for the brightest lines. The cause was the test,
   not the program: it read the table with straight lines between nodes. With the program's own smooth reading the two
   agree within 0.03 (`out_test_model.txt`).
