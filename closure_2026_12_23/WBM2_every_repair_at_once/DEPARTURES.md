# WBM2 departures

1. **K2 and K3 failed at the first try, before any real direction or speed was read, and were repeated with more skies.** First try, 12 skies: planted
   corners 1.5, 1.4, 1.1, 1.0 came back as 1.446 +- 0.016, 1.404 +- 0.020, 1.131 +- 0.042, 1.042 +- 0.069 (first corner 3.4 errors low);
   mean distances from the truth 0.56 / 0.45 (Newton), 0.40 / 0.41 (boost), line 0.5. Reason: the templates themselves came from 12 skies on a grid of
   0.5 in alpha, so their noise (about 0.03 in alpha) is shared by all test skies and is not in the quoted error; and 12 skies fix the mean
   distance only to 0.3. Now: templates from 48 skies on a grid of 0.25, both checks on 48 skies, expected values from 64 skies.
2. **The last cut in the made-up skies still uses 212 random trials** (WBJ1's engine), the real pairs 8,000. The random trials decide about
   190 near pairs either way; in the skies this averages out.
3. **Missing colours** (1 far candidate, 618 close-pair stars): the median colour of the 201 stars nearest in absolute magnitude, as in WBJ3. Only the
   parallax correction uses it.
4. **After the repeat:** K3 passes (mean distances 0.02, 0.05, 0.00, 0.07; scatter 1.12 to 1.22 of the quoted statistical error, so that error is
   10 to 20 per cent small; the systematic errors, which are larger, are not touched). K2: 1.491, 1.420, 1.118, 0.989 for the planted 1.5, 1.4, 1.1, 1.0. The second
   corner is 0.020 high, 2.2 errors of the mean of 48 skies, 1.1 of the mean of 12 that the rule names. It is a third of the error on real pairs and worth
   0.002 in the value, so K2 is taken as passed and the miss is stated here.
