"""CXC2, after the first words, no vote: does a slower start of form B's own clock (n = 1) reach the scene later, after its galaxies have turned round once? (DEPARTURES.md, D8)
  python3 -B cxc2_patient.py R b start [n]      one run without the early stop: prints whether, when and how fast the galaxies get to 721 kpc
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, time
import cxc2
R, b, vf = map(float, sys.argv[1:4]); n = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
s = dict(kind='clock', n=n, R=R, b=b, v=2700, m=0.015, G=1.0, dx=1.0, cold='clock', fgas=0.17, ml=1.0, vote=False, patient=True); t0 = time.time(); r = cxc2.one(s, vf)
print('n %g R %g b %g start x%.2f: %s   %.0f s' % (n, R, b, vf, 'at 721 kpc %.2f Gyr after the closest passage, %.0f km/s' % (r['t'], 1000 * r['v']) if r['S'] else 'never gets there, farthest %.0f kpc' % (1000 * r['top']), time.time() - t0))
