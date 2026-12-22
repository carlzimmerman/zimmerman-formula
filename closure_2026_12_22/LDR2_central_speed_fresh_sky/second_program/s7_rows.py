"""Step 7: stress rows. usage: s7_rows.py canonical|alt first last (rows by number)"""
import sys, os, json, numpy as np, core as c, real
P, D = real.load(); foot, i0, i1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); z = P['h5_z']; th = P['p5_R']/1000/P['h5_da'][P['p5_h']]*206264.8
rows = [('main', {}), ('W = 2.1 for all stars', dict(one=2.1)), ('gas 0.3 for the slow', dict(gas_slow=.3)), ('pairs weighted', dict(pairw=True)), ('pairs 30-200 kpc', dict(rmax=200.)), ('pairs 75-300 kpc', dict(rmin=75.)),
 ('z below 0.07', dict(hostcut=z < .07)), ('z above 0.07', dict(hostcut=z >= .07)), ('lines 180 / 215', dict(lines=(180, 215))), ('lines 200 / 235', dict(lines=(200, 235))), ('lone by 0.3 dex', dict(tag='3')), ('lone by 0.7 dex', dict(tag='7')),
 ('orbits beta +0.25', dict(beta=.25)), ('orbits beta -0.25', dict(beta=-.25)), ('two-body force', dict(twobody=True)), ('speeds with errors below 7%', dict(hostcut=P['h5_Serr'] < .07)),
 ('only pairs wider than 55 arcsec', dict(paircut=th > 55., cfib=1e-9)), ('fibre loss ignored', dict(cfib=1.)), ('red with probability > 0.95', dict(hostcut=P['h5_pred'] > .95)), ('red with probability > 0.99', dict(hostcut=P['h5_pred'] > .99)),
 ('|dv| < 1000', dict(vmax=1000.)), ('unrelated free to climb inward', dict(tilt=True)), ('no redshift error taken off', dict(epair=0.)), ('Sigma_Re above 120 only', dict(smin=120)), ('companions red only', dict(paircut=P['p5_red'])), ('companions blue only', dict(paircut=~P['p5_red'])),
 ('W from JAM table 2', dict(wtag='t2')), ('W from JAM table 5', dict(wtag='t5')), ('W from JAM table 8', dict(wtag='t8')), ('W inside Re, table 4', dict(wtag='re')), ('log M 10.6 to 11.8', dict(mlo=10.6)), ('log M 11.1 to 11.8', dict(mlo=11.1)), ('only gas-free: W + 0.05', dict(gas=0.0)),
 ('no lone neighbour within 0.5-0.7 dex', dict(hostcut=P['h5_mdiff'] < -.7)), ('pairs 30-120 kpc', dict(rmax=120.)), ('pairs 120-300 kpc', dict(rmin=120.)), ('30-120 kpc, red > 0.95, speed err < 7%', dict(rmax=120., hostcut=(P['h5_pred'] > .95) & (P['h5_Serr'] < .07)))]
if __name__ == '__main__':
    for i in range(i0, min(i1, len(rows))):
        nm, k = rows[i]; o = real.run(P, D, foot, nd=30, seed=50 + i, middle=False, **k); o['name'] = nm; json.dump(o, open(os.path.join(c.HERE, 'tmp', 'row_%s_%02d.json' % (foot, i)), 'w')); print(real.line(nm, o), flush=True)
