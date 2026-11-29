"""STP1 POST HOC (AMENDMENTS A4): smooth-profile sink fraction of the C-C term at beta_max over t0, against the recorded
(clip-dominated) loss of the A3 TERM arm. Sdot ~ f_osc |S| 2 pi / T_circ(x_k), |S| ~ 1.5 (stp1_numbers S(<x_k)).
Usage: python3 -I -B stp1_sink_estimate.py > stp1_sink_estimate.out. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import json, math
d = json.load(open('stp1_shells_A3_term.json')); out = []
for r in d['rows']:
    xk = r['x_k']; vl = math.sqrt((1 + xk) / xk); T = 2 * math.pi * xk / vl
    Sdot = r['f_osc'] * 1.5 * 2 * math.pi / T
    out.append(r['Gamma'] * Sdot**2 * r['t0'] / max(r['KE_held'], 1e-9))
print('smooth sink fraction over t0 at beta_max: %.1e - %.1e' % (min(out), max(out)))
print('recorded loss/KE_held (clip-dominated):', '%.2f-%.2f' % (min(r['E_loss'] / r['KE_held'] for r in d['rows']), max(r['E_loss'] / r['KE_held'] for r in d['rows'])))
print('Sdot2 recorded avg: %.1e-%.1e' % (min(r['E_loss'] / r['Gamma'] / r['t0'] for r in d['rows']), max(r['E_loss'] / r['Gamma'] / r['t0'] for r in d['rows'])))
