#!/usr/bin/env python3
"""FCB1, check 5: F of a moving body from fcb1_frame.py against the second derivation (second_reader/, by an AI agent that had not seen
this lane's formula). Exits 1 if any case differs by more than 5 per cent."""
import os
import re
import sys
import numpy as np
from fcb1_frame import Body, polytrope
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'second_reader')
star, ball = Body(polytrope(3.), 160, 1.3), Body(lambda r: 0*r+3/(4*np.pi))
w = []
for l in open(os.path.join(D, 'c_fix.out')):
    n = l.split()
    if len(n) == 6 and re.match(r'[\d.]+$', n[0]):
        w.append(('star-like', float(n[0]), star.F(float(n[0]))[0], float(n[4])))
t = open(os.path.join(D, 'e_final.out')).read()
for q in (1., 21.2):
    w.append(('uniform', q, ball.F(q)[0], float(re.search(r'q=%g: (?:F= )?([\d.]+)' % q, t).group(1))))
for k in w:
    print('%-10s X = %-6g F here %.6f, there %.6f, differ by %.0e' % (k+(abs(k[2]/k[3]-1),)))
top = max(abs(k[2]/k[3]-1) for k in w)
print('%d cases, largest difference %.0e: %s' % (len(w), top, 'AGREE' if top < .05 and len(w) > 8 else 'DO NOT AGREE'))
sys.exit(0 if top < .05 and len(w) > 8 else 1)
