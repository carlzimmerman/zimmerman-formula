"""
ECS3: the tables of RESULT.md, gathered from the .out files, and one more check that is not on the frozen page:
soon after the meeting the extra volume of the slice without pull over the held one has to grow as (time since the meeting)^(3/(1-s)),
because near p everything has one shape, only its size grows, and the size goes as (time)^(1/(1-s)).
Nothing is computed here from the physics; run it last.
"""
import os, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
rd = lambda f: open(os.path.join(HERE, f)).read()
SH = ('0.90', '0.50', '0.20', '0.05', '0.01')
short = lambda k: ('%g' % float(k))


def rate_at(block, t=1e-3):
    """the centre's rate when it has t M of its own time left, between the two nearest rows (straight line in logarithms)"""
    q = np.log(np.array([(float(x), float(y)) for x, y in re.findall(r'own time left (\S+) M .*?rate +([\d.]+)', block)]))
    return np.exp(np.interp(np.log(t), q[::-1, 0], q[::-1, 1]))


# ---------------------------------------------------------------- the meeting
rows, A, B, C = [], rd('ecs3_caseA.out'), rd('ecs3_caseB.out'), rd('ecs3_caseC.out')
head = {l.split()[0]: l.split() for l in A.splitlines() if re.match(r' +0\.\d\d +0\.', l)}
pw = r'power from the slices ([\d.]+) .*formula ([\d.]+)   off (\S+) .*no S:? ([\d.]+) \(off (\S+) per cent\)'
for b in re.split(r'\nshift ', A)[1:]:
    h = head[b[:4]]; m = re.search(pw, b); rows.append(('A', b[:4], h[3], h[4], h[6], rate_at(b), m[2], m[1], m[3], m[5]))
for b in re.split(r'\nshift ', B)[1:]:
    m = re.search(pw, b); rows.append(('B', b[:4], re.search(r'mirror moment ([\d.]+)', b)[1], '0', '0', rate_at(b), m[2], m[1], m[3], m[5]))
for b in re.split(r'\nlambda = ', C)[1:]:
    m = re.search(pw, b); h = re.search(r'depth ([\d.]+)  n (\S+) .*T_p/M (\S+)', b)
    rows.append(('C', b.split(':')[0], h[1], h[2], h[3], rate_at(b), m[2], m[1], m[3], m[5]))
print('the meeting: case, parameter, depth, tilt, far time in M, rate of the centre with 0.001 M of own time left, power by the formula, from the slices, miss, without the gas pressure (per cent)')
for r in rows: print('   %s %-5s %.5f %+.5f %9.4f  %.4f  %.5f %.5f  %s  %s' % (r[0], r[1], float(r[2]), float(r[3]), float(r[4]), r[5], float(r[6]), float(r[7]), r[8], r[9]))
print('   largest miss of the power %.1e' % max(float(r[8]) for r in rows))
S = {(r[0], r[1]): float(r[6]) for r in rows}

# ---------------------------------------------------------------- after the meeting
pat = re.compile(r'T_p +\+ *([\d.]+) M  C/M\^2: without pull ([+\-\d.]+).*?held.*? ([+\-][\d.]+)   extra volume of the first \(M\^3\): (?:.*?) ([\d.e+\-]+), from C in time ([\d.e+\-]+) \(off (\S+?)\)')
files = [(('A', k), 'ecs3_caseA_after_%s.out' % short(k)) for k in SH]+[(('B', k), 'ecs3_caseB_after_%s.out' % short(k)) for k in SH]
files += [(('C', '1/%d' % i), 'ecs3_caseC_after_%d.out' % i) for i in (32, 20)]
print('after the meeting: case, parameter, time in M, C/M^2 without pull, held, extra volume in M^3, the two ways differ by'); E, off = {}, []
for k, f in files:
    t = rd(f); ok = re.search(r'without pull: (True|False).*?(?:held ones|first ray): (True|False)', t)
    for m in pat.finditer(t):
        E.setdefault(k, []).append((float(m[1]), float(m[4]))); off.append((float(m[6]), k, m[1]))
        print('   %s %-5s %6s  %14s %14s   %.4g   %s' % (k+(m[1], m[2], m[3], float(m[4]), m[6])))
    print('      far time runs one way, without pull and held: %s, %s' % (ok[1], ok[2]))
print('   %d moments; largest difference of the two ways %.1e (%s %s, %s M after); smallest extra volume %.1e M^3' % ((len(off),)+(max(off)[0],)+max(off)[1]+(max(off)[2],)+(min(v for q in E.values() for _, v in q),)))

# ---------------------------------------------------------------- growth of the extra volume
print('growth of the extra volume against (time)^(3/(1-s)): ratio of the volumes at 0.1 and 0.01 M, and at 1 and 0.1 M, against the pure power')
top = 0.0
for k, q in E.items():
    v = dict(q); p = 3/(1-S[k]); a, b = v[0.1]/v[0.01]/10**p-1, v[1.0]/v[0.1]/10**p-1; top = max(top, abs(a))
    print('   %s %-5s power %.4f   off %+.1e and %+.1e' % (k+(p, a, b)))
print('   largest miss from 0.01 to 0.1 M: %.1e' % top)

# ---------------------------------------------------------------- smooth cores
print('smooth core: gap to the slice without pull, as a share of the distance to the held slice')
last = []
for k in SH:
    t = rd('ecs3_coreA_%s.out' % short(k))
    for dT in (1, 10):
        g = [(m[1], m[2]) for m in re.finditer(r'eps = b_0/(\d+) .*?T_p \+ +%d M: C/M\^2 \S+ gap (\S+) of' % dT, t)]; last.append(float(g[-1][1]))
        print('   A %s  %2d M after: ' % (k, dT)+', '.join('b_0/%s %s' % q for q in g))
for i in (32, 20):
    t = rd('ecs3_coreC_%d.out' % i).split('T_p +1 M')[1].split('T_p +10 M')
    for dT, x in zip((1, 10), t):
        g = re.findall(r'eps = (\S+) v_0: .*?gap (?:below )?(\S+) of', x); last.append(float(g[-1][1]))
        print('   C 1/%d  %2d M after: ' % (i, dT)+', '.join('%s v_0 %s' % q for q in g))
print('   largest gap at the smallest core %.1e' % max(last))
