"""TRN1B q1_kept.py: what a stream keeps between meetings, tested with numbers in a made-up uneven space-time that changes with time.
H = (g^mn (pi - m psi n)_m (pi - m psi n)_n + M^2)/2, psi = f y + kap, n_m = -N d_m T (T the clock). All bits are carried from slice to slice of the clock."""
import numpy as np
K = [(.7, .4, .3, .5, .2), (.3, .6, -.5, .4, 1.1), (-.5, .3, .6, .7, 2.), (.6, -.5, .4, .3, .6), (.4, .5, .5, -.6, 2.6), (.5, .7, -.3, .2, .9), (-.4, .2, .7, .6, 1.7), (.8, .3, .2, .4, .1), (.2, -.6, .5, .5, 3.), (.6, .4, -.6, .3, .4), (.5, .3, .4, .8, 1.3), (.3, .5, .6, .2, 2.2)]
w = lambda k, X: np.sin(K[k][0]*X[0]+K[k][1]*X[1]+K[k][2]*X[2]+K[k][3]*X[3]+K[k][4])
def lower(X):
    g = np.zeros((4, 4)+X.shape[1:]); e = .08; g[0, 0] = -1+e*w(0, X); c = 1
    for i in range(1, 4):
        g[i, i] = 1+e*w(c, X); g[0, i] = g[i, 0] = .5*e*w(c+3, X); c += 1
    g[1, 2] = g[2, 1] = .5*e*w(7, X); g[1, 3] = g[3, 1] = .5*e*w(8, X); g[2, 3] = g[3, 2] = .5*e*w(9, X); return g
clock = lambda X: X[0]+.15*w(10, X); psi = lambda X: .1*w(11, X)+.05*X[1]
D = lambda f, X, h=1e-4: np.array([(8*(f(X+h*E[m])-f(X-h*E[m]))-(f(X+2*h*E[m])-f(X-2*h*E[m])))/(12*h) for m in range(4)]); E = np.eye(4)[:, :, None]
def upper(X): return np.moveaxis(np.linalg.inv(np.moveaxis(lower(X), (0, 1), (-2, -1))), (-2, -1), (0, 1))
def n(X, twist=0):
    d = D(clock, X); gi = upper(X); N = (-np.einsum('mna,ma,na->a', gi, d, d))**-.5; v = -N*d
    if twist: v = v+twist*np.array([0*X[0], np.sin(X[2]), 0*X[0], 0*X[0]])     # planted wrong: not the slope of any clock
    return v
def Ham(X, P, M, tw): q = P-psi(X)*n(X, tw); return .5*(np.einsum('mna,ma,na->a', upper(X), q, q)+M*M)
def rhs(X, P, M, tw):
    q = P-psi(X)*n(X, tw); u = np.einsum('mna,na->ma', upper(X), q); F = -D(lambda Y: Ham(Y, P, M, tw), X, 3e-4); s = np.einsum('ma,ma->a', D(clock, X), u); return u/s, F/s
def run(M, tw=0, twall=2., steps=200, m=128):
    a = 2*np.pi*np.arange(m)/m; X = np.array([0*a, .8*np.cos(a), .6*np.sin(a)+.2*np.cos(2*a), .3*np.sin(a)])
    for _ in range(30): X[0] -= clock(X)                                       # start on the slice T = 0
    p = np.array([0*a, .10*np.sin(X[2])+.05, -.2*X[1], .1*np.cos(X[1])]); gi = upper(X); A_ = gi[0, 0]; B = np.einsum('ia,ia->a', gi[0, 1:], p[1:]); C = np.einsum('ija,ia,ja->a', gi[1:, 1:], p[1:], p[1:])+M*M; p[0] = (-B+np.sqrt(B*B-A_*C))/A_
    if p[0].mean() > 0: p[0] = (-B-np.sqrt(B*B-A_*C))/A_
    P = p+psi(X)*n(X, tw); dl = lambda Y: np.real(np.fft.ifft(1j*np.fft.fftfreq(m, 1/m)*np.fft.fft(Y, axis=-1), axis=-1)); circ = lambda: ((P*dl(X)).sum(0).mean()*2*np.pi, ((P-psi(X)*n(X, tw))*dl(X)).sum(0).mean()*2*np.pi)
    c0 = circ(); h = twall/steps; warm = 0
    for _ in range(steps):
        x1, p1 = rhs(X, P, M, tw); x2, p2 = rhs(X+.5*h*x1, P+.5*h*p1, M, tw); x3, p3 = rhs(X+.5*h*x2, P+.5*h*p2, M, tw); x4, p4 = rhs(X+h*x3, P+h*p3, M, tw)
        tau = M*0+1/np.einsum('ma,ma->a', D(clock, X+.5*h*x2), np.einsum('mna,na->ma', upper(X+.5*h*x2), P+.5*h*p2-psi(X+.5*h*x2)*n(X+.5*h*x2, tw)))   # ds/dT at mid step
        warm += h*(tau*M*dl(M)).mean()*2*np.pi; X = X+h*(x1+2*x2+2*x3+x4)/6; P = P+h*(p1+2*p2+2*p3+p4)/6
    return c0, circ(), warm, np.abs(Ham(X, P, M, tw)).max(), np.abs(dl(X)[1:]).max()
a = 2*np.pi*np.arange(128)/128; one = np.ones(128)
c0, c1, _, H, _ = run(one); print('C1 circulation of pi: start %.10f, after 2 time units %.10f (mass shell kept to %.0e)' % (c0[0], c1[0], H)); print('C2 circulation of p itself on the slices: start %.10f, end %.10f (push left out: its share on a slice is nil)' % (c0[1], c1[1]))
c0, c1, _, H, _ = run(one, tw=.5); print('   planted wrong direction of the push: pi %.8f -> %.8f, p %.6f -> %.6f (must change)' % (c0[0], c1[0], c0[1], c1[1]))
c0, c1, wm, H, _ = run(1+.02*np.sin(a+.4)); print('   uneven warmth (2 per cent): pi %.8f -> %.8f, change %.3e; Int dT loop-sum of (ds/dT) M dM = %.3e' % (c0[0], c1[0], c1[0]-c0[0], wm))
# C3: a field even round the axis (functions of t, R, z only), with a dragging term: R v_phi of a bit
def sym(X): R2 = X[1]**2+X[2]**2; return np.array([X[0], R2, 0*R2, X[3]])
_l, _c, _p = lower, clock, psi
def lower(X):
    S = sym(X); g = np.zeros((4, 4)+X.shape[1:]); g[0, 0] = -1+.1*w(0, S); f = 1+.1*w(1, S)
    for i in (1, 2): g[i, i] = f
    g[3, 3] = 1+.1*w(2, S); k = .05*w(3, S); g[0, 1] = g[1, 0] = -k*X[2]; g[0, 2] = g[2, 0] = k*X[1]; return g
clock = lambda X: X[0]+.15*w(10, sym(X)); psi = lambda X: .3*w(11, sym(X))
X = np.random.default_rng(1).normal(size=(4, 6))*.6; X[0] = 0; p = np.random.default_rng(2).normal(size=(4, 6))*.2; p[0] = -1.05; M = np.sqrt(-np.einsum('mna,ma,na->a', upper(X), p, p)); P = p+psi(X)*n(X); L0 = X[1]*p[2]-X[2]*p[1]
for _ in range(400):
    h = .01; x1, p1 = rhs(X, P, M, 0); x2, p2 = rhs(X+.5*h*x1, P+.5*h*p1, M, 0); x3, p3 = rhs(X+.5*h*x2, P+.5*h*p2, M, 0); x4, p4 = rhs(X+h*x3, P+h*p3, M, 0); X = X+h*(x1+2*x2+2*x3+x4)/6; P = P+h*(p1+2*p2+2*p3+p4)/6
q = P-psi(X)*n(X); L1 = X[1]*q[2]-X[2]*q[1]; print('C3 L of six bits in a changing field even round the axis, with dragging and push: largest change %.1e of %.2f' % (np.abs(L1-L0).max(), np.abs(L0).max()))
# C4: a touch, any speed: both at one place; they lose the share Q of their motion against each other along its own line, seen where their sum is at rest
r = np.random.default_rng(3); wst = 0; low = 9
for _ in range(2000):
    u = r.normal(size=(2, 3))*r.choice([.01, .3, 1.5]); m = 1+r.random(2)*.1; P4 = np.array([np.r_[np.sqrt(m[i]**2+(m[i]*u[i])@(m[i]*u[i])), m[i]*u[i]] for i in range(2)]); T = P4.sum(0); s = np.sqrt(T[0]**2-T[1:]@T[1:]); be = T[1:]/T[0]; ga = T[0]/s
    def boost(p, b): g_ = 1/np.sqrt(1-b@b); bp = b@p[1:]; return np.r_[g_*(p[0]-bp), p[1:]+((g_-1)*bp/(b@b+1e-300)-g_*p[0])*b]
    k = boost(P4[0], be)[1:]; E0 = [boost(P4[i], be)[0] for i in range(2)]; k2 = .85*k; Q0 = [np.r_[E0[0], k2], np.r_[E0[1], -k2]]; new = [boost(x, -be) for x in Q0]; low = min(low, *(np.sqrt(x[0]**2-x[1:]@x[1:])-m[i] for i, x in enumerate(new))); wst = max(wst, np.abs(sum(new)-T).max()/T[0]); x0 = r.normal(size=3); wst = max(wst, np.abs(np.cross(x0, sum(new)[1:])-np.cross(x0, T[1:])).max()/T[0])
print('C4 2,000 touches at up to 0.9 of light: energy, momentum and L about any axis kept to %.0e; rest mass (warmth) never falls: least gain %.1e' % (wst, low))
