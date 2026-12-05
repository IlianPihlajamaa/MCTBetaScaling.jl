"""M=1 PY hard spheres: mu and F_c(0) with the convolution vertex (paper) and with the sum-rule vertex."""
import numpy as np, runpy, sys
N, dk = sys.argv[1], sys.argv[2]
sys.argv = ['x', N, dk, '1e-4']
g = runpy.run_path('mono_newton.py')
k, dk, N, I, J, L, w, Ka, Kp, kk = (g[s] for s in ['k','dk','N','I','J','L','w','Ka','Kp','kk'])
pyc, phic = g['pyc'], g['phic']
IJ, IL = I*N+J, I*N+L
def state(eps):
    phi = phic*(1+eps); n = 6*phi/np.pi; c, c1, c00 = pyc(phi); S = 1/(1-n*c)
    V = n*w/kk**4*(Ka*c[L]+Kp*c[J])**2
    Y0 = lambda Fl, X: np.bincount(I, weights=V*Fl[L]*X[J], minlength=N)
    F = S.copy()
    for _ in range(400): F = S - 1/(1/S + 0.5*Y0(F, F))
    for _ in range(40):
        A = S-F; Phi = S - 1/(1/S + 0.5*Y0(F, F))
        Jm = (A**2)[:, None]*0.5*(np.bincount(IJ, weights=V*F[L], minlength=N*N)+np.bincount(IL, weights=V*F[J], minlength=N*N)).reshape(N, N)
        dF = np.linalg.solve(np.eye(N)-Jm, Phi-F); F += dF
        if abs(dF).max() < 1e-13: break
    A = S-F
    C = (A**2)[:, None]*np.bincount(IJ, weights=V*F[L], minlength=N*N).reshape(N, N)
    ev, R = np.linalg.eig(C); H = R[:, np.argmax(ev.real)].real
    evl, Lv = np.linalg.eig(C.T); Hh = Lv[:, np.argmax(evl.real)].real
    s1 = dk*np.sum(Hh*H); s2 = dk*np.sum(Hh*H*H/A); H *= s1/s2; Hh *= s2/s1**2
    d = 1e-5
    cp, c1p, c00p = pyc(phi*(1+d)); cm, c1m, c00m = pyc(phi*(1-d))
    ndc = (cp-cm)/(2*d)                              # n dc/dn
    mu84 = dk*np.sum(Hh*c*F*A); muSR = dk*np.sum(Hh*(c+ndc)*F*A)
    S0 = 1/(1-n*c00)
    def F0(cc):
        mx = n*dk/(4*np.pi**2)*np.sum(k**2*F**2*(cc**2+(2/3)*k*cc*c1+0.2*k**2*c1**2))
        return S0 - 1/(1/S0+mx)
    return dict(n=n, mu84=mu84, muSR=muSR, F0std=F0(c), F0SR=F0(c+ndc), lam=dk*np.sum(Hh*A**2*0.5*Y0(H, H)))
a, b = state(1e-4), state(1e-3)
x1, x2 = 1e-2, np.sqrt(1e-3)
ex = lambda key: a[key] - (b[key]-a[key])/(x2-x1)*x1
r = {key: ex(key) for key in a}
n = r['n']
print(f"N={N} dk={dk:.3f}  (eps->0 extrapolated from 1e-4, 1e-3)   lambda={r['lam']:.3f}")
print(f"  mu:      Eq.(84) {r['mu84']:+.4f}    sum rule {r['muSR']:+.4f}")
print(f"  F_c(0):  standard {r['F0std']:.5f}   sum-rule q->0 vertex {r['F0SR']:.5f}")
print(f"  Dsig2:   paper (mu84, F0std) {n*r['mu84']**2*r['F0std']:.2e} | muSR,F0std {n*r['muSR']**2*r['F0std']:.2e} | muSR,F0SR {n*r['muSR']**2*r['F0SR']:.2e}")
