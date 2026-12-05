"""M=1 PY hard spheres, Newton solve for F^c, then lambda, mu, F_c(0), Delta sigma^2 (SPEC.md, M=1)."""
import numpy as np, sys
N = int(sys.argv[1]); dk = float(sys.argv[2]); phic = 0.515912
eps_list = [float(e) for e in sys.argv[3:]] or [1e-4, 1e-3]
k = (np.arange(1, N+1) - 0.5)*dk
xr, wr = np.polynomial.legendre.leggauss(400); r = 0.5*(xr+1); wr = 0.5*wr
i_, j_ = np.meshgrid(np.arange(N), np.arange(N), indexing='ij'); i_, j_ = i_.ravel(), j_.ravel()
lo = np.abs(i_-j_); hi = np.minimum(i_+j_, N-1); cnt = np.maximum(hi-lo+1, 0)
I = np.repeat(i_, cnt); J = np.repeat(j_, cnt)
L = np.concatenate([np.arange(a, b+1) for a, b in zip(lo, hi) if b >= a])
kk, pp, ll = k[I], k[J], k[L]
w = dk**2*pp*ll/(4*np.pi**2*kk); Ka = 0.5*(kk**2-pp**2+ll**2); Kp = 0.5*(kk**2+pp**2-ll**2)
IJ = I*N+J; IL = I*N+L
def pyc(phi):
    a = (1+2*phi)**2/(1-phi)**4; b = -6*phi*(1+phi/2)**2/(1-phi)**4; c3 = phi*a/2
    cr = -(a+b*r+c3*r**3); kr = np.outer(k, r)
    j0 = np.sinc(kr/np.pi); j1 = (np.sin(kr)/kr-np.cos(kr))/kr
    return 4*np.pi*(j0*(r**2*cr))@wr, -4*np.pi*(j1*(r**3*cr))@wr, 4*np.pi*np.sum(wr*r**2*cr)
def run(eps):
    phi = phic*(1+eps); n = 6*phi/np.pi
    c, c1, c00 = pyc(phi); S = 1/(1-n*c)
    V = n*w/kk**4*(Ka*c[L]+Kp*c[J])**2
    Y0 = lambda Fl, X: np.bincount(I, weights=V*Fl[L]*X[J], minlength=N)
    F = S.copy()
    for _ in range(400): F = S - 1/(1/S + 0.5*Y0(F, F))
    for _ in range(40):
        A = S - F; Phi = S - 1/(1/S + 0.5*Y0(F, F))
        Jm = 0.5*(np.bincount(IJ, weights=V*F[L], minlength=N*N) + np.bincount(IL, weights=V*F[J], minlength=N*N)).reshape(N, N)
        Jm = (A**2)[:, None]*Jm
        d = np.linalg.solve(np.eye(N)-Jm, Phi-F); F = F + d
        if np.max(np.abs(d)) < 1e-13: break
    A = S - F
    C = (A**2)[:, None]*np.bincount(IJ, weights=V*F[L], minlength=N*N).reshape(N, N)
    ev, R = np.linalg.eig(C); m = np.argmax(ev.real); H = R[:, m].real
    evl, Lv = np.linalg.eig(C.T); Hh = Lv[:, np.argmax(evl.real)].real
    s1 = dk*np.sum(Hh*H); s2 = dk*np.sum(Hh*H*H/A); H *= s1/s2; Hh *= s2/s1**2
    lam = dk*np.sum(Hh*A**2*0.5*Y0(H, H))
    mi = c*F*Hh*A; mu = dk*mi.sum()
    S0 = 1/(1-n*c00)
    mx = n*dk/(4*np.pi**2)*np.sum(k**2*F**2*(c**2+(2/3)*k*c*c1+0.2*k**2*c1**2))
    F0 = S0 - 1/(1/S0+mx)
    return dict(E0=ev[m].real, lam=lam, mu=mu, lowk=dk*mi[k < 3.5].sum(), hik=dk*mi[k >= 3.5].sum(),
                F0=F0, Fk1=F[0], ds2=n*mu**2*F0)
res = {e: run(e) for e in eps_list}
for e, d in res.items():
    print(f"N={N} dk={dk} eps={e:.0e}: E0={d['E0']:.4f} lam={d['lam']:.4f} mu={d['mu']:+.5f} "
          f"(k<3.5 {d['lowk']:+.5f}, k>=3.5 {d['hik']:+.5f}) F_c(0)={d['F0']:.5f} F(k1)={d['Fk1']:.5f} Dsig2={d['ds2']:.2e}")
if len(res) == 2:
    (e1, a), (e2, b) = sorted(res.items())
    x1, x2 = np.sqrt(e1), np.sqrt(e2)
    ex = lambda key: a[key] - (b[key]-a[key])/(x2-x1)*x1
    lam0, mu0, F00 = ex('lam'), ex('mu'), ex('F0')
    print(f"  extrapolated eps->0: lam={lam0:.4f} mu={mu0:+.5f} Dsig2={6*phic/np.pi*mu0**2*F00:.2e}")
