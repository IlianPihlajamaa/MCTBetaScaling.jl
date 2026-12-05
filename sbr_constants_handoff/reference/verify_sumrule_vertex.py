"""Exact q->0 mixture vertex from the long-wavelength sum rule for S3 (Kob-Nauroth normalisation).
Projection vertex (species alpha current, legs (k,nu),(q,gamma)), q->0:
  W_{a;ng} = k d_an S_ag(0) - k x_a sum_b Sinv(k)_ab S3_{b n g}(k,0)
  V_{a;n'g'} = sum_{ng} W_{a;ng} Sinv(k)_{nn'} Sinv(0)_{gg'}
Sum rule:  S3_{b n g}(k,0) = sum_e S_ge(0) d(n S_nb(k))/dn_e
Claim:     V = -k n [ d_ag c_an(k) + x_a n dc_an(k)/dn_g ]
Convolution S3_{bng} = sum_r S_br S_nr S_gr(0)/x_r^2 must give V = -k n d_ag c_an."""
import numpy as np
rng = np.random.default_rng(3)
M = 3; kmag = 1.7
n0 = rng.random(M) + 0.3
def sym(A): return 0.5*(A+A.T)
c0k, c00 = sym(rng.normal(size=(M, M)))*0.3, sym(rng.normal(size=(M, M)))*0.3
Dk = [sym(rng.normal(size=(M, M)))*0.2 for _ in range(M)]
D0 = [sym(rng.normal(size=(M, M)))*0.2 for _ in range(M)]
Q2 = [sym(rng.normal(size=(M, M)))*0.05 for _ in range(M)]   # some curvature
def cfun(nv, which):
    d = nv - n0
    base, D = (c0k, Dk) if which == 'k' else (c00, D0)
    return base + sum(D[g]*d[g] for g in range(M)) + sum(Q2[g]*d[g]**2 for g in range(M))
def Smat(nv, which):
    n = nv.sum(); x = nv/n
    return np.linalg.inv(np.diag(1/x) - n*cfun(nv, which))
n = n0.sum(); x = n0/n
Sk, S0 = Smat(n0, 'k'), Smat(n0, 'q0')
Ski, S0i = np.linalg.inv(Sk), np.linalg.inv(S0)
h = 1e-6
dnS = np.zeros((M, M, M)); dc = np.zeros((M, M, M))     # [e] -> d(nS(k))/dn_e, dc(k)/dn_e
for e in range(M):
    dp = n0.copy(); dp[e] += h; dm = n0.copy(); dm[e] -= h
    dnS[e] = (dp.sum()*Smat(dp, 'k') - dm.sum()*Smat(dm, 'k'))/(2*h)
    dc[e] = (cfun(dp, 'k') - cfun(dm, 'k'))/(2*h)
S3 = np.einsum('ge,enb->bng', S0, dnS)                    # S3[b,n,g]
def vertex(S3):
    W = kmag*np.einsum('an,ag->ang', np.eye(M), S0) - kmag*x[:, None, None]*np.einsum('ab,bng->ang', Ski, S3)
    return np.einsum('ang,nm,gh->amh', W, Ski, S0i)
V = vertex(S3)
c = cfun(n0, 'k')
claim = -kmag*n*(np.einsum('ag,an->ang', np.eye(M), c) + x[:, None, None]*n*np.einsum('gan->ang', dc))
print("exact sum rule:   max|V - claim| / max|V| =", np.max(np.abs(V-claim))/np.max(np.abs(V)))
S3conv = np.einsum('br,nr,gr->bng', Sk, Sk, S0/x[None, :]**2)
Vc = vertex(S3conv)
print("convolution S3:   max|V + k n delta c| / max|V| =", np.max(np.abs(Vc + kmag*n*np.einsum('ag,an->ang', np.eye(M), c)))/np.max(np.abs(Vc)))
