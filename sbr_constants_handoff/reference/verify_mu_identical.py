"""Corrected mixture noise coupling
   mu_g = sum_k { x_g^-1 [c F Hh A]_gg + n Tr[Hh A (dc/dn_g) F] }
must reduce, for labelled identical particles, to the M=1 sum-rule value
   mu = sum_k Hh_mono (c + n dc/dn) F_coh A_coh   (same for every g)."""
import numpy as np
rng = np.random.default_rng(11)
M, n, Nk = 4, 0.9, 30
x = rng.random(M)+0.2; x /= x.sum(); X = np.diag(x); J = np.ones((M, M)); xx = np.outer(x, x)
c, dcdn, Fs, Fd, As, Ad, hh = (rng.normal(size=Nk) for _ in range(7))
mu = np.zeros(M); mu_mono = 0.0
for i in range(Nk):
    cm = c[i]*J; dc = dcdn[i]*J                  # c_ab = c(n) for all pairs -> dc/dn_g = dc/dn for every g
    F = X*Fs[i] + xx*Fd[i]; A = X*As[i] + xx*Ad[i]; H = hh[i]*J
    for g in range(M):
        mu[g] += (cm@F@H@A)[g, g]/x[g] + n*np.trace(H@A@dc@F)
    mu_mono += hh[i]*(c[i] + n*dcdn[i])*(Fs[i]+Fd[i])*(As[i]+Ad[i])
print("mu_gamma:", np.round(mu, 12), "  mono:", round(mu_mono, 12))
