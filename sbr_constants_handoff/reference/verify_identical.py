"""Labelled identical particles: species sums must reproduce the one-component operator,
and the O(q) operator must annihilate the (labelled) critical-mode structure."""
import numpy as np
rng = np.random.default_rng(7)
d, M, n = 3, 4, 0.8
x = rng.random(M)+0.2; x /= x.sum(); N = n/np.outer(x, x)
cm = lambda r: np.exp(-0.7*r*r)*np.cos(1.3*r)
J = np.ones((M, M))
cfun = lambda r: cm(r)*J                     # c_ab = c for all pairs
def lab(s, dd): return np.diag(x)*s + np.outer(x, x)*dd   # x_a delta_ab (self) + x_a x_b (distinct)
def Afun(r): return lab(0.6+0.1*np.exp(-r*r), 0.3*np.exp(-0.5*r*r))
def Y4(kv, pv, q, Fa, X):
    a = kv-pv; kp, km, pp, pm = kv+q/2, kv-q/2, pv+q/2, pv-q/2
    ca = cfun(np.linalg.norm(a)); cpp = cfun(np.linalg.norm(pp)); cpm = cfun(np.linalg.norm(pm))
    K = ((kp@a)*(km@a)*(ca@Fa@ca)*X + (kp@a)*(km@pm)*(ca@Fa)*(X@cpm)
         + (kp@pp)*(km@a)*(Fa@ca)*(cpp@X) + (kp@pp)*(km@pm)*Fa*(cpp@X@cpm))
    return N*K/((kp@kp)*(km@km))
def C(kv, pv, q, Fa, X):
    return Afun(np.linalg.norm(kv+q/2)) @ Y4(kv, pv, q, Fa, X) @ Afun(np.linalg.norm(kv-q/2))
def Cmono(kv, pv, q, Fa, X):
    a = kv-pv; kp, km, pp, pm = kv+q/2, kv-q/2, pv+q/2, pv-q/2
    v = lambda K, b: ((K@a)*cm(np.linalg.norm(a)) + (K@b)*cm(np.linalg.norm(b)))/(K@K)
    tot = lambda Z: Z.sum()
    return tot(Afun(np.linalg.norm(kp)))*tot(Afun(np.linalg.norm(km)))*n*v(kp, pp)*Fa*X*v(km, pm)
kv = np.array([1.0, 0.3, -0.6]); pv = np.array([-0.2, 0.8, 0.4]); q = np.array([0.05, -0.03, 0.04])
Fa_lab = lab(0.7, 0.2); H_lab = lab(0.4, -0.15)
lhs = C(kv, pv, q, Fa_lab, H_lab).sum()
rhs = Cmono(kv, pv, q, Fa_lab.sum(), H_lab.sum())
print(f"sum_ab C_q[X]_ab vs one-component C_q[sum X]:  {lhs:.12f}  {rhs:.12f}")
h = 1e-4; qh = q/np.linalg.norm(q)
C1 = (C(kv, pv, h*qh, Fa_lab, H_lab) - C(kv, pv, -h*qh, Fa_lab, H_lab))/(2*h)
print(f"max |C_1[H]| for labelled identical particles: {np.max(np.abs(C1)):.2e}  (scale {np.max(np.abs(C(kv,pv,0*q,Fa_lab,H_lab))):.2e})")
