"""
Algebra checks for the polydisperse (M-component) generalisation of the
generalised stability operator C_q[X](k) = A(k+) Y_q[X](k) A(k-),
Y_q[X]_ab = n * sum Vt^a_{mu nu}(k+; a, p+) F_{mu mu'}(a) X_{nu nu'}(p) Vt^b_{mu' nu'}(k-; a, p-)
Vt^a_{mu nu}(K; a, b) = [ (K.a) c_{a mu}(|a|) d_{a nu} + (K.b) c_{a nu}(|b|) d_{a mu} ] / (x_a K^2)
No MCT equation is solved: all inputs are random smooth test functions.
"""
import numpy as np
rng = np.random.default_rng(1)
d = 3
M = 3
x = rng.random(M) + 0.3; x /= x.sum()
n = 0.93
Nmat = n / np.outer(x, x)

def sym(R): return 0.5 * (R + R.T)
Cs = [sym(rng.normal(size=(M, M))) for _ in range(3)]
bs = [0.7, 0.25, 1.6]
ws = [0.0, 1.3, 0.4]
def cfun(r):
    # c(r) = sum_m C_m exp(-b r^2) cos(w r): analytic derivatives
    c = np.zeros((M, M)); c1 = np.zeros((M, M)); c2 = np.zeros((M, M))
    for C, b, w in zip(Cs, bs, ws):
        e = np.exp(-b*r*r); co = np.cos(w*r); si = np.sin(w*r)
        g = e*co
        g1 = -2*b*r*e*co - w*e*si
        g2 = (4*b*b*r*r - 2*b)*e*co + 4*b*r*w*e*si - w*w*e*co
        c += C*g; c1 += C*g1; c2 += C*g2
    return c, c1, c2
As_ = [sym(rng.normal(size=(M, M))) for _ in range(2)]
abs_ = [0.4, 1.1]
def Afun(r):
    A = np.diag(x).copy(); A1 = np.zeros((M, M)); A2 = np.zeros((M, M))
    for C, b in zip(As_, abs_):
        e = np.exp(-b*r*r)
        A += C*e; A1 += C*(-2*b*r*e); A2 += C*((4*b*b*r*r - 2*b)*e)
    return A, A1, A2

def Vt(K, a, b):
    ca = cfun(np.linalg.norm(a))[0]; cb = cfun(np.linalg.norm(b))[0]
    K2 = K @ K
    V = np.zeros((M, M, M))
    for al in range(M):
        for mu in range(M):
            for nu in range(M):
                v = 0.0
                if al == nu: v += (K @ a) * ca[al, mu]
                if al == mu: v += (K @ b) * cb[al, nu]
                V[al, mu, nu] = v / (x[al] * K2)
    return V

def Y_index(kv, pv, q, Fa, X):
    a = kv - pv
    Vp = Vt(kv + q/2, a, pv + q/2)
    Vm = Vt(kv - q/2, a, pv - q/2)
    return n * np.einsum('amn,mp,nq,bpq->ab', Vp, Fa, X, Vm)

def Y_four(kv, pv, q, Fa, X):
    a = kv - pv
    kp, km, pp, pm = kv + q/2, kv - q/2, pv + q/2, pv - q/2
    ca = cfun(np.linalg.norm(a))[0]
    cpp = cfun(np.linalg.norm(pp))[0]; cpm = cfun(np.linalg.norm(pm))[0]
    K = ((kp@a)*(km@a)*(ca@Fa@ca)*X + (kp@a)*(km@pm)*(ca@Fa)*(X@cpm)
         + (kp@pp)*(km@a)*(Fa@ca)*(cpp@X) + (kp@pp)*(km@pm)*Fa*(cpp@X@cpm))
    return Nmat*K/((kp@kp)*(km@km))

def C_exact(kv, pv, q, Fa, Xfun):
    A_p = Afun(np.linalg.norm(kv + q/2))[0]; A_m = Afun(np.linalg.norm(kv - q/2))[0]
    return A_p @ Y_index(kv, pv, q, Fa, Xfun(q)) @ A_m

# ---- invariants and my closed forms ----
def pieces(kv, pv, Fa, X):
    k = np.linalg.norm(kv); p = np.linalg.norm(pv); a = kv - pv
    l2 = a@a; Ka = kv@a; Kp = kv@pv; Pa = pv@a
    ca = cfun(np.sqrt(l2))[0]; cp, c1p, c2p = cfun(p); Lc = c2p + (d-1)*c1p/p
    cFc = ca@Fa@ca; cF = ca@Fa; Fc = Fa@ca
    K0 = Ka**2*cFc*X + Ka*Kp*(cF*(X@cp) + Fc*(cp@X)) + Kp**2*Fa*(cp@X@cp)
    Y0 = Nmat*K0/k**4
    phat = pv/p; khat = kv/k
    B1 = cF*(X@cp) - Fc*(cp@X)
    B2 = Fc*(c1p@X) - cF*(X@c1p)
    B3 = Fa*(c1p@X@cp - cp@X@c1p)
    u = Kp*a - Ka*(kv + pv)
    y1vec = lambda qq: Nmat/k**4*(0.5*(qq@u)*B1 + 0.5*Ka*Kp*(qq@phat)*B2 + 0.5*Kp**2*(qq@phat)*B3)
    G = (-l2*Kp - p*p*Ka)/p
    # projections used in the write-up
    y1_k = Nmat/k**4*(-0.5*k*Ka*B1 + 0.5*Ka*Kp**2/(k*p)*B2 + 0.5*Kp**3/(k*p)*B3)
    y1_p = Nmat/k**4*(0.5*G*B1 + 0.5*Ka*Kp*B2 + 0.5*Kp**2*B3)
    Y2 = Nmat/k**4*(((1-d/2)/k**2)*K0 - 0.25*l2*cFc*X
          + 0.25*((d-1)*Ka - Pa)*(cF*(X@cp) + Fc*(cp@X))
          - 0.25*G*(cF*(X@c1p) + Fc*(c1p@X))
          + 0.125*Ka*Kp*(cF*(X@Lc) + Fc*(Lc@X))
          + (0.5*d*Kp - 0.25*(k*k + 2*Kp + p*p))*Fa*(cp@X@cp)
          + 0.125*Kp**2*Fa*(Lc@X@cp + cp@X@Lc)
          - 0.25*Kp**2*Fa*(c1p@X@c1p))
    return dict(Y0=Y0, y1vec=y1vec, y1_k=y1_k, y1_p=y1_p, Y2=Y2, khat=khat, phat=phat,
                k=k, p=p, Ka=Ka, Kp=Kp)

def sphere_rule(nt=10, nph=20):
    xs, wt = np.polynomial.legendre.leggauss(nt)
    ph = 2*np.pi*np.arange(nph)/nph
    pts, wts = [], []
    for ct, w in zip(xs, wt):
        st = np.sqrt(1-ct*ct)
        for f in ph:
            pts.append([st*np.cos(f), st*np.sin(f), ct]); wts.append(w/(2*nph))
    return np.array(pts), np.array(wts)
Q, W = sphere_rule()

def report(name, a, b):
    err = np.max(np.abs(a-b))/max(1e-300, np.max(np.abs(b)))
    print(f"{name:55s} rel.err = {err:.2e}")

kv = np.array([1.1, -0.4, 0.7]); pv = np.array([0.3, 0.9, -0.5])
Fa = sym(rng.normal(size=(M, M)))
X = rng.normal(size=(M, M))          # general (non-symmetric) argument
H = sym(rng.normal(size=(M, M)))     # symmetric argument

# 1) four-term Hadamard form == index form, at q = 0 and q != 0
for q in [np.zeros(3), np.array([0.3, -0.2, 0.1])]:
    report(f"four-term vs index form, |q|={np.linalg.norm(q):.2f}",
           Y_four(kv, pv, q, Fa, X), Y_index(kv, pv, q, Fa, X))

# 2) q -> -q symmetry: Y_{-q}[X] = (Y_q[X^T])^T
q = np.array([0.2, 0.1, -0.3])
report("Y_{-q}[X] = (Y_q[X^T])^T", Y_index(kv, pv, -q, Fa, X), Y_index(kv, pv, q, Fa, X.T).T)

P = pieces(kv, pv, Fa, X)
A, A1, A2 = Afun(P['k']); LA = A2 + (d-1)*A1/P['k']
# 3) linear term pointwise: [C(h) - C(-h)]/(2h)
h = 1e-4
for qh in [np.array([1., 0, 0]), np.array([0.3, -0.8, 0.52])/np.linalg.norm([0.3, -0.8, 0.52])]:
    fd = (C_exact(kv, pv, h*qh, Fa, lambda q: X) - C_exact(kv, pv, -h*qh, Fa, lambda q: X))/(2*h)
    Y0 = P['Y0']
    lin = (qh@P['khat'])*(A1@Y0@A - A@Y0@A1)/2 + A@P['y1vec'](qh)@A
    report("linear coefficient C_1[X] (pointwise)", lin, fd)

# 4) projections of y1vec
report("khat.y1vec  == y1 (closed form)", sum(P['khat'][i]*P['y1vec'](np.eye(3)[i]) for i in range(3)), P['y1_k'])
report("phat.y1vec  == y1^(1) (closed form)", sum(P['phat'][i]*P['y1vec'](np.eye(3)[i]) for i in range(3)), P['y1_p'])

# 5) quadratic term, rotationally averaged: (<C(h qhat)>_qhat - C(0))/h^2 -> Ccal2/d
C0 = C_exact(kv, pv, np.zeros(3), Fa, lambda q: X)
def avg(h, Xfun):
    return sum(w*C_exact(kv, pv, h*qq, Fa, Xfun) for qq, w in zip(Q, W))
Y0 = P['Y0']
Ccal2 = A@P['Y2']@A + (LA@Y0@A + A@Y0@LA)/8 - A1@Y0@A1/4 + (A1@P['y1_k']@A - A@P['y1_k']@A1)/2
est = [(avg(hh, lambda q: X) - C0)/hh**2 for hh in (2e-2, 1e-2)]
rich = (4*est[1] - est[0])/3
report("quadratic coefficient <C_2[X]> (general X)", rich, Ccal2/d)

# 6) second-order structure: X = (q.phat) Psi  ->  <C_q[X]>/h^2 -> (1/d)[...]
Psi = rng.normal(size=(M, M))
PP = pieces(kv, pv, Fa, Psi)
cos_kp = P['khat']@P['phat']
target = (0.5*cos_kp*(A1@PP['Y0']@A - A@PP['Y0']@A1) + A@PP['y1_p']@A)/d
est = [avg(hh, lambda q: (q@P['phat'])*Psi)/hh**2 for hh in (2e-2, 1e-2)]
report("l=1 coupling <C_1[(q.phat)Psi]> ", (4*est[1]-est[0])/3, target)

# 7) monodisperse limit vs corrected App. B of the paper (pointwise products)
def vt_mono(K, a, b, c):
    return ((K@a)*c(np.linalg.norm(a)) + (K@b)*c(np.linalg.norm(b)))/(K@K)
cm = lambda r: np.exp(-0.7*r*r)*np.cos(1.3*r)
def cm1(r): return (-1.4*r*np.cos(1.3*r) - 1.3*np.sin(1.3*r))*np.exp(-0.7*r*r)
def cm2(r):
    e = np.exp(-0.7*r*r); return ((4*0.49*r*r-1.4)*np.cos(1.3*r) + 4*0.7*r*1.3*np.sin(1.3*r) - 1.69*np.cos(1.3*r))*e
k = np.linalg.norm(kv); p = np.linalg.norm(pv); a = kv - pv; phat = pv/p
vt0 = vt_mono(kv, a, pv, cm)
wB6 = (a*cm(np.linalg.norm(a)) + (kv+pv)*cm(p) + phat*(kv@pv)*cm1(p))/(2*k*k) - kv*vt0/k**2   # (B6), 1st line
def WB7(kpow):
    v = pv*cm(p) + a*cm(np.linalg.norm(a))
    I = np.eye(3)
    return (-2/k**4*np.outer(v, kv) - 2*cm(p)/k**4*np.outer(kv, kv) - 2*(kv@pv)/k**4*cm1(p)*np.outer(pv, kv)/p
            + cm1(p)/(k*k*p)*np.outer(kv+pv, pv) + cm(p)/k**2*I + vt0/k**kpow*(4*np.outer(kv, kv) - k*k*I)
            + (kv@pv)/(2*k*k)*((I - np.outer(phat, phat))/p*cm1(p) + np.outer(phat, phat)*cm2(p)))
qh = np.array([0.2, 0.7, -0.4]); qh /= np.linalg.norm(qh)
hh = 1e-3
exact = lambda h: vt_mono(kv+h*qh/2, a, pv+h*qh/2, cm)
lin_fd = (exact(hh) - exact(-hh))/(2*hh)
quad_fd = (exact(hh) + exact(-hh) - 2*vt0)/(2*hh*hh)
print(f"(B6) as printed = full O(q) coefficient?   {lin_fd:.8f} vs q.w = {qh@wB6:.8f}")
print(f"(B5) needs (1/2) q.w -> 2x(B6)?            (1/2) q.w = {0.5*qh@wB6:.8f}")
print(f"(B7) with k^5: (1/4) qWq = {0.25*qh@WB7(5)@qh:.8f};  with k^4: {0.25*qh@WB7(4)@qh:.8f};  exact {quad_fd:.8f}")
prod = lambda h: vt_mono(kv-h*qh/2, a, pv-h*qh/2, cm)*vt_mono(kv+h*qh/2, a, pv+h*qh/2, cm)
prod_q2 = (prod(hh) + prod(-hh) - 2*vt0**2)/(2*hh*hh)
print(f"(B8) q^2 coefficient: exact {prod_q2:.8f} | -(1/4)(q.w_B6)^2+vt/2 qWq = {-(qh@wB6)**2/4 + vt0/2*qh@WB7(4)@qh:.8f}"
      f" | -(q.w_B6)^2+vt/2 qWq = {-(qh@wB6)**2 + vt0/2*qh@WB7(4)@qh:.8f}")
# trace of W (B12) check, d=3
Kp_ = kv@pv
trW = np.trace(WB7(4))
mine = (-vt0 + cm(p) - (2*(kv@pv/k)**2 - 2*Kp_ - p*p)*cm1(p)/p + Kp_/2*cm2(p))/k**2
B12 = (-vt0 + cm(p) - (2*(kv@pv/k) - 2*Kp_ - p*p)*cm1(p) + Kp_/2*cm2(p))/k
print(f"Tr W: from (B7,k^4) {trW:.8f} | corrected (B12) {mine:.8f} | (B12) as printed {B12:.8f}")
