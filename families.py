"""Sections 4 and 5: identities, table entries and families."""
import math, sympy as sp
from fractions import Fraction as F
from common import UV, alpha_beta, adjacency
y, a, p, b, r, d, l = sp.symbols('y a p b r d l')
U, V = (sp.expand(f) for f in UV([a, p, b, r, d], y))
def inv(A, l):
    a, p, b, r, d = A; S = a + b + d; T = p + r; P = b * p * r
    return S, T, T * a + r * b, (b - l * T) * P, (d - l * (a - 1)) * P, a * d * P
S, T, C, E, Fi, H0 = inv((a, p, b, r, d), l); Y = (y + 1) / 2; Z = Y * (Y - 1)
rhs = ((1-l)*Y - S - l*T) * Z**2 - ((S+l)*T - (1+l)*C) * Y * Z + (C*(S - C/T) - E/T) * Z + Fi * Y - H0
assert sp.simplify((U + l * (y + 1) * V) / 32 - rhs) == 0
m, h, w, N = sp.symbols('m h w N'); x = m**2; L = w / N; Z0 = L * (1 - h)
A1 = (h + x*(m-1)**2*w, (x+1)*(m+1)*N, 2*m*(x-1)*w, (x+1)*(m-1)*N, Z0 - x*(m+1)**2*w)
A2 = (h + (x+1)*(m-1)**2*w, m*(m+1)**2*N, 2*m*(x+1)*w, m*(m-1)**2*N, Z0 - (x+1)*(m+1)**2*w)
D = [sp.expand(u - v) for u, v in zip(inv(A1, -L), inv(A2, -L))]
assert [sp.simplify(z) for z in D[:5]] == [0] * 5
assert sp.simplify(D[5] - 2*m*(x-1)**2*(x+1)*w*N**2 * (h*Z0 + x*(x+1)*(x-1)**2*w**2)) == 0
print('identities ok')
def cosp(A, B, lam):
    """exact equality of the characteristic polynomials of A_c, lambda=c/(c+2)"""
    ma, mb = alpha_beta(A), alpha_beta(B)
    if ma[1] != mb[1] or sum(A) != sum(B): return False
    k = min(ma[0], mb[0])
    f = lambda X, e, t: (t - 1) ** (e - k) * (UV(X, t)[0] + lam * (t + 1) * UV(X, t)[1])
    return all(f(A, ma[0], t) == f(B, mb[0], t) for t in range(2, 6 + 2 * max(len(A), len(B))))
def full(A, B, c):
    """full integer matrices, cleared of denominators"""
    c = F(c); t = sp.symbols('t')
    M = lambda X: sp.Matrix([[c.denominator * 2 * e + c.numerator for e in row] for row in adjacency(X)])
    from sympy.polys.matrices import DomainMatrix
    return DomainMatrix.from_Matrix(M(A)).charpoly() == DomainMatrix.from_Matrix(M(B)).charpoly()
lam = lambda c: F(c) / (F(c) + 2)
table = [((16,7,6,21,5),(18,14,5,14,4),'-1/4'), ((5,9,16,7,24),(7,12,20,4,18),'-8/5'), ((15,24,10,36),(5,21,48,3,8),'-16/9'),
         ((6,18,7,18),(7,21,6,15),'-3'), ((6,18,7,18),(7,10,27,2,3),'-3/2'), ((10,5,8,5,12),(8,5,12,5,10),'-4'), ((2,2,2,4),(3,4,1,2),'-4')]
for A, B, c in table: assert cosp(A, B, lam(c)) and full(A, B, c), (A, B, c)
assert cosp((48,345,3384,115,3102), (330,414,5640,46,564), lam('-564/305'))
assert inv((16,7,6,21,5), F(-1,7)) == (27, 28, 574, 8820, 6300, 70560)
s = sp.symbols('s'); q = lambda A: [sp.expand(f) for f in UV(A, y)]
U, V = q((6,18,7,18)); M = U + s * ((1 - y) * V - U)
Mp = sp.expand((y - 1) * M).subs(y, 73 - 96*s); assert sp.expand(Mp + 55296*(2*s-3)*(4*s-3)*(1344*s**2-1993*s+723)) == 0
print('tables ok')
n = 0
for u in range(1, 8):
    for v in range(1, 8):
        if math.gcd(u, v) > 1 or u == v: continue
        z = F(u, v)
        for k in (4, 6, 8, 10):
            for mm in (2, 3):
                hh = [mm, mm] + [1] * (k - 2); mk = lambda hh: (lambda q: (q[0] + 1, *q[1:]))([(v if i % 2 == 0 else u) * hh[i] for i in range(k)])
                assert mk(hh) != mk(hh[::-1]) and cosp(mk(hh), mk(hh[::-1]), z); n += 1
        for mm in range(2, 60):
            if (u * mm - 1) % (u + v) == 0 and (u - v) * mm != 2:
                e = v * mm; A = u * mm; B, C = 2*z*(e+1)/(1+z), 2*z*(z*e-1)/(1+z)
                assert B.denominator == C.denominator == 1 and cosp((A,e,int(B),e,int(C)), (int(B),e,int(C),e,A), z); n += 1
print('exterior families ok', n)
# Theorem 5.1 (i),(ii): actual Pell pairs; and one step of the iteration in the density part
def tup(m, h, w, N):
    x = m*m; Z0 = F(w, N) * (1 - h); assert Z0.denominator == 1; Z0 = int(Z0)
    return ((h + x*(m-1)**2*w, (x+1)*(m+1)*N, 2*m*(x-1)*w, (x+1)*(m-1)*N, Z0 - x*(m+1)**2*w),
            (h + (x+1)*(m-1)**2*w, m*(m+1)**2*N, 2*m*(x+1)*w, m*(m-1)**2*N, Z0 - (x+1)*(m+1)**2*w))
from sympy.solvers.diophantine.diophantine import diop_DN
done = 0
for P, Q in ((1,2),(1,3),(2,3),(3,4),(2,1),(3,1),(5,1)):
    ell = F(P, Q)
    for u in range(2, 400):
        Au, Bu = u*u*(u-1)**2, (u*u+1)*(u+1)**2; m = -u if ell < 1 else u
        if not (ell < F(Au, Bu) if ell < 1 else ell > F(Bu, Au)): continue
        Dm = Au * Bu * P * Q
        if math.isqrt(Dm) ** 2 == Dm: continue
        X1, Y1 = (int(z) for z in diop_DN(Dm, 1)[0]); X, Yy = X1, Y1; got = 0
        for _ in range(400):
            if X % (2*Q) == 1 % (2*Q) and Yy % (2*Q) == 0:
                de = 1 if m > 0 else -1; A, B = tup(m, (1 - de*X)//2, de*P*Yy//2, de*Q*Yy//2)
                if min(A + B) >= 1 and A[0] >= 2 and B[0] >= 2:
                    assert A != B and cosp(A, B, -ell); got += 1
                    if got == 2: break
            X, Yy = X1*X + Dm*Y1*Yy, X1*Yy + Y1*X
        assert got == 2; done += 1; break
A, B = tup(2, -1080, 282, 23); assert (A, B) == ((48,345,3384,115,3102), (330,414,5640,46,564))
X = 1 + 2160; f = 4*X*X - 1; A, B = tup(2, (1 - (4*X**3 - 3*X))//2, f*282, f*23); assert min(A + B) >= 2 and cosp(A, B, F(-282, 23))
print('Pell pairs ok', done, '\nALL OK')
