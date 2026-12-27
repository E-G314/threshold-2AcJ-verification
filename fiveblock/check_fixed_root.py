"""For every pair in pairs130.txt whose first or second graph has five blocks: compute s = c/(2+2c), the roots of
M = U + sB of the five-block graph, and which root equals the trace theta (the omitted root). Predicted: index 3 for
0<s<1, index 5 for s<0, index 1 for s>1 (1-based, increasing order)."""
import sys; sys.path.insert(0,'..')
from fractions import Fraction as Fr
from collections import Counter
import mpmath as mp
from common import UV
mp.mp.dps=40
def canon(t):
    a,p,b,r,d=t; return (p+1,b,r,d) if a==1 else (a,p,b,r,d)
cnt=Counter(); bad=[]
for L in open('../smallest/pairs130.txt'):
    w=L.split(); c=Fr(int(w[11]),int(w[12])); s=c/(2+2*c)
    for t in (canon(tuple(map(int,w[1:6]))),canon(tuple(map(int,w[6:11])))):
        if len(t)!=5: continue
        # coefficients of U and B as polynomials: evaluate via numpy-free approach using mpmath polyfit on exact ints
        import sympy as sp
        y=sp.Symbol('y'); U,V=UV(list(t),y); B=sp.expand((1-y)*V-U); M=sp.Poly(sp.expand(U+sp.Rational(s.numerator,s.denominator)*B),y)
        roots=sorted([mp.re(z) for z in mp.polyroots([mp.mpf(sp.Rational(x).p)/sp.Rational(x).q for x in M.all_coeffs()],maxsteps=200,extraprec=200)])
        th=sum(roots)
        i=min(range(5),key=lambda j:abs(roots[j]-th))+1
        rg='0<s<1' if 0<s<1 else ('s<0' if s<0 else 's>1')
        pred={'0<s<1':3,'s<0':5,'s>1':1}[rg]
        cnt[(rg,i==pred)]+=1
        if i!=pred: bad.append((t,str(c),i,[float(x) for x in roots],float(th)))
print(dict(cnt)); print(bad[:5])
assert not bad and sum(cnt.values())==2179
print('ALL OK')
