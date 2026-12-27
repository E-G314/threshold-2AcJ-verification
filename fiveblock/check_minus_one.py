"""Step 4 of Theorem 4.6, case s>1 with equal block counts. (a) If mu_b (b=1,2) and mu_4, mu_5 are roots of a five-block M,
then n(mu_1)=5, n(mu_2)=4, n(mu_5)=1 also when mu_3 = -1. Exact-parameter instances mu_3 = -1 are produced by solving
M(-1)=0 for s. (b) Seidel parameter c=-1: smallest larger block count in a pair, orders <= 12."""
import sys; sys.path.insert(0,'..')
import itertools, random, numpy as np, sympy as sp
from collections import defaultdict
from common import UV, adjacency
import flint
y=sp.Symbol('y'); random.seed(4); hit=0
for _ in range(400):
    t=[random.randint(1,30) for _ in range(5)]; t[0]=max(t[0],2)
    U,V=UV(t,y); U=sp.expand(U); V=sp.expand(V); B=sp.expand((1-y)*V-U)
    b=B.subs(y,-1)
    if b==0: continue
    s=sp.Rational(-U.subs(y,-1),b)
    if s<=1: continue
    c=2*s/(1-2*s); assert -2<c<-1
    M=sp.Poly(sp.expand(U+s*B),y); g=sp.Poly(sp.expand((1+c/2)*U+c/2*(y+1)*V),y)
    mu=np.sort(np.roots([float(x) for x in M.all_coeffs()]).real); ga=np.sort(np.roots([float(x) for x in g.all_coeffs()]).real)
    assert abs(mu[2]+1)<1e-6
    n=[int((ga>m).sum()) for m in mu]; assert (n[0],n[1],n[3],n[4])==(5,4,2,1),(t,s,n); hit+=1
print('instances with mu_3=-1:',hit); assert hit>50
best=None
def comps(n,k):
    if k==1: yield (n,); return
    for f in range(1,n-k+2):
        for r in comps(n-f,k-1): yield (f,)+r
for n in range(2,13):
    cl=defaultdict(list)
    for k in range(1,n):
        for t in comps(n,k):
            if t[0]<2: continue
            A=adjacency(list(t)); cl[tuple(int(v) for v in flint.fmpz_mat([[2*A[i][j]-1 for j in range(n)] for i in range(n)]).charpoly().coeffs())].append(t)
    for v in cl.values():
        for a,b in itertools.combinations(v,2):
            m=max(len(a),len(b)); best=m if best is None else min(best,m)
print('least larger block count at c=-1, orders <= 12:',best); assert best==3
print('ALL OK')
