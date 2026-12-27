"""Seidel (c = -1) cospectral classes among all connected threshold graphs of order 2..NMAX: exact characteristic
polynomials of 2A - J (python-flint). Reports the largest class for each order and, for each block count k, the largest
class containing a graph with k blocks, next to the bound binom(K-1,(K-1)/2) of Proposition 3.4."""
import sys; sys.path.insert(0,'..')
from math import comb
from collections import defaultdict
from common import adjacency
import flint
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 16
def tuples(n):
    # all block tuples with a1>=2, sum n
    def rec(rem):
        if rem==0: yield (); return
        for f in range(1,rem+1):
            for r in rec(rem-f): yield (f,)+r
    for a1 in range(2,n+1):
        for r in rec(n-a1): yield (a1,)+r
best=defaultdict(int); total=0; bestn={}
for n in range(2,NMAX+1):
    cls=defaultdict(list)
    for t in tuples(n):
        A=adjacency(list(t)); m=len(A); total+=1
        key=tuple(int(c) for c in flint.fmpz_mat([[2*A[i][j]-1 for j in range(m)] for i in range(m)]).charpoly().coeffs())
        cls[key].append(t)
    bestn[n]=max(len(v) for v in cls.values())
    for v in cls.values():
        for t in v: best[len(t)]=max(best[len(t)],len(v))
print('graphs',total)
print('largest class by order:',bestn)
for k in sorted(best):
    K=k if k%2 else k+1
    print('k=%d largest class %d bound %d'%(k,best[k],comb(K-1,(K-1)//2)))
    assert best[k]<=comb(K-1,(K-1)//2)
print('ALL OK')
