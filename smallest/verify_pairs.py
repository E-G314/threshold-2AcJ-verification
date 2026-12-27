"""Independent check of pairs found by search45: build adjacency matrices from the block tuples, form den*(2A)+num*J for
c=num/den, and compare exact integer characteristic polynomials (python-flint). Checks all pairs with -2<c<0, both
two-mate graphs, and 300 random exterior pairs."""
import sys, random; sys.path.insert(0,'..')
from fractions import Fraction as Fr
from common import adjacency
import flint
def cp(t,c):
    A=adjacency(list(t)); n=len(A); num,den=c.numerator,c.denominator
    return flint.fmpz_mat([[2*den*A[i][j]+num for j in range(n)] for i in range(n)]).charpoly()
def canon(t):
    a,p,b,r,d=t; return (p+1,b,r,d) if a==1 else (a,p,b,r,d)
P=[]
for L in open('pairs130.txt'):
    w=L.split(); P.append((canon(tuple(map(int,w[1:6]))),canon(tuple(map(int,w[6:11]))),Fr(int(w[11]),int(w[12]))))
inner=[p for p in P if -2<p[2]<0]; random.seed(1); outer=random.sample([p for p in P if not -2<p[2]<0],300)
extra=[((6,18,7,18),(7,21,6,15),Fr(-3)),((7,12,20,4,18),(9,10,8,6,28),Fr(-4))]
for x,y,c in inner+outer+extra:
    assert x!=y and cp(x,c)==cp(y,c),(x,y,c)
print('checked',len(inner),'interior,',len(outer),'exterior,',len(extra),'extra pairs')
print('ALL OK')
