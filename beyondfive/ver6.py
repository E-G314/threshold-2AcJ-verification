import sys; sys.path.insert(0,'..')
from fractions import Fraction as Fr
from collections import defaultdict
from common import adjacency
import flint
def cp(t,c):
    A=adjacency(list(t)); n=len(A); u,v=c.numerator,c.denominator
    return flint.fmpz_mat([[2*v*A[i][j]+u for j in range(n)] for i in range(n)]).charpoly()
mates=defaultdict(set); bad=0; good=0
for L in open(sys.argv[1]):
    w=list(map(int,L.split())); n,u,v=w[:3]; a=tuple(w[3:9]); b=tuple(w[9:15])
    lam=Fr(u,v); c=2*lam/(1-lam)
    if cp(a,c)==cp(b,c): mates[a].add((c,b)); mates[b].add((c,a)); good+=1
    else: bad+=1
print('verified',good,'false',bad)
from collections import Counter
cnt=Counter(len(v) for v in mates.values()); print('mates per graph:',dict(cnt))
top=sorted(mates.items(),key=lambda x:-len(x[1]))[:5]
for g,v in top: print(g,sorted((str(c),m) for c,m in v))
