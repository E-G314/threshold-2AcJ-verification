"""Summarize pairs130.txt (output of search45 for 5 <= n <= 130): counts by range of c, smallest orders in (-2,-1) and
(-1,0), maximum number of (c, mate) pairs for one graph, and block-count types. Asserts the values stated in the paper."""
from fractions import Fraction as Fr
from collections import defaultdict
def canon(t):
    a,p,b,r,d=t; return (p+1,b,r,d) if a==1 else (a,p,b,r,d)
P=[]
for L in open('pairs130.txt'):
    w=L.split(); P.append((int(w[0]),canon(tuple(map(int,w[1:6]))),canon(tuple(map(int,w[6:11]))),Fr(int(w[11]),int(w[12]))))
I1=[p for p in P if -2<p[3]<-1]; I2=[p for p in P if -1<p[3]<0]; ext=[p for p in P if p[3]>0 or p[3]<-2]
print(len(P),len(I1),len(I2),len(ext)); assert (len(I1),len(I2),len(ext))==(27,15,65143)
m1=min(p[0] for p in I1); m2=min(p[0] for p in I2); print('smallest orders',m1,m2); assert (m1,m2)==(49,55)
print([p for p in I1 if p[0]==49]); print([p for p in I2 if p[0]==55])
mates=defaultdict(list)
for n,x,y,c in P: mates[x].append((c,y)); mates[y].append((c,x))
for k in (4,5):
    top=max(len(v) for g,v in mates.items() if len(g)==k); ex=[g for g,v in mates.items() if len(g)==k and len(v)==top]
    print(k,'blocks: max pairs (c,mate) =',top,'attained by',ex); assert top==2 and len(ex)==1
four=sum(1 for p in I1 if 4 in (len(p[1]),len(p[2]))); print('pairs in (-2,-1) with a four-block member:',four); assert four==19
print('ALL OK')
