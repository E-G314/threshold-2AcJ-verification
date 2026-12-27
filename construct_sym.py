import sympy as sp
P,Q,R=sp.symbols('P Q R',positive=True)
N=P*Q; x=2; y=2*P-1; C=y**2-4*N; S=y**2+4*N
z=16*N*R*(2+C*S*R); K=N*z-1; M=z*K
T1=N*(z+4*C*R); T=N*(z-4*C*R)-8*N/S
u=[2*T/y,2*K/y,2*K/y,y*T/(2*N)]; v=[y*T1/(2*N),y*z/2,y*z/2,2*T1/y]
chk=lambda e: sp.simplify(sp.expand(e))
print('products', [chk(a*b-M) for a,b in zip(u,v)])
print('balance', chk(u[0]+v[0]+u[3]+v[3]-u[1]-v[1]-u[2]-v[2]))
print('u2-u1', sp.factor(sp.simplify(u[1]-u[0])))
print('u4-u3', sp.factor(sp.simplify(u[3]-u[2])))
print('M-u2u4', sp.factor(sp.simplify(M-u[1]*u[3])))
print('u1-Qz', sp.factor(sp.simplify(u[0]-Q*z)))
print('C=', sp.factor(C))
yS=y*S
assert chk(u[1]-u[0]-2*C*(4*N*R*S-1)/yS)==0
assert chk(u[3]-u[2]-2*C*(4*N*R*S-1)*(C*R*S+1)/yS)==0
assert chk(M-u[1]*u[3]-4*(4*N*C*R+1)*(4*N*R*S-1)*(C*R*S+2)/S)==0
assert chk(u[0]-Q*z-8*N*(2*Q*R*S-1)*(C*R*S+2)/yS)==0
assert chk(C-(4*P*(P-Q-1)+1))==0
print('ALL OK')
