"""Figure for Theorem 4.6: roots mu_j(s) of M = U + sB and the trace theta(s) = 89 - 120 s for H = (7,12,20,4,18).
A zero-sum quartet occurs where theta meets some mu_i. Prints every such crossing and saves roots_five_block.pdf."""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np, sympy as sp
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from common import UV
y, s = sp.symbols('y s'); H = (7,12,20,4,18)
U, V = UV(list(H), y); B = sp.expand((1-y)*V - U); M = sp.Poly(sp.expand(U + s*B), y)
theta = sp.expand(-M.coeffs()[1]); assert theta == 89 - 120*s, theta
D = sp.factor(M.as_expr().subs(y, theta)); print('M(theta) =', D)
co = [sp.lambdify(s, c) for c in M.all_coeffs()]
mu = lambda t: np.sort(np.roots([float(f(t)) for f in co]).real)
cross = []
for z in sp.Poly(sp.expand(D), s).nroots(n=25):
    if abs(sp.im(z)) > 1e-12: continue
    z = float(sp.re(z)); m = mu(z); th = 89 - 120*z; i = int(np.argmin(abs(m-th)))
    cross.append((z, th, i+1)); print('s=%.6f theta=%.4f index %d gap %.1e' % (z, th, i+1, abs(m[i]-th)))
if __name__ == '__main__' and len(sys.argv) > 1:
    plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'cm', 'pdf.fonttype': 42,
                         'axes.spines.top': False, 'axes.spines.right': False, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5})
    fig, ax = plt.subplots(figsize=(5.3, 3.7), layout='constrained')
    lo, hi = -0.45, 1.75; t = np.linspace(lo, hi, 900); R = np.array([mu(x) for x in t])
    for j in range(5):
        ax.plot(t, R[:, j], color='#3B6EA8', lw=1.3)
        ax.text(hi+0.02, R[-1, j]+{4: 4, 3: -3}.get(j, 0), r'$\mu_%d$' % (j+1), va='center', color='#2B5480', fontsize=9)
    ax.plot(t, 89-120*t, color='#B3541E', lw=1.3, ls='--')
    ax.text(-0.02, 66, r'$\theta(s)$', ha='right', color='#94410F', fontsize=9)
    mates = {3: (2/3, 9, '$c=-4$'), 1: (4/3, -71, '$c=-8/5$')}
    for z, th, i in cross:
        if not lo < z < hi: continue
        good = any(abs(z-m[0]) < 1e-9 for m in mates.values())
        ax.plot(z, th, 'o', ms=6, mfc='#B3541E' if good else 'white', mec='#94410F', mew=1.2, zorder=5)
    ax.annotate(mates[1][2], mates[1][:2], xytext=(9, 6), textcoords='offset points', fontsize=8)
    ins = ax.inset_axes([0.60, 0.60, 0.33, 0.30]); u = np.linspace(.635, .69, 200); Z = np.array([mu(x) for x in u])
    ins.plot(u, Z[:, 2:4], color='#3B6EA8', lw=1.3); ins.plot(u, 89-120*u, color='#B3541E', lw=1.3, ls='--')
    for z, th, i in cross:
        if .635 < z < .69: ins.plot(z, th, 'o', ms=6, mfc='#B3541E' if abs(z-2/3) < 1e-9 else 'white', mec='#94410F', mew=1.2, zorder=5)
    ins.set_xlim(.635, .69); ins.set_ylim(7.5, 12.2); ins.set_xticks([.64, .66, .68]); ins.set_yticks([8, 10, 12])
    for q in ('top', 'right'): ins.spines[q].set_visible(True)
    ins.text(.6695, 9.3, mates[3][2], fontsize=8); ins.text(.637, 10.95, r'$\mu_4$', color='#2B5480', fontsize=9)
    ins.text(.637, 8.25, r'$\mu_3$', color='#2B5480', fontsize=9)
    ax.indicate_inset_zoom(ins, edgecolor='#6B6B6B')
    for x in (0, .5, 1): ax.axvline(x, color='#9A9A9A', lw=.6, ls=':', zorder=0)
    ax.set_xlim(lo, hi+0.13); ax.set_ylim(-125, 150)
    for x, l in ((lo/2, '$-1<c<0$'), (.25, '$c>0$'), (.75, '$c<-2$'), (1.375, '$-2<c<-1$')):
        ax.text(x, 156, l, ha='center', va='bottom', fontsize=8)
    ax.set_xticks([0, .5, 1, 1.5], ['0', '1/2', '1', '3/2']); ax.set_xlabel('$s=c/(2+2c)$'); ax.set_ylabel('root of $M$, trace')
    fig.savefig(sys.argv[1])
