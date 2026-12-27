"""Example 5.10: (m,2) and (2,m-1,1) are A_{-1}-cospectral for every m>=2."""
import sympy as sp, numpy as np
from common import UV, alpha_beta, adjacency
y, m = sp.symbols('y m')
g = lambda a: sp.expand(UV(a, y)[0] - (y + 1) * UV(a, y)[1])     # 2g at c=-1
assert sp.expand(g((2, m - 1, 1)) - (y - 1) * g((m, 2))) == 0
for M in range(2, 30):
    A, B = (M, 2), (2, M - 1, 1)
    assert alpha_beta(A) == (M - 1, 1) and alpha_beta(B) == (M - 2, 1)
    ev = [np.sort(np.linalg.eigvalsh(2 * np.array(adjacency(X), float) - 1)) for X in (A, B)]
    assert np.allclose(*ev)
print('ALL OK')
