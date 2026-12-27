"""Shared exact arithmetic for block tuples (a_1,...,a_k); last block dominating."""
def UV(a, y):
    """(U_k, U_{k-1}) at the point y (ints, Fractions or sympy objects)."""
    k = len(a); e = [(-1) ** (k - 1 - j) for j in range(k)]; q = y * y - 1
    u0, u1 = -e[0], e[0] * y - (2 * a[0] - 1)
    for j in range(1, k):
        u0, u1 = u1, 2 * e[j] * a[j] * u1 + q * u0
    return u1, u0
def alpha_beta(a):
    k = len(a)
    return (sum(a[j] - 1 for j in range(k) if (k - 1 - j) % 2),
            sum(a[j] - 1 for j in range(k) if (k - 1 - j) % 2 == 0))
def adjacency(a):
    k = len(a); w = []
    for j, aj in enumerate(a): w += [1 if (k - 1 - j) % 2 == 0 else 0] * aj
    n = len(w); A = [[0] * n for _ in range(n)]
    for i in range(1, n):
        if w[i]:
            for j in range(i): A[i][j] = A[j][i] = 1
    return A
