"""Exact rational enclosures and independent finite tests. Python 3.11+ and NumPy."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial, lcm

import numpy as np


def integrated_log(offset, order):
    """Integral of the degree-order Taylor polynomial of log(sum b_i x^i)."""
    b = [F(factorial(offset), factorial(i + offset)) for i in range(order + 1)]
    # Differentiate log B, then multiply back by B.
    deriv = [F(0)]
    for i in range(1, order + 1):
        deriv.append(i * b[i] - sum(deriv[j] * b[i-j] for j in range(1, i)))
    return sum(deriv[i] / (i * (i + 1)) for i in range(1, order + 1))


def constants():
    # [0,1]: -log(x/2)+log((exp x-1)/x)-log(2(exp x-1-x)/x^2).
    order = 300
    log2 = sum(F(2, (2*i+1) * 3**(2*i+1)) for i in range(30))
    low = 1 + log2 + integrated_log(1, order) - integrated_log(2, order)
    # On |z|<=6/5, both B-1 are bounded by (exp(6/5)-1)/(6/5)-1 < .95.
    r = F(6, 5)
    assert sum(r**i / factorial(i) for i in range(15)) + 2*r**15 / factorial(15) < F(167, 50)
    # |log B| <= -log(.05) < 3. Cauchy and geometric tails, plus log 2.
    error = 6 / ((r-1)*r**order) + F(3, 3**61)

    # [1,infinity): integrate ((1+x)^k-1) exp(-kx)/k exactly termwise.
    lo = sum(F((-1)**i, factorial(i)) for i in range(22))
    hi = lo + F(1, factorial(22))
    assert 2 * hi < F(3, 4)
    upper = low + error
    lower = low - error
    for k in range(1, 161):
        # Integral of (1+x)^k e^(-kx) = e^(-k)/k * sum_j (k)_j 2^(k-j)/k^j.
        poly = F(1)
        for j in range(k, 0, -1):
            poly = 1 + F(k-j+1, 2*k) * poly
        coeff = (2**k * poly - 1) / k**2
        lower += lo**k * coeff
        upper += hi**k * coeff
    upper += 8 * F(3, 4)**161 / 161**2
    return lower, upper


def zeta(s):
    # Euler transform of eta(s); finite differences are moments in [0,1].
    n = 90
    eta = sum(sum(F((-1)**j * comb(i, j), (j+1)**s)
                  for j in range(i+1)) / 2**(i+1) for i in range(n))
    factor = F(2**s, 2**s-2)
    return factor * eta, factor * (eta + F(1, 2**n))


def enclose(label, interval):
    scale = 10**18
    a, b = interval
    assert 0 < b-a < F(1, scale * 10)
    def show(i):
        return ('-' if i < 0 else '') + f'{abs(i)//scale}.{abs(i)%scale:018d}'
    print(f'{label}: [{show(int(a*scale//1))}, {show(int(-(-b*scale//1)))}]')


def cycles(p):
    unseen = set(range(len(p)))
    while unseen:
        v = min(unseen)
        component = []
        while v in unseen:
            unseen.remove(v)
            component.append(v)
            v = p[v]
        yield tuple(component)


def assignment(cost, bans):
    """Exact DP over subsets of used columns; bans are (row, column) pairs."""
    dp = {0: 0}
    for i, row in enumerate(cost):
        nxt = {}
        for mask, subtotal in dp.items():
            for j, c in enumerate(row):
                bit = 1 << j
                if not (mask & bit) and (i, j) not in bans:
                    key = mask | bit
                    nxt[key] = min(nxt.get(key, subtotal+c), subtotal+c)
        dp = nxt
    return dp[(1 << len(cost)) - 1]


def test_array(cost, table):
    n = len(cost)
    by_cost = sorted((sum(cost[i][j] for i, j in enumerate(p)), p) for p in table)
    opt, m = by_cost[0]
    assert opt < by_cost[1][0] and opt == assignment(cost, set())
    clauses = sorted(cycles(m), key=len)
    loopless = assignment(cost, {(i, i) for i in range(n)})
    tour = next(c for c, p in by_cost if table[p] == 1)
    # Second tour calculation: order the vertices after fixing vertex 0.
    assert tour == min(sum(cost[i][j] for i, j in zip((0,) + path, path + (0,)))
                       for path in permutations(range(1, n)))
    assert opt <= loopless <= tour
    last = opt
    for cutoff in (1, 2, n-1):
        active = [b for b in clauses if len(b) <= cutoff]
        direct, p = next((c, p) for c, p in by_cost
                         if all(any(p[i] != m[i] for i in b) for b in active))
        reps = min(assignment(cost, {(i, m[i]) for i in rows}) for rows in product(*active))
        assert last <= direct == reps <= tour
        last = direct
        if cutoff == 1:
            extra = any(i == j for i, j in enumerate(p))
            assert extra == (direct < loopless)
    return int(extra)


def finite():
    n = 6
    table = {p: len(tuple(cycles(p))) for p in permutations(range(n))}
    for law in ('exponential', 'uniform'):
        rng = np.random.default_rng(6)
        extra = 0
        for _ in range(300):
            x = getattr(rng, law)(size=(n, n))
            ratios = [[float(v).as_integer_ratio() for v in row] for row in x]
            den = lcm(*(b for row in ratios for _, b in row))
            cost = [[a * (den//b) for a, b in row] for row in ratios]
            extra += test_array(cost, table)
        print(f'{law} n=6: 300 arrays, 900 clause identities, 300 tour checks, '
              f'{extra} new-loop cases after singleton repair')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O: assertions are part of the check.')
    i0, i1 = constants()
    z0, z1 = zeta(2)
    t0, t1 = zeta(3)
    enclose('I', (i0, i1))
    enclose('I - zeta(2)', (i0-z1, i1-z0))
    enclose('exponential tour coefficient', (i0-1, i1-1))
    enclose('uniform tour coefficient', (i0-1-2*t1, i1-1-2*t0))
    enclose('length-two contribution', (z0-t1, z1-t0))
    print('NumPy', np.__version__, 'PCG64 default_rng, seed 6 per law')
    finite()
