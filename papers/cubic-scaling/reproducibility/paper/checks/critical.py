"""Outward rational bounds for the limiting gap and the first tie.
Run with Python 3.11 or later. No random samples or floating point.
"""
from fractions import Fraction as Q
from math import factorial, isqrt

S = 10**54
M = 1 << 32


def ceil_ratio(a, b):
    return -(-a // b)


def atan(n, terms):
    return sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(terms))


# Machin's identity with alternating upper and lower partial sums.
lo = 16*atan(5, 14) - 4*atan(239, 5)
hi = 16*atan(5, 15) - 4*atan(239, 4)
a_lo = isqrt((lo*S*S)//6)
a_hi = isqrt((hi*S*S)//6) + 1


def gamma(twice):
    """Gamma(twice/2) with its possible sqrt(pi) factor stripped."""
    k = twice // 2
    if twice % 2:
        return Q(factorial(2*k), (4**k)*factorial(k))
    return Q(factorial(k-1))


def coefficient(k):
    # Odd k leaves a factor sqrt(pi/6), even k leaves no radical.
    v = gamma(2*k-1)/gamma(3*k-1)/(k*factorial(k)*6**(k//2))
    return v * (a_hi if k % 2 else S)


def exp_interval(x):
    """Integer bounds, in units 1/S, on exp(-x/S)."""
    assert 0 <= x < M*S
    l = S-ceil_ratio(x, M)
    # 1-v <= exp(-v) <= 1/(1+v) for v in [0,1).
    r = ceil_ratio(S*S*M, S*M+x)
    for _ in range(32):
        l = l*l//S
        r = ceil_ratio(r*r, S)
    return l, r


def integral():
    # Use the direct gamma formula. Independently check its two-step ratio.
    b = [Q(0)] + [coefficient(k) for k in range(1, 29)]
    assert b[1] == a_hi and b[2] == Q(S, 36)
    for k in range(1, 27):
        assert b[k+2]/b[k] == Q(k*(4*k*k-1),
            3*(3*k-1)*(3*k+1)*(3*k+3)*(k+1)*(k+2)**2)
    assert 400 * 12**2 < 3*27**3
    for k in (27, 28):
        b[k] *= Q(400, 399)
    poly = [ceil_ratio(c.numerator, c.denominator) for c in b[::-1]]
    grid = 4000
    total = 0
    for i in range(1, 12*grid+1):
        v = 0
        for c in poly:
            v = c + ceil_ratio(v*i, grid)
        total += exp_interval(v)[0]
    assert 10**8*total > 125782538*S*grid
    print("Gap mean, lower bound in units 1e-12:", 10**12*total//(S*grid))


def separation():
    grid = 1000
    # If the first tie is the runner-up, the two excesses agree.
    upper = exp_interval(5*a_lo//2)[1]
    lower = 0
    for j in range(grid//10, 4*grid):
        mass = (exp_interval(ceil_ratio(2*S*j*j, 3*grid**2))[0]
                - exp_interval(2*S*(j+1)**2//(3*grid**2))[1])
        assert mass > 0
        lower += mass * exp_interval(ceil_ratio(5*S*grid, 4*j))[0]//S
    assert 10**6*lower > 286849*S and 10**6*upper < 163818*S
    assert 10000*(lower-upper) > 1230*S
    print("First tie survival lower, gap survival upper, difference lower (1e-12):",
          10**12*lower//S, ceil_ratio(10**12*upper, S), 10**12*(lower-upper)//S)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    integral()
    separation()
