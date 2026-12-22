"""Integer-only enclosure for the reduced ODE; see CERTIFICATE.md."""

S = 10**55  # [l,u] denotes [l/S,u/S]
N, D, T = 44, 32, 15  # degree, steps per unit, endpoint


def divide(a, b):
    return a[0] // b, -((-a[1]) // b)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(a, k):  # k >= 0
    return a[0] * k, a[1] * k


def square_coeff(a, n):
    lo = hi = 0
    for i in range(n + 1):
        l, u = a[i]
        v, w = a[n - i]
        products = l*v, l*w, u*v, u*w
        lo += min(products)
        hi += max(products)
    return divide((lo, hi), S)


def evaluate(a):
    value = a[-1]
    for c in reversed(a[:-1]):
        value = add(c, divide(value, D))
    # Sum 4*(4/D)^k for k>N.
    error = divide((0, 4*S*4**(N+1)), D**N * (D-4))[1]
    return add(value, (-error, error))


def shoot(initial):
    x, y, cost = initial, (-S//2, -S//2), (0, 0)
    for j in range(D*T):
        if min(x[0], y[0]) < -S or max(x[1], y[1]) > S:
            raise ArithmeticError("outside Taylor majorant")
        if (D-4)*(D*x[0] + j*S) <= 4*D*S:
            raise ArithmeticError("cannot certify z + M > 0")
        m, v, q = [x], [y], [cost]
        for n in range(N):
            zm = divide(scale(m[n], j), D)
            if n:
                zm = add(zm, m[n-1])
            rhs = add(zm, square_coeff(m, n))
            m.append(divide(v[n], n+1))
            v.append(divide(scale(rhs, 2), 3*(n+1)))
            q.append(divide(square_coeff(v, n), n+1))
        x, y, cost = evaluate(m), evaluate(v), evaluate(q)
    return x, y, cost


def show(label, a, digits=18):
    lo, hi = divide(a, S // 10**digits)
    print(f"{label}: [{lo}, {hi}] * 10^-{digits}")


if __name__ == "__main__":
    a = 6242746018880268427050082815 * (S // 10**28)
    b = a + 5*S // 10**28
    left = shoot((a, a))[0]
    right = shoot((b, b))[1]
    show("lower shot M(T)", left, 22)
    show("upper shot M'(T)", right, 22)
    if left[1] >= 0 or right[0] <= 0:
        raise ArithmeticError("bracket not certified")
    x, y, cost = shoot((a, b))
    tail = divide((0, -y[0]*x[1]), S)[1]
    show("M(0)", (a, b), 28)
    show("H'(0)", divide((-2*b*b, -2*a*a), 3*S))
    show("tail of integral H^2", (0, tail), 26)
    show("C", (a-cost[1]-tail, b-cost[0]))
