# Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.

"""Prime-power bounds for the elliptic and odd quadratic Dirichlet series."""
from decimal import Decimal as R, ROUND_HALF_EVEN, localcontext
from functools import lru_cache
from math import isqrt

HALF = R("0.5")
PAD = R("1e-15")
PI = R("3.14159265358979323846264338327950288")
GAMMA = R("0.57721566490153286060651209008240243")


@lru_cache(None)
def parameters(x, y):
    """Logarithms, Dirichlet weight and slope in log n for the half ratio."""
    assert 8 <= x <= 100000 and 50 <= y <= 100000
    X, Y = R(x).ln(), R(y).ln()
    u = 2 / R(y).sqrt()
    den = 1 - (2 + u) / Y
    assert den > R("0.4")
    B = (1 / Y + u / Y**2) / den
    slope = ((1 + HALF) / X + B - 1 / Y) / 2
    return X, Y, B, slope


@lru_cache(None)
def primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p) // p + 1)
    return tuple(p for p in range(2, limit + 1) if sieve[p])


@lru_cache(None)
def trace(E, p):
    """Good-prime trace for [a1,a2,a3,a4,a6]."""
    a, b, c, d, e = E
    if p == 2:
        return 2 - sum((y*y + (a*x+c)*y - ((x+b)*x+d)*x-e) % 2 == 0
                       for x in (0, 1) for y in (0, 1))
    legendre = [-1] * p
    legendre[0] = 0
    for y in range(1, (p+1)//2):
        legendre[y*y % p] = 1
    return -sum(legendre[((a*x+c)**2 + 4*(((x+b)*x+d)*x+e)) % p]
                for x in range(p))


@lru_cache(None)
def weights(p, x, y):
    """Multipliers of the trace of Frobenius to power k and of chi(p)^k."""
    X, Y, B, _ = parameters(x, y)
    n, k = p, 1
    out = []
    while n <= max(x, y):
        v = R(n).ln()
        f = (-HALF*v/X).exp() * (1-v/X) / (2*k*n) if n < x else R(0)
        g = -(1+B*v) * (1-v/Y) / (k*n) if n < y else R(0)
        out.append((f, g))
        n, k = n*p, k+1
    return tuple(out)


def local(p, a, exponent, chi, x, y):
    """For chi=None maximise jointly over all possible local characters."""
    if exponent == 1:
        assert abs(a) == 1
    if exponent >= 2:
        assert a == 0
    assert exponent >= 0 and a*a <= 4*p
    prev, cur = 2, a
    odd = even = R(0)
    for k, (f, g) in enumerate(weights(p, x, y), 1):
        v = f*cur + (g if chi is None else g*chi**k)
        if k % 2:
            odd += v
        else:
            even += v
        prev, cur = cur, a*cur - (p*prev if exponent == 0 else 0)
    return max(R(0), even+abs(odd)) if chi is None else even+odd


@lru_cache(None)
def free_sum(E, N, fixed, x, y):
    # Every bad prime of the base curve must have supplied local data.
    rest = N
    for p in fixed:
        assert p >= 2
        while rest % p == 0:
            rest //= p
    assert rest == 1
    return sum((local(p, trace(E, p) if p < x else 0, 0, None, x, y)
                for p in primes(max(x, y)) if p not in fixed), R(0))


@lru_cache(None)
def prime_sum(E, N, bad, x, y):
    fixed = tuple(p for p, _, _, _ in bad)
    assert N > 0 and len(set(fixed)) == len(fixed)
    total = free_sum(E, N, fixed, x, y)
    for p, chi, ap, exponent in bad:
        assert chi in (-1, 0, 1)
        total += local(p, ap, exponent, chi, x, y)
    return total


def constant(D, Q, x, y, original=False):
    """Non-prime terms in the bound on log(sqrt(abs(L_E(1)))/L(1,chi))."""
    X, Y, B, _ = parameters(x, y)
    assert 1 <= D <= 10**100 and 1 <= Q <= 10**100
    if original:  # Chandee (19), for comparison only
        ell = ((1+HALF)*(Q.sqrt()/(PI*R(2).sqrt())).ln()/X
               + 2*(HALF+HALF**2)/X**2 + 8*(-HALF).exp()/(R(x).sqrt()*X**2))
    else:
        ell = ((1+HALF)*((Q.sqrt()/(2*PI)).ln()-GAMMA)/X
               + (HALF+HALF**2/2)*PI**2/(6*X**2)
               + (-HALF).exp()/((x-1)*X**2))
    return (ell + (B-1/Y)*((D/PI).ln()-GAMMA) + B*PI**2/(12*Y))/2


def upper(E, N, D, Q, bad, x=1250, y=10000):
    """Bound log(sqrt(abs(L_E(1)))/L(1,chi)) at a threshold.

    E and N are the base Weierstrass tuple and conductor. D and Q are
    the absolute fundamental discriminant and twist conductor at the
    threshold. Supply (p, chi(p), twisted trace, twisted conductor
    exponent) for every fixed prime, including all primes dividing N.

    At precision 36 each elementary operation, ln, exp or sqrt has
    relative error < 1e-35. The weights have absolute error < 1e-29
    (logs below 12, divisors X,Y > 2 and den > .4). Integer traces and
    recurrences are exact, with power sums bounded by 2 sqrt(100000).
    Fewer than 100000 powers occur. Even adding one rounding error
    per addition at a partial sum of 1e8 costs < 1e-21 altogether.
    The log conductors are below 231 and have no small divisors.
    The allowance also covers input D,Q rounded to 20 significant digits.
    """
    with localcontext() as ctx:
        ctx.prec, ctx.rounding = 36, ROUND_HALF_EVEN
        s = prime_sum(tuple(E), N, tuple(sorted(bad)), x, y)
        return s + constant(R(D), R(Q), x, y) + PAD


def period(u, A, B):
    """Jensen lower sum for the two integrals after splitting at 1."""
    m, scale = 2000, 10**10
    c, total = 15*m**4, 0
    for i in range(m):
        U = 5*m*m*((i+1)**3-i**3)
        V = 3*((i+1)**5-i**5)
        for P in (V+A*U+B*c, c+A*U+B*V):
            total += isqrt(scale**2*c//P)
    return R(2*u*total)/(scale*m)


def main():
    # Cremona, allcurves.00000-09999. Cutoffs and conductors in paper §§4, 6.
    ram = (0, 1, 0, 4, 4)
    kap = (1, 0, 1, 4, -6)
    r, k = period(1, 20, 500), period(2, -91, 6272)
    print("Period lower bounds", r, k)
    assert r > R("0.7191") and k > R("1.00197")
    x, y = 1250, 10000
    _, _, B, slope = parameters(x, y)
    print(f"x={x} y={y} B={B:.12f} slope(log R)={2*slope:.12f}")
    assert 2*slope+PAD < HALF
    old_slope = parameters(600, 2100)[3]
    intercept = 2*constant(2*PI, 4*PI**2, 600, 2100, True)
    print(f"Original non-prime terms for Q=D^2: {intercept:.12f} "
          f"+ {old_slope:.12f} log(Q/(4 pi^2))")
    print("All following sums and logarithms use R = |L_E(1)| / L(1,chi)^2.")
    print("Case        S(600,2100)   old upper     S(1250,10000) upper         required")
    rows = (
        ("Ramanujan", ram, 20, 30000000, 40, 1, 1, 10*R("0.7191"),
         ((2, 0, 0, 6), (5, 0, 0, 2))),
        ("Kap 7 copr.", kap, 14, 200000000, 28, 1, 1, 7*R("1.00197"),
         ((2, 0, 0, 4), (7, 0, 0, 2))),
        ("Kap 7|n", kap, 14, 200000000, 4, 7, 7, 2*R("1.00197"),
         ((2, 0, 0, 4), (7, -1, -1, 1))),
    )
    for name, E, N, n, num, den, f, mult, bad in rows:
        D = R(num*n)/den
        Q = f*D**2
        old_s = 2*prime_sum(E, N, bad, 600, 2100)
        old = old_s + 2*constant(D, Q, 600, 2100, True)
        s = 2*prime_sum(E, N, bad, x, y)
        bound = 2*upper(E, N, D, Q, bad, x, y)
        if N == 14:
            # At 2 the twist is additive for both odd and even indices.
            even_bad = ((2, 0, 0, 6), bad[1])
            assert bound == 2*upper(E, N, D, Q, even_bad, x, y)
        need = (mult*R(n).sqrt()/PI**2).ln() - PAD
        print(f"{name:11} {old_s:.10f}  {old:.10f}  {s:.10f}  "
              f"{bound:.10f}  {need:.10f}")
        assert bound < need


if __name__ == "__main__":
    with localcontext() as context:
        context.prec, context.rounding = 36, ROUND_HALF_EVEN
        main()
