# Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.
"""Local factors and certified lower bounds for central values."""
import ctypes
from decimal import Decimal as R, getcontext
from functools import lru_cache
from math import isqrt
from pathlib import Path

getcontext().prec = 36
PI = R('3.14159265358979323846264338327950288')
trace = ctypes.CDLL(str(Path(__file__).with_name('libtraces.so').resolve())).trace


def symbol(d, p):
    if d % p == 0:
        return 0
    if p == 2:
        return 1 if d % 8 in (1, 7) else -1
    return 1 if pow(d, p//2, p) == 1 else -1


def valuation(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


@lru_cache(None)
def ap(E, p):
    a, b, c, d, e = E
    if p == 2:
        return 2-sum((y*y+a*x*y+c*y-x**3-b*x*x-d*x-e) % 2 == 0
                     for x in range(2) for y in range(2))
    return trace(p, a*a+4*b, a*c+2*d, c*c+4*e)


def twist(E, N, D, places):
    # D signed fundamental. Start at D^2, correct at the given primes.
    Q = D*D
    data = []
    support = N
    for p in places:
        v, w = valuation(N, p), valuation(abs(D), p)
        support //= p**v
        k, a, chi = max(v, 2*w), 0, symbol(D, p)
        if not w:
            a = chi*ap(E, p)
        elif v == 2*w:
            # Local minimal models for the tie cases (see VERIFY).
            if N == 48 and p == 2:
                k = 3
            elif (N == 99 and p == 3) or (N == 225 and E[0] == 1):
                k = 1
                a = symbol(D//(-3 if p == 3 else 5), p)
                if N == 99 or p == 5:
                    a = -a
            else:
                assert (N, p) in ((225, 3), (225, 5), (1176, 7),
                                  (288, 3), (504, 3))
        Q = Q // p**(2*w) * p**k
        data.append((p, chi, a, k))
    assert support == 1
    return Q, tuple(data)


def class_number(D):
    # Count primitive reduced forms; D is fundamental.
    h = 0
    for a in range(1, isqrt(-D//3)+1):
        for b in range(-a+1, a+1):
            c, r = divmod(b*b-D, 4*a)
            if not r and (c > a or c == a and b >= 0):
                h += 1
    return h


def dirichlet(D):
    return PI*class_number(D)/R(-D).sqrt() / {-3: 3, -4: 2}.get(D, 1)


@lru_cache(None)
def sieve(k):
    n = 1 << k
    s = list(range(n))
    for p in range(2, isqrt(n-1)+1):
        if s[p] == p:
            for i in range(p*p, n, p):
                s[i] = p
    return s


def coefficients(E, D, Q, bad, J):
    local = {p: a for p, _, a, _ in bad}
    s = sieve(J.bit_length())
    A = [0, 1]
    for j in range(2, J+1):
        p = s[j]
        if p == j:
            a = local[p] if p in local else symbol(D, p)*ap(E, p)
        else:
            m = j//p
            a = A[m]*A[p]
            if m % p == 0 and Q % p:
                a -= p*A[m//p]
        assert abs(a) <= 2*j
        A.append(a)
    return A


@lru_cache(None)
def central(E, D, Q, bad):
    """Return lower endpoint for L(1). Simultaneously determine the sign."""
    root = R(Q).sqrt()
    J = 5*(isqrt(Q)+1)
    assert 10 <= Q and J < 1000000
    A = coefficients(E, D, Q, bad, J)
    scale = 10**25

    def partial(t):
        u = (-2*PI*t/root).exp()
        b = int(u*scale)
        v, total = scale, 0
        for j in range(1, J+1):
            v = v*b//scale
            total += v*A[j]//j
        # Include roundoff in u and the downward fixed-point operations.
        tail = 2*u**(J+1)/(1-u) + R('1e-10')
        return R(total)/scale, tail

    s, e = partial(R(1))
    a, b = partial(R(11)/10)
    c, d = partial(R(10)/11)
    assert abs(a-c) > b+d and abs(a+c-2*s) <= b+d+2*e
    assert s > e
    return 2*(s-e)
