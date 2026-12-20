# Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.
"""Verify the Shimura lift identities of §5 by the weight-two valence bound."""
from fractions import Fraction
from math import gcd
import bounds
import theta
import values


def lift(label, M, s, E, N, u, samples):
    """samples(b) gives C(u*j^2), 1 <= j <= b. Solve in the oldform basis."""
    assert M % (2*N) == 0 and theta.squarefree(u)
    index = M//2
    for p in theta.primes(M//2):
        index = index//p*(p+1)
    b = index//6
    c = list(samples(b))
    assert len(c) == b and c[0]
    A = [0]*(b+1)
    for d in range(1, b+1):
        if gcd(d, M) != 1:
            continue
        chi = 1
        for p in theta.primes(d):
            chi *= values.symbol(-s*u, p)**values.valuation(d, p)
        for j in range(1, b//d+1):
            A[d*j] += chi*c[j-1]
    a = values.coefficients(E, 1, N, (), b)
    R = M//(2*N)
    divisors = [r for r in range(1, R+1) if R % r == 0]
    old = [[a[n//r] if n % r == 0 else 0 for n in range(b+1)] for r in divisors]
    weights = theta.fit(old, A)
    assert weights[0] == c[0]
    terms = ' '.join(f'{r}:{w/c[0]}' for r, w in zip(divisors, weights) if w)
    print(f'{label:>5} {N:4} {u:2} {str(c[0]):>5} {b:4}  {terms}', flush=True)


def check_2160(i):
    def hessian(f):
        a, b, c, d, e, k = f
        return [[2*a, k, e], [k, 2*b, d], [e, d, 2*c]]

    def mul(A, B):
        return [[theta.dot(row, col) for col in zip(*B)] for row in A]

    P = [[[2, 5, 2], [3, -3, -11], [2, -2, 9]],
         [[1, 8, -4], [-4, -4, -5], [4, -3, -2]]]
    for T, f in zip(P, theta.auxiliary[i], strict=True):
        (a, b, c), (d, e, k), (g, h, j) = T
        assert a*(e*j-k*h)-b*(d*j-k*g)+c*(d*h-e*g) == -343
        assert mul(list(zip(*T)), mul(hessian(theta.forms[i]), T)) == [
            [49*x for x in row] for row in hessian(f)]
    assert theta.project(i, 11) == theta.project(i)


def regular(i, u):
    label = theta.labels[i]
    family = [theta.forms[i]] + theta.auxiliary[i]
    _, M, s = theta.data(family[0])
    if label == 2160:
        check_2160(i)
    projections = theta.project(i)
    for v, k in zip(projections[1:], theta.II[i], strict=True):
        def samples(b):
            series = [theta.coefficients(f, u, b*b) for f in family]
            return (theta.dot(v, [a[j*j] for a in series]) for j in range(1, b+1))
        lift(label, M, s, theta.curves[k-1], bounds.conductors[k-1], u, samples)


def pair(label, f, E, N, p, u):
    _, M, s = theta.data(f)
    a = theta.trace(E, p)
    assert M % p and abs(a) < p+1

    def hecke(c, n):
        return (c[p*p*n] + values.symbol(-s*n, p)*c[n]
                + (0 if n % (p*p) else p*c[n//(p*p)]))

    def samples(b):
        B = theta.bound(M)
        L = max(p*p*B, u*b*b)
        r = theta.coefficients(f, 1, p*p*L)
        C = [Fraction((p+1)*r[n]-hecke(r, n), p+1-a) for n in range(L+1)]
        assert all(hecke(C, n) == a*C[n] for n in range(B+1))
        return (C[u*j*j] for j in range(1, b+1))

    lift(label, M, s, E, N, u, samples)


if __name__ == '__main__':
    print('  row    N  u  C(u)   b2  r:coefficient')
    for i, u in enumerate([3, 1, 1, 2, 3, 1, 5, 2, 5, 11, 15, 5, 5, 5]):
        regular(i, u)
    # Cremona, allcurves.00000-09999. Targets and curves in paper §§4, 6–9.
    pair('OS', (1, 1, 10, 0, 0, 0), (0, 1, 0, 4, 4), 20, 3, 1)
    pair('K1', (1, 1, 7, 0, 0, 0), (1, 0, 1, 4, -6), 14, 3, 2)
    for label, f, p, u in [('R1', (1, 2, 5, 0, 1, 0), 3, 3),
                           ('R2', (1, 3, 6, 2, 0, 1), 3, 1),
                           ('HJ', (3, 32, 32, 32, 0, 0), 5, 3),
                           ('BC', (1, 2, 7, 1, 0, 0), 3, 3)]:
        pair(label, f, *bounds.extras[label][:2], p, u)
