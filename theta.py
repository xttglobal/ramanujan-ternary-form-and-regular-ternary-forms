# Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.

"""Exact Hecke projections and local support for Lemke Oliver's fourteen forms."""

import ctypes as ct
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm, prod
from pathlib import Path

# Rows in Tables 2.1 and 2.2. Coefficient order x^2,y^2,z^2,yz,xz,xy.
labels = [224, 240, 297, 405, 720, 1125, 1620, 3375, 8232, 10125, 24696, 2160, 2592, 4536]
forms = [
    (3, 6, 14, 4, 2, 2),
    (1, 5, 13, 2, 1, 1),
    (1, 6, 13, 3, 1, 0),
    (2, 5, 11, 2, 2, 1),
    (3, 5, 15, 3, 3, 3),
    (1, 10, 29, 5, 1, 0),
    (5, 8, 11, -4, 1, 2),
    (2, 15, 32, 15, 1, 0),
    (5, 13, 33, -6, 3, 1),
    (9, 11, 29, -4, 3, 6),
    (11, 15, 39, -3, 6, 3),
    (5, 9, 15, 9, 3, 3),
    (5, 9, 17, 6, 5, 3),
    (5, 9, 27, 0, 3, 3),
]

# Auxiliary theta series. For 2160 lifts.py also verifies genus membership.
auxiliary = [
    [(6, 7, 7, 0, 6, -2)],
    [(4, 5, 5, -5, 2, 2)],
    [(4, 4, 6, 3, -3, 1)],
    [(5, 5, 6, 3, 0, 5)],
    [(5, 5, 11, 4, -5, -5)],
    [(4, 9, 11, -9, -4, 3)],
    [(5, 5, 23, 4, -1, 5)],
    [(8, 8, 17, -7, 8, 1)],
    [(13, 13, 17, 10, 11, 9)],
    [(9, 11, 36, 3, -9, 9)],
    [(11, 23, 29, 13, -11, -5)],
    [(5, 5, 29, 1, 1, -5), (5, 11, 11, 7, -1, -1)],
    [(9, 9, 11, 0, 3, 9), (5, 5, 27, -3, -3, 1)],
    [(9, 9, 20, 6, -6, -9), (9, 11, 17, 8, 9, 9)],
]

# Cremona, allcurves.00000-09999. Paper Table 1.
# 32a, 48a, 99b, 27a, 225b, 225c, 1176h, 288e, 56a, 504d.
curves = [
    (0, 0, 0, -1, 0),
    (0, 1, 0, -4, -4),
    (1, -1, 1, -59, 186),
    (0, 0, 1, 0, -7),
    (0, 0, 1, 0, 156),
    (1, -1, 1, -5, -628),
    (0, 1, 0, 572, -13504),
    (0, 0, 0, 27, 0),
    (0, 0, 0, 1, 2),
    (0, 0, 0, -54, -243),
]
II = [[1], [2], [3], [4], [2], [5], [4], [6], [7], [5], [7], [2], [1, 8], [9, 10]]  # one-based



def data(f):
    """Hessian determinant, theta level, squarefree part of det/2."""
    a, b, c, d, e, k = f
    D = 8*a*b*c + 2*d*e*k - 2*a*d*d - 2*b*e*e - 2*c*k*k
    assert a > 0 and 4*a*b > k*k and D > 0
    M = 2*D // gcd(2*D, 4*b*c-d*d, 4*a*c-e*e, 4*a*b-k*k,
                   2*(d*e-2*c*k), 2*(e*k-2*a*d), 2*(d*k-2*b*e))
    s = D//2
    p = 2
    while p*p <= s:
        while s % (p*p) == 0:
            s //= p*p
        p += 1
    return D, M, s


S = [data(f)[2] for f in forms]


def primes(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def charts(p, m):
    """Primitive vectors divided by their first unit coordinate."""
    for a, b in product(range(m), repeat=2):
        yield 1, a, b
    for a, b in product(range(0, m, p), range(m)):
        yield a, 1, b
    for a, b in product(range(0, m, p), repeat=2):
        yield a, b, 1


def unit(x, p):
    return x % 8 if p == 2 else pow(x, (p-1)//2, p)


def local(f, p):
    """Pairs (least valuation, unit class), omitting impossible classes."""
    a, b, c, d, e, k = f
    width = 8 if p == 2 else p
    count = 8 if p == 2 else 4
    result = {}
    for i in range(10):
        power = p**i
        zero = False
        for x, y, z in charts(p, width*power):
            n = a*x*x + b*y*y + c*z*z + d*y*z + e*x*z + k*x*y
            if n % power:
                continue
            u = (n//power) % width
            if u % p == 0:
                zero = True
                continue
            result.setdefault((i % 2, unit(u, p)), i)
        if not zero or len(result) == count:
            return sorted((v, u) for (_, u), v in result.items())
    raise ArithmeticError("increase local search range")


def bound(M):
    """Valence bound for weight 3/2, obtained by taking fourth powers."""
    for p in primes(M):
        M = M//p * (p+1)
    return M//8


@cache
def counter():
    fn = ct.CDLL(str(Path(__file__).with_name('libtheta.so').resolve())).theta
    fn.argtypes = [ct.POINTER(ct.c_int), ct.c_int, ct.c_int, ct.POINTER(ct.c_int64)]
    fn.restype = None
    return fn


def coefficients(f, h, limit):
    assert 0 < h <= 2500 and 0 < h*limit < 20000000
    out = (ct.c_int64 * (limit+1))()
    counter()((ct.c_int * 6)(*f), h, limit, out)
    assert out[0] == 1
    return out


def trace(E, p):
    a1, a2, a3, a4, a6 = E
    return p - sum((y*y+a1*x*y+a3*y-x**3-a2*x*x-a4*x-a6) % p == 0
                   for x, y in product(range(p), repeat=2))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def fit(columns, target):
    """Solve at independent indices, then verify every index through the bound."""
    echelon = {}
    for n, y in enumerate(target):
        row = [Fraction(c[n]) for c in columns] + [Fraction(y)]
        for j, pivot in echelon.items():
            if row[j]:
                row = [x-row[j]*z for x, z in zip(row, pivot)]
        j = next((j for j, x in enumerate(row[:-1]) if x), None)
        if j is None:
            assert not row[-1]
            continue
        row = [x/row[j] for x in row]
        for k, pivot in echelon.items():
            echelon[k] = [x-pivot[j]*z for x, z in zip(pivot, row)]
        echelon[j] = row
        if len(echelon) == len(columns):
            break
    sol = [echelon[j][-1] for j in range(len(columns))]
    assert all(dot(sol, row) == y for row, y in zip(zip(*columns), target))
    return sol


def project(i, ell=None):
    """Identify theta's components using their distinct T(ell^2) eigenvalues."""
    f = forms[i]
    family = [f] + auxiliary[i]
    D, M, s = data(f)
    assert D == (8 if i == 0 else 2)*labels[i]
    assert all(data(g) == (D, M, s) for g in family)
    if ell is None:
        ell = 11 if labels[i] == 4536 else next(p for p in (3, 5, 7) if M % p)
    eigen = [ell+1] + [trace(curves[j-1], ell) for j in II[i]]
    assert len(set(eigen)) == len(eigen)
    B = bound(M)
    ell2 = ell*ell
    series = [coefficients(g, 1, ell2*B) for g in family]
    # The Legendre symbol of -sn, with 0 mapped to 0.
    symbol = [0 if n % ell == 0 else 1 if unit(-s*n, ell) == 1 else -1
              for n in range(B+1)]
    matrix = []
    for a in series:
        image = [a[n*ell2] + symbol[n]*a[n] + (0 if n % ell2 else ell*a[n//ell2])
                 for n in range(B+1)]
        matrix.append(fit(series, image))

    if labels[i] == 2160:
        assert matrix == {7: [[4, 2, 2]]*3,
                          11: [[4, 4, 4], [8, 4, 0], [8, 0, 4]]}[ell]

    def apply(v):
        return [dot(v, col) for col in zip(*matrix)]

    # Lagrange interpolation in T(ell^2), applied to theta_Q.
    basis = [Fraction(1)] + [Fraction(0)]*(len(family)-1)
    components = []
    for lam in eigen:
        v = basis
        for mu in eigen:
            if lam != mu:
                v = [(x-mu*y)/(lam-mu) for x, y in zip(apply(v), v)]
        assert apply(v) == [lam*x for x in v] and any(v)
        components.append(v)
    assert list(map(sum, zip(*components))) == basis
    return components


def squarefree(n):
    return all(n % (p*p) for p in primes(n))


def samples(f, h, ps, requested, B, B0, family, components):
    """Find a common witness for all components not proved zero on a class."""
    # First prove any U(h) identities at their smaller, unfiltered level.
    old = [coefficients(g, h, B0) for g in family]
    zero = [all(not dot(v, col) for col in zip(*old)) for v in components[1:]]
    limit = B0 if all(zero) else B
    series = old if limit == B0 else [coefficients(g, h, limit) for g in family]
    records = {key: [] for key in requested}
    for u in range(1, limit+1):
        if gcd(u, prod(ps)) > 1:
            continue
        key = tuple(unit(u, p) for p in ps)
        if key in records:
            col = [c[u] for c in series]
            records[key].append((u, [dot(v, col) for v in components]))
    for key, entries in records.items():
        live = [any(w[j] for _, w in entries) for j in range(1, len(components))]
        for u, w in entries:
            if squarefree(u) and all(bool(c) == a for c, a in zip(w[1:], live)):
                assert w[0] > 0
                yield u, w
                break
        else:
            raise ArithmeticError((f, h, key, live, len(entries)))


@cache
def rows(label):
    """Return (t, squarefree m, genus coefficient, signed cusp coefficients)."""
    i = labels.index(label)
    f = forms[i]
    _, M, _ = data(f)
    ps = tuple(primes(M))
    d = 4*prod(ps)
    B = bound(lcm(M, d*d))
    components = project(i)
    family = [f] + auxiliary[i]
    groups = {}
    for types in product(*(local(f, p) for p in ps)):
        h = prod(p**v for p, (v, _) in zip(ps, types))
        # The index after U(h) has to be a unit of the corresponding class.
        key = tuple(a * unit(h//p**v, p) % (8 if p == 2 else p)
                    for p, (v, a) in zip(ps, types))
        groups.setdefault(h, []).append(key)
    result = []
    for h, keys in sorted(groups.items()):
        assert len(keys) == len(set(keys))
        r = data_squarefree(h)
        t = isqrt(h//r)
        assert t*t*r == h
        B0 = bound(lcm(M, 4*r))
        for u, w in samples(f, h, ps, keys, B, B0, family, components):
            result.append((t, r*u, w[0], w[1:]))
    assert len(result) == sum(map(len, groups.values()))
    return result


def data_squarefree(n):
    for p in primes(n):
        while n % (p*p) == 0:
            n //= p*p
    return n


if __name__ == '__main__':
    for label in labels:
        result = rows(label)
        active = [sum(bool(row[3][j]) for row in result) for j in range(len(result[0][3]))]
        print(label, 'classes', len(result), 'nonzero', *active,
              'largest sample', max(t*t*m for t, m, _, _ in result), flush=True)
