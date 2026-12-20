# Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.
"""Bound the ratio of the absolute cusp contributions to the genus term."""
import sys
from fractions import Fraction
from math import gcd, isqrt
from decimal import Decimal as R
import prime
from theta import coefficients, labels
from values import ap, central, dirichlet, symbol, twist

# Cremona, allcurves.00000-09999. Paper Table 1 and §§7–9.
ceilings = dict(zip(labels, [579, 536, 260, 824, 446, 404, 230, 237, 730,
                            843, 607, 600, 592, 368], strict=True))
ceilings.update(R1=640, R2=555, HJ=712, BC=488)
conductors = [32, 48, 99, 27, 225, 225, 1176, 288, 56, 504]
limits = [6700000, 6700000, 270000000, 11000, 22000000, 380000000,
          850000000, 830000000, 720000, 94000, 2400000, 6700000,
          24000000, 700000000]
extras = {
    'R1': ((1, 1, 1, 0, 1), 38, 630654, (2, 19), 38),
    'R2': ((1, -1, 1, -1, 1), 62, 420000, (2, 31), 62),
    'HJ': ((0, -1, 0, 1, 0), 24, 21992387, (2, 3), 1),
    'BC': ((1, -1, 0, -4, 3), 55, 50752966, (2, 5, 11), 55),
}


def other_rows(label):
    E, N, limit, places, s = extras[label]
    if label == 'HJ':
        r = coefficients((3, 32, 32, 32, 0, 0), 1, 275)
        a = ap(E, 5)
        G = Fraction(r[275] + (symbol(-11, 5)-a)*r[11], 6-a)
        assert G == 3 and r[11] == 0
        yield 1, 11, G, [r[11]-G]
        return
    f = {'R1': (1, 2, 5, 0, 1, 0), 'R2': (1, 3, 6, 2, 0, 1),
         'BC': (1, 2, 7, 1, 0, 0)}[label]
    r = coefficients(f, 1, 9*200)
    seen = set()
    a = ap(E, 3)
    for m in range(1, 201):
        if gcd(m, N) != 1 or (label == 'BC' and m % 4 == 1):
            continue
        if any(m % (i*i) == 0 for i in range(2, isqrt(m)+1)):
            continue
        key = (m % 16 if m % 2 == 0 else m % 8,
               *(symbol(m, p) for p in places[1:]))
        G = Fraction(r[9*m] + (symbol(-s*m, 3)-a)*r[m], 4-a)
        C = r[m]-G
        if C and key not in seen:
            seen.add(key)
            yield 1, m, G, [C]
    assert len(seen) == (24 if label == 'BC' else 8)


def decide(label, limit, s, places, curves, rows, verbose):
    best = R(0)
    count = active = 0
    worst = None
    for t, m, G, Cs in rows:
        assert G > 0 and len(Cs) == len(curves)
        count += 1
        D = -s*m//gcd(s, m)**2
        if D % 4 != 1:
            D *= 4
        scale = R(limit)/(m*t*t)
        total = R(0)
        for (E, N), C in zip(curves, Cs):
            if C == 0:
                continue
            active += 1
            Q, bad = twist(E, N, D, places)
            L = central(E, D, Q, bad)
            log_bound = prime.upper(E, N, -D*scale, Q*scale**2, bad)
            ratio = abs(C/G)
            term = (R(ratio.numerator)/ratio.denominator * dirichlet(D)
                    / L.sqrt() * log_bound.exp() / scale.sqrt().sqrt())
            total += term
            if verbose:
                print(label, t, m, G, C, N, D, Q, f'{L:.9f}', f'{term:.9f}')
        if total > best:
            best, worst = total, (t, m)
    best += R('1e-12')
    print(f'{label:>5} {limit:>10} {count:4} {active:4} {best:.9f} {worst}', flush=True)
    return best < R(ceilings[label])/1000 < 1


def calibrate(kap, verbose):
    # Cremona, allcurves.00000-09999. References in paper §§4 and 6.
    if kap:
        E, N = (1, 0, 1, 4, -6), 14
        m = ([3, 11, 15, 159] + [2*j for j in (1, 3, 5, 11, 15, 17, 141, 159)]
             + [7, 987] + [14*j for j in (1, 11, 15, 141)])
        other, div, goal = (1, 2, 4, 2, 0, 0), 2, R("1.00197")
    else:
        E, N = (0, 1, 0, 4, 4), 20
        m = [1, 3, 7, 13, 19, 21, 31, 33]
        other, div, goal = (2, 2, 3, 0, -2, 0), 4, R("0.7191")
    r = coefficients((1, 1, 7 if kap else 10, 0, 0, 0), 1, max(m))
    s = coefficients(other, 1, max(m))
    for j in m:
        a, rem = divmod(r[j]-s[j], div)
        assert a and not rem
        D = (-28*j if j % 7 else -4*(j//7)) if kap else -40*j
        Q, bad = twist(E, N, D, (2, 7 if kap else 5))
        c = R(j).sqrt()*central(E, D, Q, bad)/(a*a)
        if not kap:
            c /= 4
        elif j % 7 == 0:
            c = 2*c/7
        assert c > goal + R('1e-12')
        if verbose:
            print(N, j, a, D, Q, c)
    print(f'Level {N}: {len(m)} calibrations > {goal}')


def main(which, verbose):
    import theta
    unknown = set(which) - set(map(str, ceilings)) - {'OS', 'K'}
    if unknown:
        sys.exit('Unknown row: ' + ', '.join(sorted(unknown)))
    ok = True
    for kap, key in enumerate(('OS', 'K')):
        if not which or key in which:
            calibrate(kap, verbose)
    print('  row      limit  cls  ref  max ratio    (t,m)')
    for i, label in enumerate(theta.labels):
        if which and str(label) not in which:
            continue
        pairs = [(theta.curves[k-1], conductors[k-1]) for k in theta.II[i]]
        places = tuple(theta.primes(theta.data(theta.forms[i])[1]))
        ok &= decide(label, limits[i], theta.S[i], places, pairs,
                     theta.rows(label), verbose)
    for label, (E, N, limit, places, s) in extras.items():
        if not which or label in which:
            ok &= decide(label, limit, s, places, [(E, N)], other_rows(label), verbose)
    assert ok


if __name__ == '__main__':
    args = sys.argv[1:]
    main([a for a in args if a != '-v'], '-v' in args)
