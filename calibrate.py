# Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.
"""Rational enclosures for the finite Waldspurger comparisons."""
from math import isqrt

S = 10**30
# Reference sets in paper §§4 and 6.
RAM = [1, 3, 7, 13, 19, 21, 31, 33]
KAP = ([3, 11, 15, 159] +
       [2*m for m in (1, 3, 5, 11, 15, 17, 141, 159)] +
       [7*m for m in (1, 141)] +
       [14*m for m in (1, 11, 15, 141)])

def ceildiv(n,d):
    return -(-n//d)

def atan(n):
    # S arctan(1/n) to error < 31 units by the alternating series.
    return sum((-1)**k*(S//((2*k+1)*n**(2*k+1))) for k in range(30))

pi = 16*atan(5) - 4*atan(239)  # Machin, error < 620 units

def start(q):
    # S exp(-pi/sqrt(q)) via 40 Taylor terms. Each downward rounding
    # of the positive term magnitudes adds at most one unit of error.
    r = isqrt(S*S*q)
    b = pi*S//r
    assert r >= 10*S and 0 < b < S
    # |b - S pi/sqrt(q)| < 64. Summed term errors < 800, tail < 1.
    v = z = S
    for k in range(1,40):
        v = v*b//(S*k)
        z += (-1)**k*v
    assert 0 < z-1000 < z+1000 < S
    return z-1000, z+1000

def coefficient(t, kap):
    # All forms dominate x^2 + y^2 + z^2.
    d = isqrt(t)
    r = range(-d,d+1)
    count = 0
    for z in r:
        for y in r:
            for x in r:
                if kap:
                    u = x*x+y*y+7*z*z
                    v = x*x+2*y*y+2*y*z+4*z*z
                else:
                    u = x*x+y*y+10*z*z
                    v = 2*x*x+2*y*y+3*z*z-2*x*z
                count += (u==t) - (v==t)
    assert count and count % (2 if kap else 4)==0
    return count//(2 if kap else 4)

def eta(n, shifts):
    # Product of four eta series with sum of shifts 24. Start at q^1.
    assert sum(shifts)==24
    a = [0]*(n+1)
    a[1] = 1
    for d in shifts:
        b = a[:]
        for m in range(1,isqrt(n//d)+1):
            sign = -1 if m%2 else 1
            for j in (d*m*(3*m-1)//2,d*m*(3*m+1)//2):
                if j>n: continue
                for i in range(1,n+1-j):
                    if a[i]:
                        b[i+j] += sign*a[i]
        a = b
    return a

def chi(d,n):
    if n%2==0:
        return 0
    a = (-d)%n
    s = 1
    while a:
        while a%2==0:
            if n%8 in (3,5):
                s = -s
            a //= 2
        if a%4 == n%4 == 3:
            s = -s
        a,n = n%a,a
    return s if n==1 else 0

def parameters(t, kap):
    if not kap:
        d, f = 40*t,1
    elif t%7:
        d, f = 28*t,1
    else:
        d, f = 4*(t//7),7
    q = f*d*d
    return d,q,13*(isqrt(q)+1)

def series(z, coeff):
    # Outward fixed-point rounding. Hasse gives |a(n)/n| <= d(n)/sqrt(n) <= 2.
    u,v = z
    a=b=S
    lo=hi=0
    for n,c in enumerate(coeff,1):
        a,b = a*u//S, ceildiv(b*v,S)
        if c:
            lo += (c*(a if c>0 else b))//n
            hi += ceildiv(c*(b if c>0 else a),n)
    err = ceildiv(2*b*v,S-v)
    return lo-err, hi+err

def square(z):
    return z[0]**2//S,ceildiv(z[1]**2,S)

def check(t, kap, a):
    d,q,n = parameters(t,kap)
    c = [a[i]*chi(d,i) for i in range(1,n+1)]
    z = start(q)
    z2 = square(z)
    x,y = series(z,c),series(square(z2),c)
    # A negative functional equation would imply equality of these sums.
    assert x[0]>y[1] or y[0]>x[1]
    lo,hi = series(z2,c)
    assert 0<lo<=hi and x[0]+y[0]<=2*hi and x[1]+y[1]>=2*lo
    r = isqrt(t*S*S)
    h = coefficient(t,kap)
    num,den = (1,4) if not kap else ((1,1) if t%7 else (2,7))
    # num*sqrt(t)*L_t(1)/(den*h^2) must clear the claimed period bound.
    v = 10**10
    u1 = 2*num*r*lo*v//(den*h*h*S*S)
    u2 = ceildiv(2*num*(r+1)*hi*v,den*h*h*S*S)
    assert u1 > (10019700000 if kap else 7191000000)
    print(f'{t:5} {h:4} {d:6} {q:9} {u1:12} {u2:12}')

if __name__ == '__main__':
    print('    t    a      d         Q     lower*1e10  upper*1e10')
    # Eta products from Ono–Soundararajan (6) and Reinke, p. 46.
    for kap,ts,shifts in ((False,RAM,(10,10,2,2)),(True,KAP,(14,7,2,1))):
        n = max(parameters(t,kap)[2] for t in ts)
        a = eta(n,shifts)
        for t in ts:
            check(t,kap,a)
