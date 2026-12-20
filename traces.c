// Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.

#include <stdlib.h>

/* a_p = -sum_x ((4x^3 + b2 x^2 + 2 b4 x + b6)/p), p odd.
   Tabulate quadratic residues, then advance the cubic by differences. */
static int mod(int n, int p) { return (n % p + p) % p; }

int trace(int p, int b2, int b4, int b6) {
    unsigned char *square = calloc(p, 1);
    if (!square) abort();
    for (long long i = 1; i <= p/2; ++i) square[i*i % p] = 2;
    square[0] = 1;
    int f = mod(b6,p), g = mod(4+b2+2*b4,p), h = mod(24+2*b2,p);
    int fourth = 24 % p, a = p;
    for (int i = 0; i < p; ++i) {
        a -= square[f];
        f += g; if (f >= p) f -= p;
        g += h; if (g >= p) g -= p;
        h += fourth; if (h >= p) h -= p;
    }
    free(square);
    return a;
}
