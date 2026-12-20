// Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.

#include <stdint.h>
#include <stdlib.h>

typedef int64_t I;

/* Return floor(sqrt(n/d)). The inputs in this check have n/d < 2^30. */
static I radius(I n, I d) {
    I r = 0;
    while ((r+1)*(r+1)*d <= n) ++r;
    return r;
}

static int mod(I n, int h) { return (int)((n % h + h) % h); }

/* Tabulate the coefficients of U(h) theta_Q through index B. */
void theta(const int *f, int h, int B, I *out) {
    const I a=f[0], b=f[1], c=f[2], d=f[3], e=f[4], k=f[5];
    const I D=4*a*b*c+d*e*k-a*d*d-b*e*e-c*k*k, N=(I)h*B;
    /* Q >= x^2 / (Q^{-1})_11 and cyclic permutations, where the
       symmetric matrix of Q has half the mixed coefficients. */
    const I X=radius(N*(4*b*c-d*d),D), Y=radius(N*(4*a*c-e*e),D);
    const I Z=radius(N*(4*a*b-k*k),D);
    /* For each linear and constant coefficient modulo h, list the
       allowed residues of x. Each pair (linear,x) occurs exactly once. */
    int *head=malloc((size_t)h*h*sizeof(int));
    int *next=malloc((size_t)h*h*sizeof(int));
    if (!head || !next) abort();
    for (int j=0; j<h*h; ++j) head[j]=-1;
    for (int u=0; u<h; ++u)
        for (int x=0; x<h; ++x) {
            int j=h*u+mod(-x*(a*x+u),h);
            next[h*u+x]=head[j];
            head[j]=x;
        }
    /* Pair (x,y,z) with (-x,-y,-z) off the plane z=0. */
    for (I z=0; z<=Z; ++z)
        for (I y=-Y; y<=Y; ++y) {
            I C=b*y*y+c*z*z+d*y*z, A=e*z+k*y;
            int off=h*mod(A,h);
            for (int r=head[off+mod(C,h)]; r>=0; r=next[off+r]) {
                I x=mod(r+X,h)-X, n=(a*x+A)*x+C;
                I diff=h*(a*(2*x+h)+A);
                for (; x<=X; x+=h) {
                    if (n<=N) out[n/h] += z ? 2 : 1;
                    n+=diff;
                    diff+=2*a*h*h;
                }
            }
        }
    free(head);
    free(next);
}
