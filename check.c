// Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.
/* Exact representation checks. Usage: ./check [ID [inclusive_limit]]
   For HJ the limit is on N = 24n + 35, and the exceptions are printed as n. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef long long Int;
typedef uint64_t Word;
enum { PREFIX = 100000 };

typedef struct {
    const char *id;
    Int a,b,c,d,e,f;   /* ax^2 + by^2 + cz^2 + dyz + exz + fxy */
    Int limit;
    enum { LOCAL, RAMANUJAN, KAPLANSKY, ODD, PARTITION, COPRIME5 } test;
    const int *misses; /* sorted, terminated by 0 */
} Form;

/* Data sources and cutoffs
   A. Ono–Soundararajan, Thm. 3, Chandee §4 and paper §4.
   B. Jagy–Kaplansky–Schiemann, Tables 1–2 and Added in proof, Oh §3, Lemke Oliver, Thm. 1.1 and Tables 2.1–2.2, paper §5.
   C. Reinke, Thm. 6, Chandee §4 and paper §6.
   D. Rouse, Conj. 1 and Thm. 7, first two forms, paper §7.
   E. Hanusa–Nath via Hanson–Jameson, Thms. 2–3 and Cor. 4, paper §8.
   F. Bordignon–Cherubini, Thm. 1.9, Table 1, case Q5b, paper §9.
*/
static const int os[] = {3,7,21,31,33,43,67,79,87,133,217,219,223,253,307,391,679,2719,0};
static const int k1[] = {
    3,6,14,19,22,31,51,55,66,94,139,142,154,159,166,214,235,283,322,406,439,
    534,559,595,651,670,714,874,946,1435,1726,2086,2131,2170,2310,2419,2506,
    3262,3346,3559,4759,4879,6034,6643,8554,9814,10591,13699,13846,20734,
    24514,50155,73906,0
};
static const int k2[] = {7,10,79,259,1771,0};
static const int hj[] = {2,12,13,73,0};
static const int none[] = {0};
static const Form forms[] = {
    {"OS",     1, 1,10, 0, 0, 0,  30000000, RAMANUJAN, os},
    {"224",    3, 6,14, 4, 2, 2,   6700000, LOCAL, none},
    {"240",    1, 5,13, 2, 1, 1,   6700000, LOCAL, none},
    {"297",    1, 6,13, 3, 1, 0, 270000000, LOCAL, none},
    {"405",    2, 5,11, 2, 2, 1,     11000, LOCAL, none},
    {"720",    3, 5,15, 3, 3, 3,  22000000, LOCAL, none},
    {"1125",   1,10,29, 5, 1, 0, 380000000, LOCAL, none},
    {"1620",   5, 8,11,-4, 1, 2, 850000000, LOCAL, none},
    {"3375",   2,15,32,15, 1, 0, 830000000, LOCAL, none},
    {"8232",   5,13,33,-6, 3, 1,    720000, LOCAL, none},
    {"10125",  9,11,29,-4, 3, 6,     94000, LOCAL, none},
    {"24696", 11,15,39,-3, 6, 3,   2400000, LOCAL, none},
    {"2160",   5, 9,15, 9, 3, 3,   6700000, LOCAL, none},
    {"2592",   5, 9,17, 6, 5, 3,  24000000, LOCAL, none},
    {"4536",   5, 9,27, 0, 3, 3, 700000000, LOCAL, none},
    {"K1",     1, 1, 7, 0, 0, 0, 200000000, KAPLANSKY, k1},
    {"K2",     1, 2, 4, 2, 0, 0, 200000000, KAPLANSKY, k2},
    {"R1",     1, 2, 5, 0, 1, 0,    630654, ODD, none},
    {"R2",     1, 3, 6, 2, 0, 1,    420000, ODD, none},
    {"HJ",     3,32,32,32, 0, 0,  21992387, PARTITION, hj},
    {"BC",     1, 2, 7, 1, 0, 0,  50752966, COPRIME5, none}
};

static void fail(const char *message) {
    fprintf(stderr, "%s\n", message);
    exit(EXIT_FAILURE);
}

static void *zeros(size_t count, size_t size) {
    void *p = calloc(count, size);
    if (!p) fail("Insufficient memory");
    return p;
}

static Int value(Form q, Int x, Int y, Int z) {
    return q.a*x*x + q.b*y*y + q.c*z*z + q.d*y*z + q.e*x*z + q.f*x*y;
}

/* Twice the symmetric matrix of the polynomial has determinant det. */
static Int det(Form q) {
    return 8*q.a*q.b*q.c + 2*q.d*q.e*q.f
        - 2*(q.a*q.d*q.d + q.b*q.e*q.e + q.c*q.f*q.f);
}

static void mark(Word *bits, Int n) {
    bits[n/64] |= UINT64_C(1) << (n%64);
}

static void exclude(Word *bits, Int limit, Int start, Int step) {
    for (Int n=start; n<=limit; n+=step) mark(bits,n);
}

/* Unit square classes in order 1,3,5,7 mod 8 or square, nonsquare. */
static int unit_class(int p, int u) {
    if (p==2) return u/2;
    for (int x=1; x<p; x++) if (x*x%p==u) return 0;
    return 1;
}

/* Normalise a primitive triple by its first unit coordinate. Its value
   changes by a unit square. At valuation v we need precision p^v times
   8 or p. Stop when all classes occur or no primitive value has higher
   valuation. Multiplication by p^2 recovers all higher like parities. */
static void local(Form q, int p, Word *excluded) {
    int mod = p==2 ? 8 : p, width = p==2 ? 4 : 2, found = 0;
    char code[] = "--------";
    code[2*width] = 0;
    Int power = 1;
    for (int v=0; ; v++, power*=p) {
        Int m = mod*power;
        if (v>9 || m>4096) fail("Local search exceeded its range");
        int higher = 0;
        for (int chart=0; chart<3; chart++)
            for (Int i=0; i<m; i+=chart==0 ? 1 : p)
                for (Int j=0; j<m; j+=chart==2 ? p : 1) {
                    Int r = chart==0 ? value(q,1,i,j)
                          : chart==1 ? value(q,i,1,j) : value(q,i,j,1);
                    if (r%power) continue;
                    int u = (r/power)%mod;
                    if (u%p==0) { higher=1; continue; }
                    int k = width*(v%2)+unit_class(p,u);
                    if (code[k]=='-') { code[k]='0'+v; found++; }
                }
        if (found==2*width || !higher) break;
    }
    printf(" %d=%s",p,code);
    power = 1;
    for (int v=0; power<=q.limit; v++, power*=p)
        for (int u=1; u<mod; u++) if (u%p) {
            char min = code[width*(v%2)+unit_class(p,u)];
            if (min=='-' || v<min-'0') exclude(excluded,q.limit,u*power,mod*power);
        }
}

static void sieve(Form q, Word *excluded) {
    mark(excluded,0);
    switch (q.test) {
    case LOCAL: {
        Int d = 2*det(q);
        for (int p=2; d>1; p++) if (d%p==0) {
            local(q,p,excluded);
            while (d%p==0) d/=p;
        }
        break;
    }
    case RAMANUJAN:
        for (Int t=1; 6*t<=q.limit; t*=4) exclude(excluded,q.limit,6*t,16*t);
        break;
    case KAPLANSKY:
        for (int r=0; r<49; r++) if (r==0 || r==21 || r==35 || r==42)
            exclude(excluded,q.limit,r,49);
        break;
    case ODD: exclude(excluded,q.limit,2,2); break;
    case PARTITION:
        for (int r=0; r<24; r++) if (r!=11) exclude(excluded,q.limit,r,24);
        mark(excluded,11);
        break;
    case COPRIME5: exclude(excluded,q.limit,5,5); break;
    }
}

/* Integer floor of sqrt(n/d). All bounds here are below 10^6. */
static Int radius(Int n, Int d) {
    Int r=0;
    while ((r+1)*(r+1)<=n/d) r++;
    return r;
}

/* Independent direct enumeration. For the matrix A of 2Q, Cauchy-Schwarz
   gives x_i^2 <= 2Q (A^{-1})_ii. Use the three diagonal cofactors. */
static void direct(Form q, Int limit, Word *bits) {
    Int X=radius(2*limit*(4*q.b*q.c-q.d*q.d),det(q));
    Int Y=radius(2*limit*(4*q.a*q.c-q.e*q.e),det(q));
    Int Z=radius(2*limit*(4*q.a*q.b-q.f*q.f),det(q));
    for (Int x=-X; x<=X; x++)
        for (Int y=-Y; y<=Y; y++)
            for (Int z=-Z; z<=Z; z++) {
                Int n = value(q,x,y,z);
                if (n<=limit) mark(bits,n);
            }
}

/* Second full computation for Ramanujan's form. A positive integer
   is a sum of two squares iff no prime 3 mod 4 has odd valuation.
   Zero is also a sum of two squares. */
static Word *ramanujan(Int limit) {
    unsigned char *composite=zeros(limit+1,1), *bad=zeros(limit+1,1);
    for (Int p=2; p*p<=limit; p++) if (!composite[p])
        for (Int r=p*p; r<=limit; r+=p) composite[r]=1;
    for (Int p=3; p<=limit; p+=4) if (!composite[p])
        for (Int r=p; r<=limit; r+=p) {
            Int u=r/p;
            int odd=1;
            while (u%p==0) { u/=p; odd=!odd; }
            if (odd) bad[r]=1;
        }
    free(composite);
    Word *bits=zeros(limit/64+1,sizeof(Word));
    for (Int n=0; n<=limit; n++)
        for (Int z=0; 10*z*z<=n; z++)
            if (!bad[n-10*z*z]) { mark(bits,n); break; }
    free(bad);
    return bits;
}

typedef struct {
    const Word *bits;
    Int delta;
} Shift;

static Int fold(Int t, Int a) {
    Int s = llabs(t)%(2*a);
    return s>a ? 2*a-s : s;
}

/* Write 4aQ = w^2 + R(y,z), w=2ax+fy+ez. For a fixed y,z, both signs
   of w modulo 2a are available by negating y,z together. Store the
   least possible Q for each pair. Other values add (w^2-s^2)/(4a)
   for w>=0 with folded residue s. */
static void check(Form q) {
    clock_t start=clock();
    printf("%s limit=%lld",q.id,q.limit);
    Int prefix=q.limit<PREFIX ? q.limit : PREFIX;
    Word brute[PREFIX/64+1] = {0};
    direct(q,prefix,brute);
    Word *second=q.test==RAMANUJAN ? ramanujan(q.limit) : NULL;

    Int words=q.limit/64+1, a=q.a, bound=4*a*q.limit;
    Word *excluded=zeros(words,sizeof(Word));
    sieve(q,excluded);
    fflush(stdout);
    Word **base=zeros(a+1,sizeof(Word *));
    for (int s=0; s<=a; s++) {
        Word *buf=zeros(words+1,sizeof(Word));
        base[s]=buf+1;  /* zero word at index -1 for shifted reads */
    }
    Int B=4*a*q.b-q.f*q.f, C=4*a*q.c-q.e*q.e, D=4*a*q.d-2*q.f*q.e;
    Int H=4*B*C-D*D;
    Int Y=radius(4*C*bound,H), Z=radius(4*B*bound,H);
    for (Int y=0; y<=Y; y++)
        for (Int z=-Z; z<=Z; z++) {
            Int R=B*y*y+C*z*z+D*y*z;
            if (R>bound) continue;
            Int s=fold(q.f*y+q.e*z,a);
            Int n=(R+s*s)/(4*a);
            if (n<=q.limit) mark(base[s],n);
        }

    Int W=radius(bound,1);
    Shift *shift=zeros(W+1,sizeof(Shift));
    for (Int w=0; w<=W; w++) {
        Int s=fold(w,a);
        shift[w]=(Shift){base[s],(w*w-s*s)/(4*a)};
    }

    Int count=0, misses=0;
    const int *expected=q.misses;
    for (Int i=0; i<words; i++) {
        Word valid=UINT64_MAX;
        if (i==words-1) valid >>= 63-q.limit%64;
        Word eligible=valid & ~excluded[i];
        count+=__builtin_popcountll(eligible);
        Word left=second || 64*i<=prefix ? valid : eligible;
        for (Int w=0; w<=W && left; w++) {
            Int delta=shift[w].delta;
            Int j=i-delta/64;
            if (j<0) break;  /* delta is nondecreasing */
            int b=delta%64;
            const Word *src=shift[w].bits+j;
            Word hits=src[0]<<b;
            if (b) hits |= src[-1]>>(64-b);
            left &= ~hits;
        }
        if (second && (valid & ~left)!=second[i]) fail("Two-square sieve disagrees");
        if (64*i<=prefix) {
            Word mask=UINT64_MAX;
            if (i==prefix/64) mask >>= 63-prefix%64;
            if ((~left ^ brute[i]) & mask) fail("Direct enumeration disagrees");
        }
        left &= eligible;
        while (left) {
            Int n=64*i+__builtin_ctzll(left);
            if (q.test==PARTITION) n=(n-35)/24;
            printf("%s%lld",misses ? "," : " exceptions=",n);
            if (!*expected || n!=*expected++) fail("Unexpected exception list");
            misses++;
            left &= left-1;
        }
    }
    if (*expected && (q.test==PARTITION ? 24*(*expected)+35 : *expected)<=q.limit)
        fail("Expected exception absent");
    if (second) printf(" two-square=%lld",q.limit);
    printf(" tested=%lld misses=%lld direct=%lld OK cpu=%.3fs\n",
           count,misses,prefix,(double)(clock()-start)/CLOCKS_PER_SEC);
    fflush(stdout);
    free(shift);
    free(second);
    for (int s=0; s<=a; s++) free(base[s]-1);
    free(base);
    free(excluded);
}

int main(int argc, char **argv) {
    if (argc>3) fail("Usage: ./check [ID [inclusive_limit]]");
    int ran=0;
    for (size_t i=0; i<sizeof forms/sizeof forms[0]; i++) {
        Form q=forms[i];
        if (argc>=2 && strcmp(argv[1],q.id)) continue;
        if (argc==3) {
            char *end;
            q.limit=strtoll(argv[2],&end,10);
            if (*end || q.limit<1 || q.limit>10000000000LL)
                fail("Limit must be an integer in [1,10000000000]");
        }
        check(q);
        ran++;
    }
    if (!ran) fail("Unknown form ID");
    return 0;
}
