# Verification record

## Build

From the root of a fresh copy run

```sh
make all
```

Use GNU Make, GCC with C11 support and CPython 3.10 or later. Run Python with assertions enabled (no `-O` or `-OO`, `PYTHONOPTIMIZE` unset). The reference timings are for x86-64 Linux with GCC 16.2.1 and CPython 3.14.10. Allow 2 GiB and one core. Python loads two local shared libraries with `ctypes`. To build without running the tests, use

```sh
make check libtheta.so libtraces.so
```

The Makefile compiles each C source with `-O3 -std=c11 -Wall -Wextra -Wpedantic` and links with `-lm`. The libraries also use `-fPIC -shared`. `make all` builds all three files automatically.

## Computation

The five blocks below show the output of `make -s all` in target order. The displayed decimals are rounded. Comparisons use the precision and margins in §10.1 of the paper. In the first table compare `upper` with `required` in each row. Only (1250, 10000) is used for the proof. The entries are for log R, twice the quantity bounded by `prime.upper`.

The first line of `make primes` gives independent Jensen lower sums for $2u\int_0^\infty (x^4+Ax^2+B)^{-1/2}\,dx$ with $(u,A,B)=(1,20,500),(2,-91,6272)$. We split at 1, invert the variable on the second part and use 2,000 equal intervals on each part. The proof uses the finite reference quotients below.

```text
Period lower bounds 0.7191539534201 1.0019755657698
x=1250 y=10000 B=0.139377473188 slope(log R)=0.241156016682
Original non-prime terms for Q=D^2: 0.147695002473 + 0.141579866061 log(Q/(4 pi^2))
All following sums and logarithms use R = |L_E(1)| / L(1,chi)^2.
Case        S(600,2100)   old upper     S(1250,10000) upper         required
Ramanujan   2.8533895367  8.4002922876  3.3858963557  7.8990157918  8.2917244422
Kap 7 copr. 3.0720676794  9.0551624355  3.6131999411  8.4978069671  9.2153324017
Kap 7|n     3.2609067967  8.3701405562  3.7955008292  7.9462351799  7.9625694332
```

`make periods` uses η(2τ)²η(10τ)² from Ono–Soundararajan (6) and η(τ)η(2τ)η(7τ)η(14τ) from Reinke, p. 46. The first eight rows have base level 20 and the remaining eighteen have level 14. Here `t` is the squarefree reference m₀, `a` the normalised theta difference, `d` the absolute discriminant and `Q` the twist conductor. Divide the last two columns by 10¹⁰ to get a closed interval for P₀.

```text
    t    a      d         Q     lower*1e10  upper*1e10
    1    1     40      1600   7191541804   7191541805
    3   -1    120     14400   7191541804   7191541805
    7   -1    280     78400   7191541804   7191541805
   13    2    520    270400   7191541804   7191541805
   19    2    760    577600   7191541804   7191541805
   21   -2    840    705600   7191541804   7191541805
   31   -2   1240   1537600   7191541804   7191541805
   33   -2   1320   1742400   7191541804   7191541805
    3   -2     84      7056  10019771957  10019771958
   11    2    308     94864  10019771957  10019771958
   15    2    420    176400  10019771957  10019771958
  159   -8   4452  19820304  10019771957  10019771958
    2    1     56      3136  10019771957  10019771958
    6   -2    168     28224  10019771957  10019771958
   10    4    280     78400  10019771957  10019771958
   22   -4    616    379456  10019771957  10019771958
   30    2    840    705600  10019771957  10019771958
   34    2    952    906304  10019771957  10019771958
  282    8   7896  62346816  10019771957  10019771958
  318    4   8904  79281216  10019771957  10019771958
    7    1      4       112  10019771957  10019771958
  987    4    564   2226672  10019771957  10019771958
   14   -1      8       448  10019771957  10019771958
  154   -2     88     54208  10019771957  10019771958
  210    2    120    100800  10019771957  10019771958
 1974    4   1128   8906688  10019771957  10019771958
```

`make bounds` computes theta coefficients and uses elliptic curve traces to bound central values. The first two lines give the A and C checks. In the table `cls` counts local classes and `ref` counts nonzero component comparisons. For each class we sum the terms of (5.3). The maximum with a 10⁻¹² allowance must be strictly below the printed ceiling, which must be below 1. The last column gives one maximising reference pair (t,m₀). Ties may give different pairs.

After building, run `python3 -B bounds.py -v` for the 26 calibrations and the nonzero component comparisons. Calibration lines give the base conductor, m₀, a, D, Q and the lower estimate for P₀. Component lines give the row, t, m₀, G, Cᵢ, base conductor, D, Q, the lower estimate for the central value and the term in (5.3). Here D is signed. Run `python3 -B theta.py` for the class counts, nonzero counts and largest reference indices for B.

```text
Level 20: 8 calibrations > 0.7191
Level 14: 18 calibrations > 1.00197
  row      limit  cls  ref  max ratio    (t,m)
  224    6700000   28    8 0.578839791 (1, 55)
  240    6700000   96   36 0.535526881 (1, 159)
  297  270000000   96   21 0.259264910 (1, 73)
  405      11000   96   32 0.823278036 (1, 53)
  720   22000000   96   36 0.445676780 (1, 669)
 1125  380000000   96   16 0.403353074 (1, 61)
 1620  850000000   96   28 0.229534643 (2, 38)
 3375  830000000   96    7 0.236021509 (1, 122)
 8232     720000   63   12 0.729712306 (1, 321)
10125      94000   96    8 0.842439569 (1, 29)
24696    2400000   63   12 0.606101229 (1, 219)
 2160    6700000   96   36 0.599234434 (3, 223)
 2592   24000000   28   10 0.591640904 (1, 41)
 4536  700000000  112   60 0.367447150 (1, 137)
   R1     630654    8    8 0.639903864 (1, 13)
   R2     420000    8    8 0.554945732 (1, 13)
   HJ   21992387    1    1 0.711658525 (1, 11)
   BC   50752966   24   24 0.487496499 (1, 194)
```

The table gives the inputs to `values.py` when $v_p(N_E)=2v_p(d)>0$. Its columns are the base isogeny class, a representative discriminant $D_*$, a minimal model of the twist, its global conductor $Q_*$ and its trace at the prime dividing $D_*$. Tate’s algorithm gives these data. Use the exponent of $p$ in $Q_*$ and multiply the trace by the unramified sign of $D/D_*$ at $p$.

~~~
48a   -4  [0,-1,0,-4,4]      24   0
99b   -3  [1,1,0,-6,-9]      33  -1
225b  -3  [0,0,1,0,-4219]   225   0
225b   5  [0,0,1,0,1]       225   0
225c  -3  [1,0,1,-1,23]      75   1
225c   5  [1,-1,0,0,-5]      45  -1
1176h -7  [0,-1,0,12,36]   1176   0
288e  -3  [0,0,0,3,0]       288   0
504d  -3  [0,0,0,-6,9]      504   0
~~~

`make representations` checks equality of the computed and predicted exception sets. In `p=...` the two halves give the minimum valuations of even and odd parity. The unit classes are 1, 3, 5, 7 modulo 8 at 2, and square then nonsquare at odd primes. A dash indicates an impossible class. Thus `2=4040-151` for 224 means (4,0,4,0) and (impossible,1,5,1). The direct check compares every bit from 0 through `direct`, inclusive, where `direct` is the smaller of the limit and 100 000. The two-square check covers all of OS.

```text
OS limit=30000000 exceptions=3,7,21,31,33,43,67,79,87,133,217,219,223,253,307,391,679,2719 two-square=30000000 tested=27499998 misses=18 direct=100000 OK cpu=10.430s
224 limit=6700000 2=4040-151 7=0011 tested=3524476 misses=0 direct=100000 OK cpu=0.068s
240 limit=6700000 2=00005555 3=00-1 5=0011 tested=4030461 misses=0 direct=100000 OK cpu=0.082s
297 limit=270000000 2=00001111 3=02-1 11=0011 tested=146249998 misses=0 direct=100000 OK cpu=1.971s
405 limit=11000 2=00001111 3=-031 5=0011 tested=5652 misses=0 direct=11000 OK cpu=0.001s
720 limit=22000000 2=00005555 3=-011 5=0011 tested=9453118 misses=0 direct=100000 OK cpu=0.143s
1125 limit=380000000 2=00001111 3=0033 5=02-1 tested=152703705 misses=0 direct=100000 OK cpu=1.907s
1620 limit=850000000 2=00003333 3=-031 5=0011 tested=327604160 misses=0 direct=100000 OK cpu=6.663s
3375 limit=830000000 2=00001111 3=20-1 5=2031 tested=233783331 misses=0 direct=100000 OK cpu=5.338s
8232 limit=720000 2=00003-33 3=00-1 7=20-1 tested=233759 misses=0 direct=100000 OK cpu=0.012s
10125 limit=94000 2=00001111 3=2033 5=02-1 tested=21582 misses=0 direct=94000 OK cpu=0.007s
24696 limit=2400000 2=0000-333 3=-011 7=021- tested=556602 misses=0 direct=100000 OK cpu=0.029s
2160 limit=6700000 2=00005555 3=20-1 5=0011 tested=2495043 misses=0 direct=100000 OK cpu=0.035s
2592 limit=24000000 2=0000555- 3=2033 tested=7277779 misses=0 direct=100000 OK cpu=0.121s
4536 limit=700000000 2=0000-333 3=2033 7=0011 tested=226851837 misses=0 direct=100000 OK cpu=7.905s
K1 limit=200000000 exceptions=3,6,14,19,22,31,51,55,66,94,139,142,154,159,166,214,235,283,322,406,439,534,559,595,651,670,714,874,946,1435,1726,2086,2131,2170,2310,2419,2506,3262,3346,3559,4759,4879,6034,6643,8554,9814,10591,13699,13846,20734,24514,50155,73906 tested=183673471 misses=53 direct=100000 OK cpu=1.566s
K2 limit=200000000 exceptions=7,10,79,259,1771 tested=183673471 misses=5 direct=100000 OK cpu=1.657s
R1 limit=630654 tested=315327 misses=0 direct=100000 OK cpu=0.068s
R2 limit=420000 tested=210000 misses=0 direct=100000 OK cpu=0.054s
HJ limit=21992387 exceptions=2,12,13,73 tested=916349 misses=4 direct=100000 OK cpu=0.087s
BC limit=50752966 tested=40602373 misses=0 direct=100000 OK cpu=0.207s
```

`make lifts` checks the two Hecke matrices for 2160 at 7 and 11. For each row it compares the Shimura lift at the squarefree index u, divided by C(u), with the displayed sum through the weight-two bound `b2`. Here `N` is the base conductor and `r:c` means c times the curve newform at rτ. The projected cusp coefficients are C(1) = 8/3 for OS and C(2) = 4/3 for K1. The period calculations use a(1) = 1 and a₇(2) = 1, respectively. See §5 of the paper and Purkait, Theorem 2 and Propositions 3.1–3.2.

```text
  row    N  u  C(u)   b2  r:coefficient
  224   32  3     1  128  1:1 7:7
  240   48  1     1  192  1:1 5:5
  297   99  1     1   72  1:1
  405   27  2   2/3  108  1:1 5:5
  720   48  3     1  192  1:1 5:5
 1125  225  1   4/3  180  1:1
 1620   27  5  -4/3  432  1:1 2:1 4:2 5:-5/2 10:-5/2 20:-5
 3375  225  2     1  180  1:1
 8232 1176  5     1  896  1:1
10125  225 11  -2/3  180  1:1 2:2
24696 1176 15     1  896  1:1
 2160   48  5    -1  576  1:1 3:1
 2592   32  5   2/3  192  1:1 3:3 9:6
 2592  288  5  -2/3  192  1:1
 4536   56  5   1/3  384  1:1 3:3 9:6
 4536  504  5   2/3  384  1:1
   OS   20  1   8/3    6  1:1
   K1   14  2   4/3    4  1:1
   R1   38  3  -4/5   20  1:1
   R2   62  1    -1   32  1:1
   HJ   24  3   3/2   16  1:1
   BC   55  3     2   36  1:1
```

## Reproduction

A successful run exits with status zero. Allow a few minutes on one core. The reference representation checks took about 38 CPU seconds and the central-value and theta calculations about 20 more. Timings vary. Run `make clean` to remove the executable and both shared libraries.

On Linux, run the following command in the repository root. The expected source digest appears below it.

```sh
sha256sum Makefile bounds.py calibrate.py check.c lifts.py prime.py theta.c theta.py traces.c values.py | sha256sum
```

```text
dc2c9d45a37320a590503646d7d63b1a037680d641cb979439e74a37b0c6b89c  -
```
