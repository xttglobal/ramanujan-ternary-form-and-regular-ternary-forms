# Ramanujan's ternary quadratic form and the last fourteen candidates on the Jagy–Kaplansky–Schiemann list

This repository accompanies Julius Chandler's paper of the same title ([doi:10.5281/zenodo.25444944](https://doi.org/10.5281/zenodo.25444944)). See [citation details](CITATION.cff). The paper determines the exceptions to Ramanujan's form and proves regularity for the last fourteen candidates on the Jagy–Kaplansky–Schiemann list. It uses the zero theorems of Alpöge and Anthropic's Claude for primitive odd quadratic Dirichlet characters and of OpenAI for elliptic curves over the rationals. The programs check the theta and lift identities, recompute the bounds and test the finite ranges. Sections 2–10 explain how these calculations prove the results.

## Results

The variables in each form are integers. A non-negative integer is *eligible* if the form represents it modulo every positive integer. An *eligible exception* is an eligible integer that has no integral representation. A form is *regular* if it has no eligible exceptions.

* **A.** For x² + y² + 10z² (OS), the ineligible non-negative integers are 4ᵃ(16b + 6) for non-negative integers a and b. The eligible exceptions are 3, 7, 21, 31, 33, 43, 67, 79, 87, 133, 217, 219, 223, 253, 307, 391, 679, 2719. See Ono–Soundararajan, Thm. 3, Chandee §4 and paper §4.
* **B.** The fourteen forms in Table 1 of the paper, with [coefficient tuples](theta.py) in the order x², y², z², yz, xz, xy, are regular. Jagy, Kaplansky and Schiemann announced an exhaustive list of distinct primitive classes and reported proofs for 891. Accepting these results, Oh’s eight cases and the fourteen here give 913 primitive regular positive definite integral ternary classes up to integral equivalence. See Jagy–Kaplansky–Schiemann, Tables 1–2 and Added in proof, Oh §3, Lemke Oliver, conditional Thm. 1.1 and Tables 2.1–2.2, paper §5.
* **C.** For K1 = x² + y² + 7z² and K2 = x² + 2y² + 2yz + 4z² the ineligible non-negative integers are 7^(2a+1)(7b+c) with non-negative integers a,b and c in {3,5,6}. The eligible exceptions are 49ᵃ times a member of the respective list, for each non-negative integer a. See Reinke, Thm. 6, Chandee §4 and paper §6.
  * **K1** base values are 3, 6, 14, 19, 22, 31, 51, 55, 66, 94, 139, 142, 154, 159, 166, 214, 235, 283, 322, 406, 439, 534, 559, 595, 651, 670, 714, 874, 946, 1435, 1726, 2086, 2131, 2170, 2310, 2419, 2506, 3262, 3346, 3559, 4759, 4879, 6034, 6643, 8554, 9814, 10591, 13699, 13846, 20734, 24514, 50155, 73906.
  * **K2** base values are 7, 10, 79, 259, 1771.
* **D.** Both x² + 2y² + 5z² + xz (R1) and x² + 3y² + 6z² + xy + 2yz (R2) represent every positive odd integer. Rouse's 451-theorem also requires the third form of his Conjecture 1, which this paper does not treat. See Rouse, Conj. 1 and Thm. 7, first two forms, paper §7.
* **E.** For n > 0 a self-conjugate 6-core partition exists exactly when n is outside {2,12,13,73}. HJ tests whether 3x² + 32(y² + yz + z²) represents N = 24n + 35. The test includes n = 0, corresponding to the empty partition. See the Hanusa–Nath conjecture, Hanson–Jameson, Thm. 2 (identity), Thm. 3 and Cor. 4 (conditional results), paper §8.
* **F.** The form x² + 2y² + yz + 7z² (BC) represents every positive integer coprime to 5. See Bordignon–Cherubini, Thms. 1.8–1.9, Tables 1 and 4, case Q5b, paper §9.

## Reproduction

From the repository root on 64-bit Linux, run

```sh
make all
```

Use GNU Make, GCC with C11 support, CPython 3.10 or later with assertions enabled and 2 GiB of available memory. Leave `PYTHONOPTIMIZE` unset. The build uses the Python standard library and compiles the C code locally. Allow a few minutes on one core. Each target also runs separately.

| Command | Test |
| --- | --- |
| `make primes` | Compute both prime-power sums and check that each new upper bound is below the lower bound a miss would require. |
| `make periods` | Enclose the 26 reference quotients for A and C using eta products and integer arithmetic. |
| `make bounds` | Check the same lower bounds by point counting. Verify the theta identities and vanishing tests for B. Bound the sum of absolute cusp contributions divided by the genus coefficient in each class for B and D–F and check the printed ceilings. |
| `make representations` | Compare computed and predicted exception sets. Cross-check an initial interval by direct enumeration and the entire OS range by sums of two squares. |
| `make lifts` | Verify the good Hecke systems for A–F by 22 Shimura lift identities, including oldforms. |

After `make all`, `./check 224` repeats the representation test for 224. Run `python3 -B bounds.py -v 224` for its nonzero component comparisons. Use `K1` or `K2` with `./check` and `K` for their common reference calculation with `bounds.py`. An unknown row causes either command to fail. [VERIFY.md](VERIFY.md) gives sample output and the source digest.

## Representation tests

Limits are inclusive. Tested counts the required positive inputs for each row. K1 and K2 omit ineligible integers and multiples of 49. For HJ the limit is on N, the count covers 0 ≤ n ≤ 916348 and the four exceptions are values of n. Times are CPU seconds from one run.

| ID | Limit | Tested | Exceptions | CPU seconds |
| --- | ---: | ---: | ---: | ---: |
| OS | 30000000 | 27499998 | 18 | 10.430 |
| 224 | 6700000 | 3524476 | 0 | 0.068 |
| 240 | 6700000 | 4030461 | 0 | 0.082 |
| 297 | 270000000 | 146249998 | 0 | 1.971 |
| 405 | 11000 | 5652 | 0 | 0.001 |
| 720 | 22000000 | 9453118 | 0 | 0.143 |
| 1125 | 380000000 | 152703705 | 0 | 1.907 |
| 1620 | 850000000 | 327604160 | 0 | 6.663 |
| 3375 | 830000000 | 233783331 | 0 | 5.338 |
| 8232 | 720000 | 233759 | 0 | 0.012 |
| 10125 | 94000 | 21582 | 0 | 0.007 |
| 24696 | 2400000 | 556602 | 0 | 0.029 |
| 2160 | 6700000 | 2495043 | 0 | 0.035 |
| 2592 | 24000000 | 7277779 | 0 | 0.121 |
| 4536 | 700000000 | 226851837 | 0 | 7.905 |
| K1 | 200000000 | 183673471 | 53 | 1.566 |
| K2 | 200000000 | 183673471 | 5 | 1.657 |
| R1 | 630654 | 315327 | 0 | 0.068 |
| R2 | 420000 | 210000 | 0 | 0.054 |
| HJ | 21992387 | 916349 | 4 | 0.087 |
| BC | 50752966 | 40602373 | 0 | 0.207 |

## Credits

The source notes under A–F refer to the bibliography of the paper. The code uses Cremona’s models and tabulated local data derived by Tate’s algorithm. The paper gives the Waldspurger comparison and specifies the two zero theorems used.

Copyright © 2026 XTT. Licensed under [Apache 2.0](LICENSE).
