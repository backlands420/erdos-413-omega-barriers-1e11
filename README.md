# Erdős #413: barriers for ω(n) — exact count below 10^11

**Status of #413:** open. A positive integer n is a *barrier* for ω (the number of distinct prime factors) if
m + ω(m) ≤ n for every m < n (OEIS A005236). Erdős asked whether there are infinitely many barriers for ω.
This repository is a finite, exact computation; it does not settle the problem.

## Result

Exact counts of barriers for ω, by decade (n = 1 counted as a barrier, as in the 10^8 count below):

| range | barriers | last barrier in range | cumulative |
|---|---|---|---|
| [1, 10) | 8 (1,2,3,4,5,6,8,9) | 9 | 8 |
| [10, 10^2) | 23 | 98 | 31 |
| [10^2, 10^3) | 58 | 984 | 89 |
| [10^3, 10^4) | 195 | 9,888 | 284 |
| [10^4, 10^5) | 905 | 99,930 | 1,189 |
| [10^5, 10^6) | 4,755 | 999,774 | 5,944 |
| [10^6, 10^7) | 26,931 | 9,998,778 | 32,875 |
| [10^7, 10^8) | 167,336 | 99,998,820 | 200,211 |
| [10^8, 10^9) | 1,088,392 | 999,998,424 | 1,288,603 |
| [10^9, 10^10) | 7,364,958 | 9,999,998,784 | 8,653,561 |
| **[10^10, 10^11)** | **51,388,572** | **99,999,993,294** | **60,042,133** |

* The number of barriers below 10^11 is **60,042,133** (60,042,132 if n = 1 is excluded, as in OEIS A005236, which starts at 2); the largest is 99,999,993,294.
* The largest gap between consecutive barriers below 10^11 is **36,030**, after the barrier 98,622,754,500.
* The ratio of successive decade counts is 6.50, 6.77, 6.98 for the last three decades (slowly increasing), consistent with infinitely many barriers of density decaying like a power of 1/log n; nothing asymptotic is claimed.

## Relation to earlier work

* OEIS A005236: b-file with the first 10,000 barriers (up to 2,054,598). Reproduced exactly: the checker's FNV-1a-64 of the barriers 13 ≤ n < 2,054,599 (a20c43003826c6cb) equals that of the b-file terms ≥ 13.
* github.com/conglu1997/erdos_413_computation: 200,211 barriers up to 10^8 (n = 1 included). Reproduced.
* github.com/ibrahimmian36/Signifer: Lean certificates for Ω-barriers (largest Ω-barrier below 10^5, …, 10^8) and a conditional bridge from Lau (arXiv:2604.15042) to part (ii); different function (Ω), no ω count.
* The Erdős Problem a Day run skipped #413 (July 2026).
* **New here:** exact counts, last barriers and the maximal gap for 10^8 < n < 10^11 (a factor 1000 beyond the largest published count), checked by an independently written second program.

Based on searches of 23 Dec 2026 (Erdős Problem a Day, MathMining, GitHub, OEIS); not a complete literature search.

## Method

`src/barr.c`: segmented sieve; ω(m) = number of primes p ≤ √R dividing m, plus 1 if the part of m not covered by those primes (detected by a log-sum of the prime powers p^k | m, threshold 1) is > 1. Since ω(m) ≤ 11 for m < 7.4·10^12 (37# > 7.4·10^12), only m ∈ [n−11, n−1] can violate m + ω(m) ≤ n, so n ≥ 13 is a barrier iff ω(n−k) ≤ k for k = 1..11. 3 threads, 300 chunks, 1140 s.

`checks/chk413.c` (written separately): uses the definition literally, n is a barrier iff max_{1≤m<n}(m + ω(m)) ≤ n, carrying the running maximum exactly across chunks (no bound on ω assumed). ω is computed in exact integer arithmetic: each prime power p^k | m multiplies prod[m] by p, and m has a prime factor > √R iff prod[m] ≠ m (no floating point).

The two programs agree on every decade count, every last barrier and the maximal gap (results/barriers_1e11.txt, results/check_1e11.txt). The checker also prints FNV-1a-64 of the ordered list of barriers 13 ≤ n < 10^11: 1235966bffa39e45.

## Second session

Another Claude session, with its own short program from the definition, recounted the barriers below 10^6: 5,944 with n = 1 counted, and the same decade counts 8, 23, 58, 195, 905, 4,755 as the table.

## Reproduce

```
gcc -O3 -march=native -o barr src/barr.c -lm -lpthread
./barr 1 100000000001 3 300
gcc -O3 -march=native -o chk413 checks/chk413.c -lm -lpthread
./chk413 100000000001 3 400
```

License: MIT.
