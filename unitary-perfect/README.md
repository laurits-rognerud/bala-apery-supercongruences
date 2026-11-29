# How large would a sixth unitary perfect number have to be?

For an integer \(N\), a divisor \(d\) is unitary if \(d\) and \(N/d\) are coprime. The number \(N\) is unitary perfect if its unitary divisors sum to \(2N\). Erdős #1052 asks whether only finitely many such integers exist. The five known examples are 6, 60, 90, 87,360 and 146,361,946,186,458,562,560,000.

## Results

**Any sixth unitary perfect number exceeds \(10^{75}\) and has at least 12 distinct odd prime factors.** These are two exhaustive computations with different search spaces. The first checks every integer up to the size bound through its possible factorizations. The second classifies all numbers with at most eleven odd prime factors, allowing them to be arbitrarily large. The fifth known example is the unique one with exactly eleven. The four smaller examples have at most four.

**A unitary perfect number indivisible by 3 must have at least 4,101 odd primes occurring to exponent one, at least 4,102 distinct odd prime factors in total, and exceed \(10^{19451}\).** An independent certificate gives 4,002 odd prime factors of any exponent and \(N>10^{18904}\).

There is a fourth, separate cutoff. Exactly the five known examples have every maximal prime-power component at most \(10^{18}\). A component is the full power \(p^e\) of one prime in the factorization. This guarantees an independent check on the complete-integer result through \(10^{36}\) and covers some much larger integers as well.

Wall proved the lower bound of nine odd prime factors for a sixth example. On 29 November, Denyven and proxical separately reported exclusion of exactly ten total primes, or nine odd primes, on Left to Solve. The count verifier independently recovers that exclusion and also rules out eleven total primes and finds just the known fifth at twelve total primes. For the 3-free case, OEIS credits Frei with 144 odd prime factors and \(10^{440}\). A Left to Solve Lean proof by mfmiami gives at least 2,000 odd primes occurring to exponent one and \(N>10^{7894}\). We count both all odd prime divisors and the subset occurring to exponent one. A July 2026 working report checked a component cutoff of \(10^7\). These comparisons concern the sources listed at the end. All the computations here leave global finiteness open.

## Classifying every number with up to eleven distinct odd prime factors

If the components of \(N\) are \(q\), its unitary divisors are exactly their subset products. Thus the unitary divisor-sum ratio is the product of \(1+1/q\). The ratio equals 2 for a unitary perfect number.

Sort the components in increasing order and suppose some have been chosen. Let \(A/B>1\) be the residual ratio that the remaining components must supply, expressed in lowest terms. Let \(k\) be their count. If at least two remain, the smallest remaining value \(y\) satisfies \(y>B/(A-B)\): its factor \(1+1/y\) is strictly smaller than the full remaining product.

Every factor of each already-chosen \(q+1\) requires that prime to occur in \(2N\) to at least its accumulated multiplicity. For an unchosen odd base \(p\), let \(e\) be this required multiplicity. If all remaining components are at least \(L\), this base needs the smallest power \(p^j\ge L\) with \(j\ge e\), or a larger one. For the even base 2, subtract the single factor of 2 already supplied by the 2 in \(2N\), and include at least one additional factor of 2 for each odd component still to be chosen. If too many bases are forced for the number of available slots, the branch is impossible.

Use these per-base lower bounds for the forced slots and \(L\) for the other slots. The product of the resulting \(1+1/q\) values bounds the remaining ratio from above. This bound decreases as \(L\) increases and tends to 1. Doubling and binary search therefore give a finite upper bound on the next component, even though no size ceiling is assumed for \(N\).

When all slots are forced, enumerate powers of the forced bases. When only one slot is unforced, a next component \(q\) with a new base fills that slot. In that case every prime factor of \(q+1\) must belong to the already chosen or forced set, since \(q\) and \(q+1\) are coprime. Enumerating products of those primes, and subtracting one, covers all such choices. With more unforced slots, enumerate the full interval.

For the last two components \(y<z\), put \(D=A-B\). Direct expansion gives
\[
 (1+1/y)(1+1/z)=A/B
 \quad\Longleftrightarrow\quad
 (Dy-B)(Dz-B)=AB.
\]
Enumerate the positive divisors of \(AB\) through its square root for the first factor, and check integrality, ordering and the distinct-prime-power conditions. The prime support of \(AB\) is known from the partial factorization and its successors. The code verifies that the residual after removing these primes is 1. At every hit it checks the original product identity again.

For one through ten odd primes, the first Python verifier uses a sieve followed by exact trial division. For eleven, a second verifier speeds up the same enumeration. The remaining factors \(q+1\) can use a chosen odd base \(s\) only up to its remaining capacity, so a candidate exceeding that capacity is impossible. If \(q\) uses a freely available slot, it cannot introduce more new successor bases than there are free slots left. The second verifier applies both restrictions also to the first eight eligible powers of each mandatory base before computing the ratio bound. Every higher power remains available.

An integer sieve counts distinct successor prime divisors for batches of candidate components. Beyond the sieve limit the count verifier scans the interval directly. Every factorization beyond the sieve is checked by multiplication and recursive Lucas primality certificates. The ten-odd-prime case independently returned no solutions in both implementations. At eleven odd primes the second checker visited 4,671,779 nodes, used 1,843 final-pair searches, and recovered only the full factorization of the fifth example. Neither verifier has a size cutoff or a skip rule.

## Exhaustiveness of the seed-based searches

Each unitary divisor is a product of a subset of the components. Therefore \(N\) is unitary perfect exactly when
\[
\prod_q(q+1)=2\prod_q q,
\]
where \(q\) runs over the components. An odd \(N>1\) could have at most one component because each contributes a factor of 2 on the left. One component cannot satisfy the identity. The integer 1 also fails. Consequently \(N\) has an even component \(2^a\), where \(a\) is positive.

Fix \(a\). Every odd prime dividing \(2^a+1\) must divide \(N\). For each required odd prime \(p\), branch over the exponents \(e\) for which \(p^e\) is within the cutoff. Each choice requires every odd prime dividing \(p^e+1\) to occur in \(N\). At every odd prime, the exponent in \(N\) must equal the sum of its exponents in all \(q+1\). The exponents of 2 in the odd components' \(q+1\) must sum to \(a+1\).

Following these implications from \(2^a\) reaches all the actual components. Suppose a nonempty set \(T\) of odd components were unreachable. No reachable component plus one contributes to a prime base in \(T\). The valuation equalities would then imply that the product of the components in \(T\) divides the product of the odd parts of \(q+1\) over \(q\in T\). But each such odd part is at most \((q+1)/2<q\). This is impossible. Thus every actual solution appears in the search. At successful leaves, equality at every prime gives the original integer identity.

For the size bound, let \(q\) be the largest component. If \(q\) is even, \(q+1\) divides \(2N\) and is coprime to \(2q\), so \(q+1\) divides \(N/q\). If \(q\) is odd, it divides the product of the remaining factors \(s+1\) in the displayed identity. If there is another odd component, this product is even, hence divisible by \(2q\). In both cases \(N\ge q(q+1)>q^2\). If the only two components are \(2^a\) and an odd \(u\), the identity gives \(u=1+2/(2^a-1)\), so \(N=6\).

## Direct size search

The Python search for \(N\le10^{75}\) adds the total-product constraint to the preceding reachability search. For a partial choice, the product of the chosen components and the cheapest eligible power for each forced base bounds \(N\) from below. For the remaining unforced slots, the smallest possible components simultaneously minimize the eventual product and maximize the divisor-sum ratio. Fixed small-prime valuation capacities can only exclude candidates. If the size budget precludes another slot, or the best possible ratio stays below 2, the branch is discarded. It is safe to use a repeated 997 after exhausting smaller candidates, since all omitted minima are at least 997. The checker tests every terminal solution against the integer identity.

A component \(q\) obeys \(q^2<N\) except possibly in the already-known case \(N=6\), as shown above. This lets the direct checker bound each component by the square root of its total size limit. The search for \(N\le10^{75}\) visits 1,016,582 nodes. Python uses exact integers for all ratio and product tests. SymPy proposes factorizations, which are checked by exact multiplication and recursive Lucas primality certificates. The separate C++ component search below independently gives the same complete-integer classification through \(10^{36}\).

## The computational bound on each branch

The C++ search branches early on whether each of the bases 3, 5 and 7 is present and, if present, its exponent. The absence branch is allowed whenever that prime has not already been forced.

For an odd component \(q\), let \(c(q)\) count the factors of 2 in \(q+1\), and put \(w(q)=\log(1+1/q)\), with \(\log\) the natural logarithm. For any positive number \(t\), the sum of the \(c(q)\) over odd components is \(a+1\), so the odd contribution to the logarithm of the divisor-sum ratio is
\[
 t(a+1)+\sum_q \bigl(w(q)-t\,c(q)\bigr).
\]
At each required base, take the maximum allowed score over its possible exponents. At an optional base also allow a score of zero for absence. A chosen component has only one possible score. These independent maxima, plus \(t(a+1)\) and \(\log(1+2^{-a})\), bound the full logarithm from above. A branch is impossible if the bound falls below \(\log 2\). Six values of \(t\) are used. The smallest exceeds \(1/422\), so primes above 500 contribute no positive optional score.

All bounds are evaluated on integers scaled by \(10^{12}\). An upper bound on \(\log(1+1/q)\) rounds positive terms of the alternating series upward and negative terms toward zero, stopping after 19 terms. A lower bound uses opposite rounding and stops after 20 terms. The two constants bracketing \(\log 2\) follow from the positive series \(2\sum_{j\ge0}3^{-(2j+1)}/(2j+1)\). With a component cutoff of \(10^{18}\), the C++ verifier visits 97,305,390 nodes and finds the five examples. It uses recursive Lucas primality certificates and checks each factorization. A trial-division version independently reproduced the entire factorization-dependent search transcript at \(10^{12}\), with 439,458 nodes. A run of the trial-division implementation at \(10^{16}\) visited 25,591,400 nodes and recovered all five examples.

## Independent bound when 3 does not divide the number

In this case every component must be 1 modulo 3, as otherwise its successor would contribute a factor of 3. In particular \(a\) is even. At an odd prime \(p\) which is 2 modulo 3, only even exponents are possible. Let \(r\) denote the number of odd prime factors. Reduction of the product identity modulo 3 shows \(r\) is even. The 2-adic identity gives \(r\le a+1\), hence \(r\le a\). For each even \(a\le64\), the checker takes the \(a\) largest admissible odd contributions \(1+1/q\) with distinct prime bases. Multiplying them by \(1+2^{-a}\) gives a rational number below 2 in every case. Thus \(a>64\).

Assume \(r\le4000\) and set \(X=150000\). Charge each odd component a baseline of \(\log(1+1/X)\). A component \(q<X\) receives an additional bonus \(\log(1+1/q)-\log(1+1/X)\). For larger components the baseline alone is an upper bound. This step bounds the entire infinite set of possible prime powers by a finite computation.

For selected small primes, branch on whether each occurs to its smallest admissible exponent. If \(s\) occurs to that exponent \(h\), every factor \(q+1\) together can use at most \(h\) copies of \(s\). Forced components first debit this budget. Their successors also impose lower bounds on the exponents of the prime bases they supply, so any option below a required exponent is discarded. Discard options exceeding any remaining budget. Assign each remaining option to the first capped prime it consumes, if there is one. Give every base its best unassigned bonus for free. For a group assigned to \(s\), take the largest positive improvements above these free bonuses, up to its residual budget. That sum bounds the contribution from the group since every selected option in it consumes at least one unit. Allowing the same base to earn incompatible bonuses only raises the upper bound.

The tree has 375 nodes. Forty leaves contradict the valuation equations. On each of the other 148 leaves, the logarithmic upper bound is at most \(0.693120892398\), below the certified lower bound \(0.693147180553\) for \(\log 2\). Hence \(r>4000\), and parity gives \(r\ge4002\). Multiplying \(2^{4002}\) by the 4,002 smallest admissible odd prime-power minima on distinct bases gives \(N>10^{18904}\). The Python verifier uses integer arithmetic and the standard library throughout.

To count only the primes occurring to exponent one, assign the baseline to those components alone. For a repeated component, use its full logarithm as bonus, enumerating powers on bases \(p<X\) up to \(X^2\). Omitted repeated powers on these bases contribute less than \(X/X^2\) in total. For bases \(p\ge X\), the contribution of all repeated powers is at most \(\sum_{n\ge X}n^{-2}\le 1/(X-1)\), by comparison with a telescoping sum. Omitted exponent-one factors have logarithm at most the baseline. The modified tree with a limit of 4,100 exponent-one odd primes has 739 nodes. It reaches 98 valuation contradictions and 272 numerical leaves. Every leaf upper bound is at most \(0.693147091029<0.693147180553\). Thus at least 4,101 such primes occur. Parity gives at least 4,102 odd prime factors in total. Multiplying \(2^{4101}\) by the least 4,101 prime factors allowed to occur to exponent one, the primes congruent to 1 modulo 3, gives \(N>10^{19451}\).

## Sources

- [Erdős Problem a Day working report #1052](https://www.erdosproblemaday.com/report/1052) gives the earlier component search and verifier.
- [C. R. Wall, *The Fifth Unitary Perfect Number*](https://doi.org/10.4153/CMB-1975-021-9), Canadian Mathematical Bulletin 18 (1975), established that the fifth example is next in numerical order.
- [T. Maciejewski, *Bounded-box reductions in the Subbarao-Warren problem*](https://arxiv.org/abs/2605.20475), 2026, studies bounded source kernels and seed classes.
- [C. R. Wall, *New Unitary Perfect Numbers Have at Least Nine Odd Components*](https://www.fq.math.ca/Scanned/26-4/wall.pdf), Fibonacci Quarterly 26 (1988), pp. 312–317.
- [M. V. Subbarao and L. J. Warren, *Unitary Perfect Numbers*](https://doi.org/10.4153/CMB-1966-018-4), Canadian Mathematical Bulletin 9 (1966), pp. 147–153.
- [Denyven, PR 73186](https://github.com/lefttosolve2/open-math-agents/pull/73186) and [proxical, PR 73695](https://github.com/lefttosolve2/open-math-agents/pull/73695) report the ten-total-prime exclusion.
- [mfmiami, formal 3-free bounds](https://github.com/lefttosolve2/open-math-agents/blob/main/reductions/Erdos1052.erdos_1052.R1.H2.R1.H1.R1.H3.R1.H4.R4.lean) proves the lower bounds of 2,000 exponent-one primes and \(10^{7894}\).
- [OEIS A002827](https://oeis.org/A002827) lists the five examples and cites Frei's result for numbers indivisible by 3.

## Reproducing the computations

Run these commands in the directory containing the supplied sources.

~~~sh
python check_factor_counts.py
c++ -O3 -std=c++17 make_sieve.cpp -o make_sieve
./make_sieve 64000000 cache64
python check_eleven.py 10
python check_eleven.py 11
python check_total_size.py 10^75
python check_three4000.py
python check_simple.py 4100
c++ -O3 -std=c++17 box64.cpp -o box64
./box64 1000000000000000000
~~~

The direct size verifier uses SymPy. The accelerated eleven-prime verifier uses NumPy and SymPy. The smaller prime-count and 3-free verifiers use the Python standard library. The C++ program requires a compiler supporting the 128-bit unsigned integer type used for exact modular multiplication.
