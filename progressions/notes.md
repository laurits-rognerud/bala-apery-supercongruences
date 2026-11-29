# Erdős #142, finite calculations

Write rₖ(N) for the greatest number of integers one can take from 1 through N while avoiding k distinct, equally spaced numbers. The original research question asks for an asymptotic equivalent as N grows at fixed k. Each result below concerns a finite interval.

## Rechecking the next term after A003004's published table

**r₅(116) = 68.** The 68 numbers in the first entry of `witnesses.json` avoid all 1,624 possible five-term progressions in the interval. For the matching upper bound, deleting 116 from any candidate leaves a subset of [1,115] of size at most 67 by the existing table. Therefore every candidate in [1,116] has size at most 68.

Fausto A. C. Cariboni's table for A003004 ends with the entries (113,67), (114,67), (115,67). Its official OEIS Git LFS object has 686 bytes and SHA-256 `4411f3d82de622fa845981dd773793aa65989f7d5b7b02e94f54a93af451f310`. I retrieved it through the OEIS Git LFS endpoint and matched its digest to the official Git pointer. The upper bound uses this published computation. The explicit 68-element example can be verified independently of any source. On November 28, 2026, dwilfand-sys had already reported this exact value with a Lean witness and the same predecessor input. The example here is a separate computation.

Sources: [OEIS A003004](https://oeis.org/A003004), [the table](https://oeis.org/A003004/b003004.txt), [the official Git LFS pointer](https://github.com/oeis/oeisdata/blob/main/files/A003/b003004.txt), [dwilfand-sys, pull request 81](https://github.com/dwilfand-sys/open-math-agents/pull/81).

## Finite benchmark witnesses

Run `python verify_witnesses.py` next to `witnesses.json`. The checker enumerates every positive start and difference that fits, then repeats the check independently with integer bit shifts. Each witness proves a lower bound. The SpareTokens comparison page, last updated November 28, 2026 at 17:09 UTC, listed 59 for (4,150), 179 for (4,677), 307 for (5,677), and 232 for (6,420). It described them as computational baselines and distinguished them from claims about the literature. The numbers here improve those particular entries. A global priority claim would require a wider review.

Source: [SpareTokens benchmark](https://sparetokens.ai/frontier).

## Exact values from a second method

Deleting t points from [1,N] to hit every k-term progression is equivalent to leaving a k-progression-free set of size N−t. In the notation of Maran, Reddy, Sharma and Tripathi, w₂(k;r) is the first N at which r−1 deletions no longer suffice. The following finite cases test Conjectures 4.1 and 4.2 of their 2018 paper. The November 2026 v1.0.0 release by hrishikeshio and credited contributors already reports the full conjectures, giving Lean proofs in the eventual ranges and certificates or existing results for the smaller cases. These rows are independent replications. [Versioned research release](https://github.com/hrishikeshio/mixed-van-der-waerden-proofs/releases/tag/v1.0.0), [contribution record](https://github.com/hrishikeshio/mixed-van-der-waerden-proofs/blob/v1.0.0/CREDITS.md).

| k | r | w₂(k;r) | rₖ(N−1) = rₖ(N), N = w₂(k;r) |
|---:|---:|---:|---:|
| 11 | 13 | 113 | 100 |
| 13 | 15 | 159 | 144 |
| 15 | 15 | 185 | 170 |
| 17 | 19 | 275 | 256 |
| 21 | 21 | 383 | 362 |

For the rows with k prime, delete k, 2k, …, (k−1)k and the final two positions from [1,N−1]. A progression of length k inside the remaining interval would hit a multiple of k unless its difference were divisible by k. The latter difference is too large to fit. For the other two rows, p=k−2 is prime. Delete p+1, 2p+1, …, p²+1 and the endpoint p(p+1)+2. Every progression whose difference is indivisible by p meets residue 1 modulo p. If its residue-1 point is the unmarked left endpoint 1 or the unmarked point p(p+1)+1 beside the right endpoint, taking p steps toward the interior gives another residue-1 point among the progression. For difference divisible by p, only difference p fits, and the only possible starts are 1 and 2. Both progressions meet a deleted point.

The other direction is exhaustive. Compile `c++ -O3 -std=c++17 check_mixed.cpp -o check_mixed`, then run it with the columns k, N and r−1. For example, `./check_mixed 15 185 14` checks 468,028 nodes. With `python verify_small.py ./check_mixed` the implementation cross-checks both sides of every existence threshold against direct, independent enumeration of every subset for all 2 ≤ k ≤ N ≤ 15.

Here is the search invariant. After placing some deletions in increasing order, fix a positive common difference d and consider one residue class modulo d. If the last deletion in that class is h, the next deletion in the class must occur by h+kd if that deadline lies inside the interval. Before any deletion in a class, h is the last integer in that class at or below zero. The tail of the class after h contains floor((N−h)/(kd)) disjoint complete blocks of k terms. Summing over the residue classes gives a lower bound on the number of remaining deletions that any completion needs. The checker tries every possible next deletion by the earliest deadline. It prunes a branch if any of these lower bounds exceeds the deletion budget, or if a tight bound stays unchanged after one deletion. Step one moreover requires every gap between consecutive deletions, including the end gaps to 0 and N+1, to be at most k. This gives the lower endpoint for the candidate loop. These necessary conditions, together with the full enumeration over candidates, prove impossibility on the displayed intervals.

Once r−1 deletions work at N−1 but fail at N, the largest progression-free set at both arguments has size N−r. This follows by restricting the N-set to the smaller interval and by retaining the previously constructed set at N.

## A discrepancy in Conjecture 4.3 of the 2018 paper

The conjecture gives an upper bound k for each of two increments of w₂. Both upper inequalities, as printed on page 900, fail for every odd prime p. The paper's Corollary 2.6 and Theorem 2.9 give w₂(p;p)=p²−p+1, w₂(p;p+1)=p²−p+2 and w₂(p+1;p+1)=p²+3. At k=p and r=p+1 the first increment is p+1. At k=r=p the second is p+2. For p=3 the three values are 7, 8 and 12. The first lower bound can fail too: the authors' own table gives w₂(6;13)−w₂(5;13)=47−45=2, whereas it predicts at least 4. This is an internal inconsistency in a related conjecture. The exact table above concerns the other two conjectures. No priority claim is made.

Source: [Maran, Reddy, Sharma and Tripathi, Rocky Mountain Journal of Mathematics 48 (2018), 885–904](https://web.iitd.ac.in/~atripath/publications/mixed_van_der_Waerden.pdf).
