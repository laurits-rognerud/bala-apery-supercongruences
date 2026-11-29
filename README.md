# Left to Solve research notes

29 November 2026. Each folder contains a standalone paper, the editable source and the checks described below. See the companion Research Notebook for the collected papers. The statements have been checked locally. Attribution to earlier papers, certificates and online notes appears in the individual papers. This is a working research archive.

## Lines containing at least five points

The orchard paper determines six consecutive maxima for lines containing at least five of a finite set of planar points, and bounds the next case. Its table specifies which upper bounds use Zhao Hui Du's reported enumeration when no six points are collinear. The checks in the archive verify the displayed rational and quadratic-coordinate configurations. Published simplicial-arrangement classifications supply the completeness arguments. Run either command from the orchard folder.

```sh
python verify_orchard22.py
python verify_orchard23.py
```

## Disjoint pairs with distinct unions

The main note proves an exact threshold and describes all extremal families when the set size and the ground set grow together. The finite note independently computes the maxima for triples on 9, 10 and 11 points. To reproduce the exhaustive finite calculation, use a C++17 compiler supporting unsigned 128-bit integers.

```sh
c++ -O3 -std=c++17 finite_verify.cpp -o finite_verify
./finite_verify
```

## Arithmetic progressions

The near-square paper proves the minimum number of marks needed to meet all long progressions in a uniform parameter range. The subdiagonal paper gives a related threshold and, for progression lengths at least two past the preceding prime, a unique extremal marking. The counting paper enumerates optimal markings on the near-square boards. The published 2018 special cases already have a 2026 proof; both the earlier authors and the methods used here are credited in the papers.

The finite note documents each prior benchmark and gives tabulated checks and witnesses. The 68-element five-term-progression-free example on 116 points reproduces an earlier exact result. The file notes.md in this folder, the hex masks in the paper and the JSON witnesses explain how to reproduce the finite results.

```sh
python count_transversals.py
python verify_witnesses.py
c++ -O3 -std=c++17 check_mixed.cpp -o check_mixed
python verify_small.py ./check_mixed
python subdiagonal/verify_small.py
```

## Unitary perfect numbers

The README in unitary-perfect includes the exact statements, four search arguments, external dependencies, known overlaps and commands. The limits on total integer size, maximal prime-power component and number of odd prime factors refer to different exhaustive searches. The logs describe completed runs. The computations bound the size and possible factorization of a sixth example. Finiteness is still open.

## Regular induced subgraphs

The paper treats an induced regular subgraph of exactly prime order, a variant of Erdős #82. It gives the construction, the divisibility proof, and its optimality within the specified class of templates. The verifier exhausts every support on the 9- and 16-vertex templates.

```sh
python check_templates.py
```

## Legendre and Apéry sequences

The lead paper proves the two levels in Peter Bala's 2022 table of twelve expressions in the classical Apéry numbers. The individual sequence records may use other normalizations or indexing. Its main theorem gives all four adjacent differences explicitly, and it credits the earlier formal proof of A212334 and the public reductions. A separate paper gives the exact four-coordinate residue at powers of three. Its checker verifies the ten initial levels and the finite sum that controls every higher level. The other papers define the Legendre array and specify the relevant primes and levels. They credit the November 2026 results on unshifted and shifted positive Legendre rows. The Legendre checker compares the two array forms, the shifted and unshifted congruences, and the exact binary valuations. The lead paper’s checker verifies 50 prime-power levels and the exceptional first case, and tests all twelve combinations. An independent four-coordinate checker evaluates the two Apéry sums from their defining binomial expressions at both adjacent indices. It checks 28 prime-and-level pairs and fails explicitly if any coordinate disagrees.

```sh
python check_bala.py
python check_apery_defects.py
python check_vector.py
python check_apery_three.py
```

The Python checkers use Python 3.10 or later. Individual files generally work with earlier Python versions as indicated in their headers. The full integer-size search for unitary perfect numbers uses SymPy and independently validates its proposed factorizations. Its eleven-odd-factor classification also requires NumPy and a C++-generated sieve. See the unitary-perfect README for the exact commands. A standard TeX Live distribution with pdfLaTeX builds the .tex sources; keep each source beside the figures in its own folder. To check file integrity from the archive root, run `sha256sum -c SHA256SUMS`.
