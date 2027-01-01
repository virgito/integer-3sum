# Faster Integer 3SUM via Correlated Encodings

Virginia Vassilevska Williams · January 1, 2027

[Read the paper](Integer-3SUM.pdf) · [Download the LaTeX source and checks](Integer-3SUM-source.zip) · [Lean proof of the earlier decision result](https://github.com/virgito/integer-3sum-lean/blob/b282abf24c74acf3c61757fe8c5e0ee2961b4ffb/Submission.lean)

We give a deterministic $O(n^{1.81453948})$ algorithm for integer 3SUM. Given a list of $n$ integers of magnitude at most $n^K$ for a fixed $K$, decide whether three **distinct positions** have sum zero. Repeated values are allowed. The algorithm also solves weighted All-Numbers 3SUM in the same time. For each target in a third list it sums the products of the two input weights over all pairs of positions with that sum. Weights may be signed and polynomially bounded.

## Results and proof status

| Exponent | Distinct-position decision | Weighted All-Numbers 3SUM |
| --- | --- | --- |
| 1.81453948 | Corollary A.1.2, p. 40. Mathematical proof | Theorem A.1.1, p. 40. Mathematical proof |
| 1.814566046703 | Corollary 1.2, p. 2. Mathematical proof and Lean 4 | Theorem 1.1, p. 2. Mathematical proof |

The formal statement is [Race.bound](https://github.com/virgito/integer-3sum-lean/blob/b282abf24c74acf3c61757fe8c5e0ee2961b4ffb/Submission.lean) at the exact exponent `1814566046703/1000000000000`. It covers only the earlier decision bound. The appendix gives a separate mathematical proof for the improved exponent `45363487/25000000`. Neither weighted theorem has been formalized.

For each fixed magnitude exponent the decision algorithm uses one deterministic word-RAM program for all sufficiently large word widths, with a threshold proportional to the bit length of the input size. Section A.15 explains the arithmetic and uniformity. The constants in the asymptotic bounds are very large.

## Reproducing the calculations

Run these commands from [source](source/), or unzip the source archive and run them from the extracted directory. See [BUILD.md](source/BUILD.md) for details. Typesetting uses pdfLaTeX with a full TeX Live installation. The calculations use Python 3.11 or later and its standard library.

```sh
sh build.sh
sh replay.sh
sh checks/replay.sh
sh appendix/replay.sh
python3 -B appendix/crosscheck.py
```

The appendix includes the rational data, two independent numerical checks using directed bounds and a supplementary decimal calculation. Section A.14 gives the inequalities they test. These checks concern the numerical parts of the proofs. Only the separate Lean repository contains the formalization.

OpenAI Codex assisted with the Lean formalization, manuscript preparation and checks. The paper cites the mathematical sources. The Lean repository credits the upstream formalizations.
