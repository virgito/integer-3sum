# Faster Integer 3SUM via Correlated Encodings

Compile [Integer-3SUM.tex](Integer-3SUM.tex) as the root document. It includes all sections, the worked example in [example.tex](example.tex), the bibliography and the four TikZ sources in [figures](figures). In a LaTeX editor choose pdfLaTeX. The document needs no shell escape, private macros, bibliography program or external fonts.

With a standard full TeX Live installation, the following command runs three passes in a temporary directory, checks for unresolved references and overfull boxes, and writes `Integer-3SUM.pdf` here.

~~~sh
sh build.sh
~~~

## Main text

The numerical checks are separate from typesetting. Run them with Python 3.10 or later, using only the standard library.

~~~sh
sh replay.sh
~~~

This reruns the assertions in the three checkers and checks the output against [replay.txt](certificate/replay.txt). To inspect output directly without text comparison use `sh certificate/replay.sh`. The asserted comparisons are rational. Values printed for orientation can vary in the last decimal on a different Python or math library.

- [model.py](certificate/model.py) loads rational inputs, constructs the affine frames and computes directed logarithms.
- [check_sites.py](certificate/check_sites.py) evaluates the final laws, row pattern probabilities, donor tests and simultaneous local inequalities in Sections 6–8.
- [check_moments.py](certificate/check_moments.py) verifies both ends of each interval of directions, the exceptional count and the auxiliary charges.
- [check_geometry.py](certificate/check_geometry.py) accumulates the geometric costs and compares them with the separate calculation in [verify_price.py](certificate/verify_price.py). Both use the nine rows in [prices.json](certificate/prices.json).

The checks concern the numerical inequalities in the manuscript. The proofs of the reductions, combinatorial estimates, geometric comparison and implementation are mathematical arguments. No execution of the algorithm at its asymptotic block sizes is claimed.

## Additional tests included with the revision

From the same source directory run

~~~sh
sh checks/replay.sh > run.txt
cmp run.txt checks/replay.txt
~~~

The script uses the standard library. It turns on assertions and fixes the hash seed. The archived output uses Python 3.12.16. Later versions may format numbers differently.

- [check_reduction.py](checks/check_reduction.py) checks signed weights, repeated positions, carries, projected errors and singleton updates in a small field.
- [check_flag.py](checks/check_flag.py) checks each exact average and the simultaneous nonzero-mass bounds along a chain of hyperplanes over the field of three elements.
- [check_join.py](checks/check_join.py) compares the scalar contractions with enumeration, then checks the suffix counts and correction at every cell of a small model.
- [walkthrough.py](checks/walkthrough.py) verifies Figure 3 and equation (8) modulo 11, including every nine-bit word in the example's decoder.
- [log_boundary.py](checks/log_boundary.py) exhibits a change to the first binary digit under downward rounding and checks the enclosure from Section 11.1.
- [check_counts.py](checks/check_counts.py) independently recomputes the estimates and Table 4 to 60 decimal digits using nearest rounding. Its sensitivity comparisons intentionally include negative margins. Use the directed certificate for strict inequalities.
- [check_prices.py](checks/check_prices.py) reads only the laws and geometric witnesses. It checks the comparison at the start of Section 9 and encloses all nine prices in Table 5 using two-sided rational intervals.

## Appendix A

The improved bound is in [appendix.tex](appendix.tex). Its numerical inputs and programs are isolated in [appendix](appendix/). Run the following commands from the source root with Python 3.11 or later. They use only the standard library.

~~~sh
sh appendix/replay.sh > appendix-run.txt
cmp appendix-run.txt appendix/replay.txt
python3 -B appendix/crosscheck.py
~~~

The replay loads the three rational data files in [retuned](appendix/retuned/). The first calculation checks the site laws, correction lists, geometric transfers and widths. The separate [trajectory calculation](appendix/independent/trajectory.py) uses its own arithmetic enclosures. The final PASS line is for that second calculation. The byte comparison also checks the printed results against the archived run.

The additional [decimal calculation](appendix/crosscheck.py) builds the affine group from generators and sums the source probabilities over individual bit patterns. It checks seven margins, the 66 geometric cases including the direct estimate, and the final exponent against the appendix and the replay transcript. Its 70-digit calculations are a diagnostic. Use the directed bounds in the two replay calculations for rigorous numerical inequalities.

The appendix and both weighted counting results are outside the [Lean proof of Corollary 1.2](https://github.com/virgito/integer-3sum-lean/tree/b282abf24c74acf3c61757fe8c5e0ee2961b4ffb).
