# Packing constants and Minkowski measurability on the line

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.07621](https://hexagonmath.org/2612.07621).

Take a set of points on a line. How many of its points can one choose if any two of them have to be at least e apart?
And how long does the set become if every point is thickened by r to both sides? For many sets both numbers follow a
power law when e and r become small.

A. Anderson and S. Damelin conjectured that for a compact set on the line the first number follows a power law exactly
if the second one does [1]. In their words, a set has a packing constant if and only if it is Minkowski measurable. The
paper in this repository, [paper.tex](paper.tex), shows that both directions are false.

## Two examples

Both examples are made like Cantor's set. Start with one interval and give it the number 1. Cut an open piece out of
its middle. The two intervals that are left get the numbers 2 and 3. Go on like this forever. The numbers follow one
rule: if p is the largest power of 2 that is at most j, then interval j leaves the interval j + p at its left end and the
interval j + 2p at its right end.

| Interval | is replaced by |
| :-: | :-: |
| 1 | 2 and 3 |
| 2 | 4 and 6 |
| 3 | 5 and 7 |
| 4 | 8 and 12 |
| 5 | 9 and 13 |

In the first set interval j has the length 1/j^3. Then the number of points that one can choose is exactly

    1 + (the integer part of 1/e^(1/3))

for every e up to 1. But the lengths of the pieces that were cut out are irregular. If one sorts them by length, then the
j-th longest one has the length 0.7716.../j^3 for j = 5, 10, 20, 40, ... and 0.6406.../j^3 for j = 7, 14, 28, 56, ....
By a theorem of M. L. Lapidus and C. Pomerance [2] this means that the thickened set does not follow a power law.

In the second set the piece that is cut out of interval j has the length 1/j^3. Now the thickened set follows a power law.
But the number of points, multiplied by e^(1/3), goes up and down between 1.0632... and 1.1736... forever.

## Why this works

If every piece that is cut out is at least as long as each of the two intervals beside it, then the number of points
only depends on the lengths of the intervals. It is 1 plus the number of all intervals that are at least e long. The
length of the thickened set only depends on the lengths of the pieces that are cut out. These are two different
sequences, and one of them can be regular while the other one is not.

## The other results

- The two examples have the dimension 1/3. For every dimension d between 0 and 1 there are sets of both kinds.
- Anderson and Damelin proved one direction for sets whose gaps are ordered by size from left to right. For these sets
  the other direction is true for all d up to 1/10 and for all d outside a countable set, but not for all d. Which
  dimensions are exceptions depends on the zeros of the function 1/2 + 2^(z-1)/3 + 3^(z-1)/4 + 4^(z-1)/5 + ....
- A second conjecture in [1] is about dividing a sequence of lengths into groups, each of total length at least e. The
  paper proves that this conjecture is true: the largest number of groups follows a power law exactly if the lengths do.
  It also finds the constant.

## Check it

    python3 verify.py

This needs Python 3.8 or later, no other packages and about 20 seconds. The last line has to be CONFIRMED. The program
builds the two sets from the rule above, chooses points from left to right, and compares their number with the
formulas, in whole numbers and fractions. It also tests an example for d = 1/2, a division into groups and, with random
functions, three lemmas of the proof about groups.

    python3 second_check.py

This takes about 10 seconds. It shares no code with the first program. It thickens the two sets, tests the counting rule
on random Cantor sets, and tests the statements for other dimensions. Both programs run on GitHub after every change.

The programs only look at finitely many steps. That the statements are true rests on the proofs, which do not use them.

## Earlier work and open questions

- The conjectures are Conjectures 49 and 50 of [1]. That paper also shows that the first one is true for self-similar
  sets, which follows from work of S. P. Lalley, D. Gatzouras, A. Anderson and A. Reznikov, and S. Kombrink and S. Winter.
- The theorem on sets with ordered gaps is modeled on a theorem of M. L. Lapidus and H. Maier [3] about the sound of
  fractal strings and the zeros of the zeta function.
- A set with a packing constant is also called box-counting measurable. K. Dettmers, R. Giza, R. Morales, J. A. Rock and
  C. Knox [4] treat this property and Minkowski measurability side by side. In their words, the paper shows that neither of
  the two implies the other for dimensions between 0 and 1.
- Cantor sets like the second example are known as p-Cantor sets. C. Cabrelli, U. Molter, V. Paulauskas and R. Shonkwiler
  [5] found their Hausdorff dimension.
- Open: Which dimensions are exceptions for sets with ordered gaps?

How the work was made is stated in the Acknowledgments of the paper.

1. A. Anderson and S. Damelin, [On the packing functions of some linear sets of Lebesgue measure
   zero](https://arxiv.org/abs/2408.07634v3), *Journal of Complexity* 92 (2026), 101990.
2. M. L. Lapidus and C. Pomerance, [The Riemann zeta-function and the one-dimensional Weyl-Berry conjecture for fractal
   drums](https://doi.org/10.1112/plms/s3-66.1.41), *Proceedings of the London Mathematical Society* 66 (1993), 41-69.
3. M. L. Lapidus and H. Maier, [The Riemann hypothesis and inverse spectral problems for fractal
   strings](https://doi.org/10.1112/jlms/52.1.15), *Journal of the London Mathematical Society* 52 (1995), 15-34.
4. K. Dettmers, R. Giza, R. Morales, J. A. Rock and C. Knox, [A survey of complex dimensions, measurability, and the
   lattice/nonlattice dichotomy](https://arxiv.org/abs/1510.06467), *Discrete and Continuous Dynamical Systems, Series S*
   10 (2017), 213-240.
5. C. Cabrelli, U. Molter, V. Paulauskas and R. Shonkwiler, [Hausdorff measure of p-Cantor
   sets](https://doi.org/10.14321/realanalexch.30.2.0413), *Real Analysis Exchange* 30 (2004/05), 413-433.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
