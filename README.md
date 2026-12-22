# Primes Between Squares and the Limits of the Multiplication Table

**Research drafts · Michael M. Ross · December 21, 2026**

[![tier-1 selftests](https://github.com/michaelmross/Brocard-research/actions/workflows/self-test.yml/badge.svg)](https://github.com/michaelmross/Brocard-research/actions/workflows/self-test.yml)

22 notes and one technical supplement · 300 pages  · A collaboration with ChatGPT Astra and Claude Fable

**[Main results](results.md) · [Verification guide](code/README.md)**

Brocard’s conjecture asks whether there are at least four primes strictly between the squares of any two consecutive odd primes. These notes study the interval

$$
I_P = (P^2,(P+2)^2)
$$

for odd integers $P$. When $P$ and $P+2$ are twin primes, this is exactly the interval in the conjecture. For a larger prime gap, the first such interval lies inside the one in the conjecture.

The starting point is a multiplication table. Each integer $h$ in the interval appears in row $r$ precisely when $r$ divides $h$, and its column is then fixed at $h/r$. Counting these positions can give a lower bound for the prime count. The difficulty is to control how often **the same integer** occurs in different rows.

**Status.** These drafts leave Brocard’s conjecture open. An estimate that allows exceptional roots can miss the particular interval one needs. Some results also assume the Riemann hypothesis (RH). Each paper states its own hypotheses.

## Main results

- **Exact counting.** [Note 10](papers/position_matches.pdf) identifies every prime triple responsible for the shortfall in the lower bound. Matching pairs of prime rows up to product $P^{4/3}$ gives the exact prime count for every odd $P\ge 9$.
- **Exceptional intervals.** The proposed proof in [note 1](papers/prime_exceptional_sets.pdf) bounds the number of exceptions to the prime number theorem between consecutive squares by $O_\varepsilon(N^{3/16+\varepsilon})$ for lower roots in $[N,2N)$, independently of RH.
- **Limits of separate coefficients.** [Note 22](papers/private_product_cancellation.pdf) allows row and column coefficients to be chosen after inspecting the entire interval. At almost all odd roots, approximating the joint divisor test still costs more than any fixed power of the logarithm at the accuracy sought.

The [synopsis](RESULTS.md) works through the example $P=29$, explains why the surplus stays near 19% of the survivors in two different regimes, and gives the precise scope of the obstruction.

## Reading guide

- For a worked example, start with [note 3](papers/fixed_row_surplus.pdf). At $P=1{,}000{,}037$ the final sieve leaves 358,527 integers and 286,944 hits. The difference certifies at least 71,583 primes. The direct count is 144,970.
- For the question at **every sufficiently large root**, start with [note 4](papers/reciprocal_rows.pdf) and follow the row estimates in notes 5–9.
- For the question about **correcting individual integers**, read [note 21](papers/long_columns_and_unique_multiples.pdf) before [note 22](papers/private_product_cancellation.pdf). Section 12 of note 22 identifies the inputs from notes 11, 12, 15 and 21.

**Computational origins. [The Fast Ribbon Algorithm](https://michaelmross.github.io/fast_ribbon_algorithm.html)** introduces the multiplication-table method that motivated this collection. It includes an interactive demonstration, five downloadable JavaScript programs, experimental results and an analysis of predictive sieve cutoffs.

## Prime counts and exceptional roots

How many intervals can have atypical counts of primes or products of primes?

| No. | Paper | Pages | Checks |
| ---: | --- | ---: | --- |
| 1 | [Exceptional Sets for the Prime Number Theorem at the Square-Root Scale](papers/prime_exceptional_sets.pdf) | 9 | [Node.js](code/prime_exceptional_sets.cjs) |
| 2 | [A squared-logarithm bound for exceptional roots in counts of prime products](papers/prime_products_log_squared.pdf) | 7 | [Coefficient only](code/prime_exceptional_sets.cjs) |
| 3 | [The full multiplication table at almost all odd roots](papers/fixed_row_surplus.pdf) | 7 | [Python](code/fixed_row_surplus.py) · [Stages](code/row_stage_comparison.py) |

## Row counts, parity and repeated products

How much do the row estimates constrain a weighting that assigns no mass to primes?

| No. | Paper | Pages | Checks |
| ---: | --- | ---: | --- |
| 4 | [A pointwise estimate for the reciprocal row sum](papers/reciprocal_rows.pdf) | 4 | [Baseline only](code/fixed_row_surplus.py) |
| 5 | [Signed Row Estimates and Pairs of Distinct Hits](papers/signed_distinct_rows.pdf) | 8 | [Python](code/distinct_row_hits.py) |
| 6 | [How Concentrated Can Excess Row Hits Be?](papers/row_concentration.pdf) | 7 | [Python](code/row_concentration.py) |
| 7 | [A Parity Obstruction for the Final Row Bounds](papers/endpoint_obstruction.pdf) | 7 | [Python](code/endpoint_obstruction.py) |
| 8 | [A Divisor Test for the Modified Parity Weight](papers/divisor_separation.pdf) | 6 | [Python](code/divisor_separation.py) |
| 9 | [How Much Can the Final Rows Detect?](papers/endpoint_mass.pdf) | 8 | [Python](code/endpoint_mass.py) |
| 10 | [Matching Repeated Products Between Squares](papers/position_matches.pdf) | 16 | [Python](code/position_matches.py) |
| 11 | [Stronger Row Bounds and Exact Changes of Weight](papers/strong_rows_and_positions.pdf) | 27 | [Python](code/strong_rows_and_positions.py) |
| 11a | [The Exact Threshold in the Two-Polynomial Estimate](papers/large_value_threshold.pdf) | 2 | Analytic proof |

Supplement 11a gives an analytic argument for the two finite covers in note 11, Section 16, equation (10). The separate covers in Section 6 still apply.

## Adaptive coefficients and divisor blocks

What changes when both the row coefficients and the column coefficients can be chosen after counting?

| No. | Paper | Pages | Checks |
| ---: | --- | ---: | --- |
| 12 | [Cancellation with Two Adaptive Coefficient Sequences](papers/adaptive_divisor_sums.pdf) | 23 | [Python](code/adaptive_divisor_sums.py) |
| 13 | [Separate Signs and a Joint Divisor Test](papers/joint_divisor_test.pdf) | 12 | [Python](code/joint_divisor_test.py) |
| 14 | [Adaptive Windows and the Cost of Divisor Tests](papers/adaptive_windows_and_label_cost.pdf) | 12 | [Python](code/adaptive_windows_and_label_cost.py) |
| 15 | [What Individual Divisor Blocks Can Detect](papers/divisor_blocks_and_parity.pdf) | 19 | [Python](code/divisor_blocks_and_parity.py) |
| 16 | [Unblocked Divisor Tests and the Cost of Localization](papers/unblocked_divisor_tests.pdf) | 10 | [Python](code/unblocked_divisor_tests.py) |
| 17 | [One Row and Two Adaptive Coefficients](papers/one_row_and_adaptive_blocks.pdf) | 11 | [Python](code/one_row_and_adaptive_blocks.py) |
| 18 | [One Row and Slowly Growing Row Blocks](papers/one_row_and_short_blocks.pdf) | 14 | [Python](code/one_row_and_short_blocks.py) |

## Correcting the fit on individual integers

Can contributions at different positions of one integer cancel while preserving the fit elsewhere?

| No. | Paper | Pages | Checks |
| ---: | --- | ---: | --- |
| 19 | [Rough Labels and Divisor Tests](papers/rough_labels_and_divisor_tests.pdf) | 14 | [Python](code/rough_labels_and_divisor_tests.py) |
| 20 | [Correcting the Remaining Rough Labels](papers/correcting_rough_labels.pdf) | 19 | [Python](code/correcting_rough_labels.py) |
| 21 | [Long Columns and Unique Multiples](papers/long_columns_and_unique_multiples.pdf) | 27 | [Python](code/long_columns_and_unique_multiples.py) |
| 22 | [Can Separate Coefficients Correct Unique Multiples?](papers/private_product_cancellation.pdf) | 31 | [Python](code/private_product_cancellation.py) |

## Reproducing the calculations

From the repository root, use Python 3.10 or later and Node.js. All programs run offline and use only standard libraries.

```sh
python check.py
```

The default run visits all 21 programs. Use `python check.py --full --verbose` for the larger scans, the 100-root comparison and the printed results. The [verification guide](code/README.md) explains what each program checks and how to run it separately. The [Appendix C table](data/appendix_c.csv) gives the comparison values printed in note 3.

The [Self-test workflow](.github/workflows/self-test.yml) runs the standard checks on pushes and pull requests when GitHub Actions is enabled. To run the larger scans, select **Actions → Self-test → Run workflow**, check the full suite option and start the run.

The programs check finite inequalities, counts and numerical examples. The proofs of the analytic estimates require separate review.

## Editions

The filenames stay stable across revisions. Note 10 includes Appendices A–C. Notes 17 and 18 are distinct papers. Note 22 incorporates the addendum on assignment weights and the omission rule. The [edition table](code/README.md#editions) records which revised drafts were used.
