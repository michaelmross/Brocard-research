# Verification guide

[Paper index](../README.md) · [Run script](../check.py) · [Appendix C comparison values](../data/appendix_c.csv)

Use Python 3.10 or later and Node.js with the built-in `node:assert/strict` module. No package installation, account or network access is required. Leave Python assertions enabled. Avoid `-O` and `PYTHONOPTIMIZE`.

## Run the collection

Run these commands from the repository root. If your system calls Python 3 `python3`, substitute that name.

| Command | Scope |
| --- | --- |
| `python check.py` | Visits all 21 programs, using the smaller sample sizes listed below. |
| `python check.py -v` | Also prints the individual calculations. |
| `python check.py --full -v` | Adds the 100-root comparison, the larger interval scans and the longer pattern checks. |

The runner stops on the first failure, prints the checker's output and returns a nonzero exit status. It uses a temporary directory for the stage data. The longer scans use memory proportional to the root and can take several minutes.

**What a pass means.** Some checks certify finite inequalities using rational arithmetic or directed bounds. Others enumerate finite cases, sample configurations or reproduce numerical tables. A pass does not establish the analytic inputs, the exceptional-set estimates or Brocard’s conjecture.

## Programs by note

| Note | Program | What it checks |
| ---: | --- | --- |
| [1](../papers/prime_exceptional_sets.pdf) | [prime_exceptional_sets.cjs](prime_exceptional_sets.cjs) | Exact exponent comparisons, including the off-diagonal bound 1/11 and its margin 1/352. Evaluates the Gafni–Tao comparison and the elementary coefficient in note 2. |
| [3](../papers/fixed_row_surplus.pdf) | [fixed_row_surplus.py](fixed_row_surplus.py) | Encloses the limiting constants and the range of the surplus share. Counts labels and hits at all 94 stages for the worked example. |
| [3](../papers/fixed_row_surplus.pdf) | [row_stage_comparison.py](row_stage_comparison.py) | Compares four ways to predict the surplus share. The comparison uses floating-point arithmetic. |
| [5](../papers/signed_distinct_rows.pdf) | [distinct_row_hits.py](distinct_row_hits.py) | Checks stopped inclusion–exclusion on 10,000 inputs, then counts distinct pairs and signed discrepancies at selected roots. |
| [6](../papers/row_concentration.pdf) | [row_concentration.py](row_concentration.py) | Checks rational concentration bounds and prints a separate numerical Buchstab comparison. |
| [7](../papers/endpoint_obstruction.pdf) | [endpoint_obstruction.py](endpoint_obstruction.py) | Checks the parity-weight inequalities. With root arguments it also compares ordinary, even and modified weights on actual intervals. |
| [8](../papers/divisor_separation.pdf) | [divisor_separation.py](divisor_separation.py) | Compares the complementary-sieve bound with the modified survivor mass using rational enclosures. |
| [9](../papers/endpoint_mass.pdf) | [endpoint_mass.py](endpoint_mass.py) | Checks moment estimates, Buchstab enclosures, endpoint mass and the one-step sieve comparison. |
| [10](../papers/position_matches.pdf) | [position_matches.py](position_matches.py) | Counts missed matches and verifies the identities relating matching losses and prime counts. |
| [11](../papers/strong_rows_and_positions.pdf) | [strong_rows_and_positions.py](strong_rows_and_positions.py) | Checks the finite covers, capacity and parity bounds, the crossing expansion and changes of weight. |
| [12](../papers/adaptive_divisor_sums.pdf) | [adaptive_divisor_sums.py](adaptive_divisor_sums.py) | Enumerates separate sign choices on three matrices and compares their maxima to random signs and joint weights. |
| [13](../papers/joint_divisor_test.pdf) | [joint_divisor_test.py](joint_divisor_test.py) | Encloses two density integrals and compares joint and separate tests on three prime rectangles. |
| [14](../papers/adaptive_windows_and_label_cost.pdf) | [adaptive_windows_and_label_cost.py](adaptive_windows_and_label_cost.py) | Checks six-label changes, survivor counts and divisor discrepancies at three roots. |
| [15](../papers/divisor_blocks_and_parity.pdf) | [divisor_blocks_and_parity.py](divisor_blocks_and_parity.py) | Checks the exponent switches and balanced parity weights for two cells with proxy cutoffs. |
| [16](../papers/unblocked_divisor_tests.pdf) | [unblocked_divisor_tests.py](unblocked_divisor_tests.py) | Tests Fourier reconstruction, a six-label change and the five-factor repair. The localization quadrature is illustrative. |
| [17](../papers/one_row_and_adaptive_blocks.pdf) | [one_row_and_adaptive_blocks.py](one_row_and_adaptive_blocks.py) | Checks six column endpoints and the interval subtraction identities. |
| [18](../papers/one_row_and_short_blocks.pdf) | [one_row_and_short_blocks.py](one_row_and_short_blocks.py) | Tests balanced rounding, phase alignment and the finite divisor-matrix example. |
| [19](../papers/rough_labels_and_divisor_tests.pdf) | [rough_labels_and_divisor_tests.py](rough_labels_and_divisor_tests.py) | Checks the bounds and extension identities. The longer run examines a window of 300,000 integers. |
| [20](../papers/correcting_rough_labels.pdf) | [correcting_rough_labels.py](correcting_rough_labels.py) | Audits greedy splits, swaps and double charges at artificial cutoffs, and checks the incidence bounds. |
| [21](../papers/long_columns_and_unique_multiples.pdf) | [long_columns_and_unique_multiples.py](long_columns_and_unique_multiples.py) | Checks refined error bounds, real and complex costs, sampled exponent patterns and repeated labels. |
| [22](../papers/private_product_cancellation.pdf) | [private_product_cancellation.py](private_product_cancellation.py) | Tests the position identities, signed loads, all 64 long-index patterns, assignment caps and trimming loss. |

### Shared and analytic results

- [Note 2](../papers/prime_products_log_squared.pdf) shares the Node.js checker for the calculation $113251/312741>0.36$. The moment and Fourier estimates require an analytic argument.
- [Note 4](../papers/reciprocal_rows.pdf) shares the reciprocal-mass calculation in note 3. Its pointwise theorem has no separate checker.
- [Supplement 11a](../papers/large_value_threshold.pdf) gives a proof of the threshold used in Section 16 of note 11. The two finite covers remain available for comparison in the note 11 script.

## Reproduce selected results

To see the exponent arithmetic in note 1 and the position identities in note 22, run the two standalone programs.

```sh
node code/prime_exceptional_sets.cjs
python code/private_product_cancellation.py
```

To reproduce note 3, start with the exact count. The second command exports the worked example to a new file. Omit `--example` to export all 9,400 stages. Choose a fresh filename for each export.

```sh
python code/fixed_row_surplus.py
python code/row_stage_comparison.py --example --csv stages.csv
```

The stage columns include the root $P$, cutoff prime $q$, surviving labels $S$, hits $G$, surplus $B=S-G$ and observed share $B/S$. The last four columns give observed minus predicted share. The runner compares the reference root $P=1{,}000{,}037$ with Appendix C at the printed precision. In full mode it also checks the pooled root-mean-square errors and win counts for the other 99 roots. The constant prediction has no correlation or unique minimum, so those entries in the table are blank.

### Sample sizes

| Note | Default run of `check.py` | Additional work with `--full` |
| ---: | --- | --- |
| 3 | The 94 stages of the example | All 100 odd roots from 1,000,001 to 1,000,199 |
| 5 | Roots 1,019 and 100,151 | Adds 1,000,037 and 10,000,139 |
| 7 | Directed bounds | Compares the three weights at 1,000,037 and 10,000,139 |
| 10 | Odd roots 9 through 501 and three examples | Extends through 5,001 and adds 1,000,037 and 10,000,139 |
| 11 | Roots 1,019 and 100,151 | Adds 1,000,037 |
| 19 | Bounds, identities and density calculations | Adds the segmented window |
| 21 | Short pattern test and the smallest root | Uses the larger pattern sample and all three roots |

## Editions

The collection uses stable filenames. These are the editions in the initial snapshot.

| Notes | Edition |
| --- | --- |
| 1, 3, 21, 22 | Version 3 |
| 4, 11 | Version 2 |
| 2, 10, 20 | Revised |
| Other notes and supplement 11a | Original indexed filenames |

The original proof checks retain their mathematical calculations. References to script names in their opening comments follow the repository filenames.
