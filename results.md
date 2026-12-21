# What the multiplication table tells us about primes between squares

[Paper index](README.md) · [Verification guide](code/README.md)

**How much does a lower bound miss, and can we prove that it is positive?** The first question has an exact answer. The second remains open at the scale needed for Brocard’s conjecture. The last papers explain why one natural way of trying to close the gap fails, even when every occurrence of the same integer is taken into account.

This is a synopsis of the proposed results in the research drafts. **Pointwise** estimates apply at every sufficiently large odd root $P$. **Almost all** allows a set of $o(N)$ exceptions among odd roots in $[N,2N)$, unless a sharper count is given. The estimates below use no Riemann hypothesis (RH) unless explicitly indicated.

## 1. Counting the same integer more than once

For odd $P\ge 9$, let $I_P$ be the integers strictly between $P^2$ and $(P+2)^2$. Write $H=4P+3$ for their number and $\Pi$ for the prime count. Two normalizations recur in the papers. The expected prime count is $A=H/\log(P^2)$, and the later papers use $X=H/\log P=2A$.

Fix $y=P^{0.45}$. Keep rows $2\le r\le P$ having no prime factor at most $y$. At cutoff $2\le z\le y$, let $S_z$ count the integers having no prime factor at most $z$. A survivor $h$ occupies row $r$ exactly when $r$ divides $h$, in the unique column $h/r$. Let $G_z$ count these hits and put $B_z=S_z-G_z$.

At $z=y$ every surviving composite occupies at least one row. The only interior square is even, so the divisors of each survivor pair off with exactly one member at most $P$. A squarefree survivor with one, two, three or four prime factors therefore occupies **0, 1, 3 or 7 rows**. Count the hits beyond the first on each surviving composite and let $D$ be their total. Then

$$
\Pi=S_y-G_y+D=B_y+D.
$$

[Note 3](papers/fixed_row_surplus.pdf) gives the count. [Note 10](papers/position_matches.pdf) handles repeated prime factors separately and matches positions in prime rows up to a product limit $Q$. The resulting lower count has the exact shortfall

$$
\Pi-B^{\mathrm{match}}(Q)=2T_Q,\qquad P\le Q\le P^{4/3},
$$

where $T_Q$ counts products $pqr\in I_P$ of primes $y<p<q<r\le P$ with $pq>Q$. At $Q=P^{4/3}$ the count is exact. Even at half that limit, the pointwise shortfall is $O(H/(\log P)^3)$, and this order occurs at almost all roots.

**Example at $P=29$.** The interval $(841,961)$ has 39 survivors and 31 hits. The surplus is 8. Accounting for repeated prime factors adds 6. The only remaining triple is $935=5\cdot11\cdot17$, at positions $(5,187)$, $(11,85)$ and $(17,55)$. Matching rows 5 and 11 at $Q=55$ restores the last two repetitions and gives the exact count of **16 primes**.

## 2. What holds at every sufficiently large root

If $Z_r(z)$ counts the hits in row $r$, [note 4](papers/reciprocal_rows.pdf) bounds the combined error of the reciprocal prediction whenever $S_z>0$.

$$
\sum_r\left|\frac{Z_r(z)}{S_z}-\frac1r\right|\ll\frac{\log z}{\log P}.
$$

The absolute values allow any subset of rows to be chosen **after counting**. When $\log z=o(\log P)$, the surplus share $B_z/S_z$ tends to approximately $0.1907530776$. At early cutoffs some surviving composites can have no hit. At the final cutoff every surviving composite is covered, but the error bound no longer tends to zero.

[Note 5](papers/signed_distinct_rows.pdf) and [note 6](papers/row_concentration.pdf) quantify how widespread excess hits must be. If $B_y<4$, rows with $Z_r(y)/S_y>1/r$ must account for more than 5% of the total reciprocal mass $\sum_r1/r$. If $\Pi<4$, the corresponding share among prime rows exceeds 5.5%. The weighted count of ordered pairs of distinct hits satisfies

$$
\sum_r rZ_r(y)(Z_r(y)-1)<8.30S_y^2.
$$

Replacing $8.30$ by $1.23$ would suffice for four primes. That stronger inequality remains open.

## 3. How many roots can be exceptional?

[Note 1](papers/prime_exceptional_sets.pdf) proposes a proof independent of RH for **consecutive squares**, including both even and odd lower roots. For every fixed $D,\varepsilon>0$, apart from $O_{D,\varepsilon}(N^{3/16+\varepsilon})$ integers $n\in[N,2N)$, it gives

$$
\pi((n+1)^2)-\pi(n^2)
=\frac{2n+1}{\log(n^2)}\left(1+O_D((\log\log N)^{-D})\right).
$$

**Assuming RH**, [note 2](papers/prime_products_log_squared.pdf) treats products of a fixed number of primes in prescribed ranges of their logarithms. At fixed accuracy the exceptional count is $O((\log N)^2)$. The implied constant can depend on the number of factors, while the exponent 2 stays the same.

With that input, [note 3](papers/fixed_row_surplus.pdf) gives a single exceptional set of this size for the entire range $0.10\le g\le0.45$. Outside it,

$$
0.188968<\frac{B_{P^g}}{S_{P^g}}<0.190918.
$$

The endpoint values below use **expected primes** as the denominator. Each ratio is within any fixed positive tolerance of its indicated value outside a corresponding exceptional set.

| Quantity at the final cutoff | Limiting value in units of $A$ |
| --- | ---: |
| Surplus counting only prime rows | 0.5014080316 |
| Hits added by restoring composite rows | 0.0261689583 |
| Full surplus after subtracting those hits | 0.4752390733 |

At the final cutoff the same surplus accounts for about 19% of the survivors and 47.5% of the expected prime count. Even a squared-logarithm exceptional bound can leave infinitely many individual intervals unsettled.

## 4. Which observations can detect the removal of primes?

Give each integer a weight between 0 and 2, shared by **all** its positions. Ask whether the observed inequalities still hold when every prime has weight zero.

- [Note 7](papers/endpoint_obstruction.pdf) gives a weighting that passes the final row inequalities. [Note 8](papers/divisor_separation.pdf) uses information from an earlier sieve stage to exclude this particular weighting at almost all roots. [Note 9](papers/endpoint_mass.pdf) shows that, at almost all roots, doubling every surviving composite attains the maximum prime-free mass allowed by the final inequalities. Rescaling can preserve the ordinary survivor count with a negative surplus.
- [Note 11](papers/strong_rows_and_positions.pdf) goes further. At almost all roots a weighting can erase the primes while preserving the stronger row bound, the survivor count and every matching loss. **Exact agreement on divisor totals** changes the answer. Require the total weight on multiples of each $mn$ to equal their ordinary count, where $m\le U=P^{1/3-\sigma}$, $n\le V=P^{1-\sigma}$ and $\sigma=1/20000$. One can still remove more than $0.023X$ of prime weight, but at least $0.020X$ must remain.
- [Note 15](papers/divisor_blocks_and_parity.pdf) shows why precision matters. At every sufficiently large odd root a single weighting with values 0, 1 and 2 preserves total weight and erases every prime. Restrict each index to a block $[u,2u]$ within its allowed range and require both indices to exceed one. The sum of absolute divisor-count errors in every such rectangle is only $O(P/(\log P)^3)$, even with an interval chosen separately for each pair.

## 5. Can separate row and column choices recover the joint test?

The test in note 11 looks at the remaining factor $k$ in $h=mnk$. Here $n$ divides the actual column $h/m=nk$. A key condition compares the least prime factor of $k$ with a selected prime divisor. The test assigns each integer a signed divisor weight $\kappa(h)$, defined in [note 22, §2](papers/private_product_cancellation.pdf). Its response to a change of weight is $\sum_{h\in I_P}\kappa(h)(w(h)-1)$.

Take $w(h)=1+(-1)^{\Omega(h)}$, where $\Omega$ counts prime factors with multiplicity. This erases every prime. The response is below $-0.0603X$ at almost all roots. Dropping the least-prime condition reduces the response to $o(X)$. [Supplement 11a](papers/large_value_threshold.pdf) finds the exact threshold $15/13$ for one comparison of exponents in the proof.

[Note 12](papers/adaptive_divisor_sums.pdf) bounds the signed sum on a single rectangle by $O(N\log\log N/\log N)$ at almost all roots, even if both sequences of coefficients of modulus at most one are chosen after inspection. [Note 14](papers/adaptive_windows_and_label_cost.pdf) allows a separate interval on each row and each column simultaneously. Under RH the maximum has exponent $1-1/40000$, sharp up to an arbitrarily small loss in the exponent.

[Note 13](papers/joint_divisor_test.pdf) considers a rectangle of prime pairs and asks which pairs pass the joint condition. For the approximations studied there, total absolute error exceeds 26% of the number of accepted pairs at almost all roots. But several pairs can identify the same integer. Could their errors cancel?

## 6. Allowing cancellation within each integer

Remove the block restrictions and approximate $\kappa(h)$ by

$$
F(h)=\sum_i b_i\sum_{\substack{mn\mid h\\m\le U,\ n\le V}}\alpha_i(m)\beta_i(n),
\qquad |\alpha_i(m)|,|\beta_i(n)|\le1.
$$

The cost is $\sum_i|b_i|$, a measure of coefficient size. The error $E=\sum_{h\in I_P}|F(h)-\kappa(h)|$ takes the absolute value **after** combining all the positions of each integer. This gives the approximation every opportunity to cancel errors between different divisors of the same integer.

[Note 16](papers/unblocked_divisor_tests.pdf) gives an exact fit on every final survivor with a single product of coefficients. [Note 19](papers/rough_labels_and_divisor_tests.pdf) shows how small the target is on integers having a prime factor at most $P^{0.325}$. The difficulty is suppressing unwanted values there. [Note 20, §§5–9](papers/correcting_rough_labels.pdf) gives a pointwise construction with $E<8.4\cdot10^{-7}X$ at cost at most $P^{0.08125+o(1)}$, using the stated bilinear estimate.

[Note 21](papers/long_columns_and_unique_multiples.pdf) isolates the integers with a divisor $mn>H$ where $1<m\le P^{0.325}$ and $P^{0.84}<n\le V$. Such a product identifies just one integer in the interval. At almost all roots a bounded-cost fit has error below $0.000002X$ outside this set. Each identified integer can then be corrected individually without changing any other value. Section 2 of note 22 shows how to combine the corrections at cost at most $P^{0.08+o(1)}$.

**The cost of doing this is the obstruction.** For each fixed $C>0$, [note 22](papers/private_product_cancellation.pdf) gives the following bounds at almost all roots, simultaneously for every real or complex fit costing at most $(\log N)^C$. The coefficients can depend on the whole interval.

| Requirement | Total absolute error |
| --- | ---: |
| Accuracy sought in the construction | At most $0.00004X$ |
| Any fit within the stated cost | Greater than $0.00029321X$ |
| A fit exact on all the identified integers | Greater than $0.0010066X$ elsewhere |

Even after allowing cancellation within each integer, the error exceeds seven times the allowance. Exact correction on the identified set forces more than 25 times the allowance elsewhere. The least cost needed to reach the target remains open.

## What remains open

[Note 17](papers/one_row_and_adaptive_blocks.pdf) reduces the one-row cancellation question to a precise estimate for the Liouville function in intervals of length $Y^{1/20001}$ near $Y$. [Note 18](papers/one_row_and_short_blocks.pdf) constructs a different completely multiplicative sign function showing why one-row cancellation alone need not extend to slowly growing blocks.

For Brocard, the unresolved step is a lower bound at **every required root**. Proving $B_y\ge4$ for every sufficiently large odd $P$ would suffice for all sufficiently large Brocard intervals. The obstruction above applies to one specific way of approximating a divisor test. It leaves other routes to that lower bound open.

### Reading note on the five-prime count

Section 17 of [note 20](papers/correcting_rough_labels.pdf) counts at most four contributions in a five-prime configuration. [Note 21, §12](papers/long_columns_and_unique_multiples.pdf) shows how two eligible rows can each contribute four. The sharper cost estimates in §§17–19 of note 20 need a revised count. The pointwise estimate quoted here uses the earlier construction in §§5–9.
