# Repairing a random assignment after simultaneous failures: cost and disruption
**Jack Kenter | Computational supplement to §6.7 and Appendix H**

The quick check recomputes the table from 32 stored summaries. The full
check **regenerates all 32 inputs, solves them, and checks the certificates**
with separate Python integer arithmetic. Both run offline from a clean
extraction, without a repository, installed solver, or downloaded data.

## Run

Extract `reproducibility.zip` into an empty directory. From that directory:

```text
python3 -B verify.py
python3 -B verify.py --full --jobs 4
```

* **Quick:** CPython 3.11 or newer, standard library only. On Windows,
  use `python` in place of `python3`. Do not disable assertions.
* **Full:** includes the quick checks. Use x86-64 Linux (or Ubuntu in WSL),
  GNU g++ 13, libstdc++ 13 and the signed-overflow sanitizer. Reference
  environment: Ubuntu 24.04, Python 3.12.3 and g++ 13.3.0. Random
  distributions, shuffling and floating-point math need not reproduce the
  same inputs on other libraries. A record mismatch is a failure, not a
  substitute sample. Start with one worker (omit `--jobs 4`) on small
  machines. Allow several minutes and roughly 1 GiB per worker.
* The driver checks the SHA-256 manifest before running the checks.
  `sha256sum -c SHA256SUMS` is an independent integrity check on Linux.
  A successful full run ends with `Full replay: 32/32 regenerated and certified.`
  A temporary directory holds the rebuilt binary. No binary is supplied.

## What to expect

Percentage of ordinary changes saved, averaged **within instance first**.
The upper bound on the saving comes from a *lower* bound on the count.

| Method | Feasible saving | Upper bound |
|---|---:|---:|
| Supporting price | 29.480956% | 30.309128% |
| With cycle exchanges | 29.883378% | 30.309128% |
| With bounded branching | 29.999451% | 30.307492% |

These are sample means rounded to six decimals, not confidence limits.
The last feasible mean rounds to 30.00% at two decimals; it is **below**
30%. Individual final feasible savings range from 24.62% to 35.58%.
On instance 4206, the lower count rises from 1303 to 1304, matching
the affordable plan. On all 32 inputs the plan returned at the automatic
fee exceeds the 5% budget. That fee is never part of the real bill.
The mean premium as a percentage of the ordinary bill is 14.28%;
plugging each instance into the asymptotic expression in §6.4 gives
30.71% on average. Neither is a percentage of changes saved.

Full mode also prints the intersection of the ordinary and final
moved sets divided by the final count, then averages these fractions.
These are the **returned** affordable plans, not necessarily count
minimizers. This is a descriptive check, not a test of the limit in §6.5.

## From records to certificates

1. `experiment/rows.jsonl` contains the original summaries for group 0,
   size 16,384, 128 bans and consecutive IDs 4200–4231. Only timing
   metadata was removed. No plans from later searches were substituted.
   For ID i the seed is 73154350991 + 1000003 × 16384 + i.
2. The count denominator is `r0`. The affordable counts are `support`,
   `mixed` and `inc[0]`. The respective count lower bounds are `hull`,
   `hull` and `lb`. Each saving is 100 × (1 − count / r0). The driver
   averages exact fractions. `base` is the original bill; `d0` is the
   extra bill of the cheapest legal repair. Pairs such as `inc` (final)
   and `avg` (automatic fee) give [changes, extra bill]. All bills are
   integers in units of 1 / (16384 × 2^82). Affordability means
   20 × extra bill ≤ 21 × d0.
3. `experiment/repair.cpp` generates the sparse input and bans.
   `assign.hpp` and `repair.hpp` solve the assignment and bounded search.
   The only solver additions for this supplement retain and print four
   intermediate permutations in the verbose output: both supporting
   endpoints, the cycle-exchange plan and the automatic-fee plan.
   Each run must reproduce **every** stored field, including search counters.
4. `experiment/strict.py` rejects duplicate fields and noninteger
   certificate data. `witness.py` checks permutations, forbidden cells,
   bills, optimality of the original and ordinary assignments, price
   bounds and, when needed, branch coverage. It reconstructs row minima
   from column prices, including the test for omitted edges. The driver
   separately checks the four intermediate plans, their actual costs
   and counts, and optimality at the two specified prices. Large
   witnesses are regenerated in memory, not stored in the archive.
   To retain a certificate for inspection, for example on Linux:

   ```sh
   g++ -std=c++17 -O3 -fsanitize=signed-integer-overflow -fno-sanitize-recover=all experiment/repair.cpp -o repair
   ./repair 16384 128 4206 0 show > 4206.json
   python3 -B experiment/strict.py 4206.json
   ```

   Replace 4206 by the desired ID. This last command checks the final
   plan and bounds; the full driver also checks the intermediate plans.
5. The checker takes the emitted input graph, ban labels and the
   omitted-cell floor of 45 in scaled time as inputs. It does not
   independently implement the random generator. The bounds concern
   the represented finite arrays. They do not certify the population
   law or any asymptotic claim.

## Additional finite checks

The driver compares the output of all seven scripts in `checks/` with
`checks/expected.txt`. The oracle and parser run separately.

* `experiment/oracle.py`: independent subset dynamic programming on 3,641
  cases, including 3,636 checked by enumeration. Full mode also compares the
  C++ solver against this oracle. The strict-parser regression accepts
  an exactly affordable plan and rejects three false certificates.
* `checks/quotes.py`, `translation.py`, `lift.py`: finite sign, weighting,
  translation and safe-increase identities, including 65,072 failure sets.
* `checks/queries.py`: exact rational checks on 37,001 stopped histories,
  including impossible cycles, and a four-rank tilted enumeration.
* `checks/lists.py`: 2,190,351 list wirings and 461,310 run-vector pairs.
  This assumes disjoint connecting routes; it tests the assembly, not
  the probability of finding the routes.
* `checks/cycles.py`: 67,687 matrix/ban pairs, 30,671 cycle-gap tests,
  25,721 cap tests, 26,881 budget tests and 33,024 positive-bill cases.
  Includes the four variants of Example 6.4. The residue refinement in
  §6.6 was not used to compute the table. A separate exact test of
  supporting prices covers 7,168 money and 5,120 cap cases, including
  ties at intermediate prices.
* `checks/overlap.py`: Appendix G decomposition on 14,640 pairs of
  permutations, 4,948,970 ordered-mark and spacing tests, and 26,486
  rooted-tree comparisons of shared payments. The cycle weight check
  covers all 46,233 permutations of one through eight labels.
