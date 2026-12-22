# Reproducing the numerical and finite checks

Run from the directory containing `checks/`, `paper/` and `experiments/`. Use a clean extraction and **leave assertions enabled**. No repository, network data, external solver service or downloaded executable is needed. The commands below assume a little-endian 64-bit Linux system (including WSL), Bash, GNU coreutils and xargs, g++ with C++17, OpenSSL development headers and libcrypto. Use Python 3.11+ with NumPy and SciPy; both `python` and `python3` should select this environment. For example, the replay used Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1. The basic Python checks use only the standard library.

## Verification sequence

```sh
set -eu
unset PYTHONOPTIMIZE
python -c 'import sys; assert __debug__; print(sys.version)'
sha256sum -c SHA256SUMS
python checks/verify.py
python checks/verify.py --extended
python3 checks/rounding.py > rounding.actual
diff -u checks/rounding.log rounding.actual
(cd experiments/budget && sha256sum -c DESIGN.sha256 && bash replay.sh verify)
```

The default command compares 16 outputs. Extended mode compares 18 including those same 16. The compiled searches can take several minutes. The budget script builds in temporary storage and checks its local manifest; `verify passed.` is its final line. Its `quick` mode omits matrix regeneration. For optional full regeneration run `(cd experiments/budget && bash replay.sh full)`. This repeats the forward search, checks final.csv byte for byte and runs the verification stage. No historical exploratory simulation is required.

- **Section 10.** `paper/checks/enclose.py` uses integer intervals (128 steps per unit, degree 64, 200 bits). Extended mode also runs 256, 52, 224 in a temporary copy. Both enclose the ODE coefficient strictly between 0.5328312353995162 and 0.5328312354118709. `checks/interval.py` uses the transformed system. None verifies identification with the finite optimization problem.
- **Finite bounds.** The 70 named predicates in `certify_numerics.py` are historical. In particular `aux:nuinf1` through `aux:nuinf3` test an older estimate, not the present Lemma D.9. Appendix I checks the current bound directly: 4/(0.174 x 24000) = 1/1044 < 0.000959 and 4/3 - 0.000959 > 1.3183. The A-style item names and older section numbers in the logs are historical identifiers. `strength_checks.py` checks 51 comparisons, some for weaker reserves (including 1/16 and 3700); `finite_audit.py` includes a 3000 comparison. For the 1980 bound, strengthened gap estimate and rectangle calculations see `extensions.py` and `checks/revision.py`. The Appendix N scalar diagnostic compares the direct update to T(-y) and explicitly labels the rejected T(b-z) alternative. The historical reserves remain in the logs for reproducibility. The gap and local examples check finite instances. A finite range test is not a proof of an eventual bound.
- **Section 12 and Appendix M.** `paper/checks/critical.py` uses exact rational and outward-rounded integer arithmetic to certify the lower bound 1.2578 for the limiting mean gap and the lower bound 0.1230 on the limiting probability that the two competitors differ. These calculations require the probabilistic arguments in the text. They give no finite-size error bars.
- **Sections 11–12 and 19.** The exact window checks include original-attempt versus destination-only eligibility. A separate enumeration checks 276,326 paired-slot cases with zero through six bad names, as well as the two uniform marginals and independent wave orderings in small examples. The graph compression tests require SciPy. A fixed-seed first-price diagnostic checks numerical consistency, not a limit or independence law. No finite enumeration proves the adaptive comparison.
- **Appendix O.** The two quotas use the same 768 matrices. In `experiments/budget/`, DESIGN.md records the design without an external timestamp. The seed, sampler, price search, reverse search, 26 additional witness checks, 42 SciPy comparisons, statistics, data and reference outputs are included. `checks/predictability.py` reads verified.csv for the retrospective interval scan; `checks/tree_budget.py` checks finite inequalities and small trees. The wider reverse search in `checks/rounding.py` regenerates from the seed and checks uniqueness through integer excess T+2n for every pair. It compares the first four verified.csv columns, not cycle counts at a different allowance. It gives 182 and 425 exact hits under **at least** 500 and 1,000 changes. Cost and count certificates concern these inputs. Neither a hash nor a successful replay validates statistical independence or gives population coverage unconditionally.

  **Reading the data.** The `cycle_improved` column compares an upper cost to the cheapest directly feasible priced solution. In `brackets.csv` the upper cost is the initial cycle-based bound (245 and 330 improvements); `population.json` retains those initial counts. In `tight-bounds.csv` it is the final optimum (588 and 690 improvements). The flag changes on 703 rows because `score.py` substitutes the certified costs after the initial count. Neither flag tests exact attainment of the quota.

- **Appendix P.** `checks/geometry_test.py` checks 5,913 wiring permutations, 4,096 directed searches and a pruning example. These finite tests check the construction and counting identities only. They cannot verify the asymptotic packing or quota bounds.

## Appendix L: regenerate the fixed test

The basic command recounts the supplied 256 rows. To regenerate them and check the exceptional matrix, compile from source in a fresh directory. Run from the package root:

```sh
set -eu
unset PYTHONOPTIMIZE
src="$PWD/experiments/finite"
tmp=$(mktemp -d)
cp "$src"/*.py "$src"/bins.cpp "$src"/seed6.txt "$tmp"/
(
  cd "$tmp"
  export OPENBLAS_NUM_THREADS=1
  g++ -O3 -fPIC -shared bins.cpp -o bins.so
  python bincheck.py > bincheck.log
  diff -u "$src/bincheck.log" bincheck.log
  python witness236.py > witness236.log
  diff -u "$src/witness236.log" witness236.log
  python confirm.py 1000 256 6 4
  cmp "$src/confirm_1000_6.csv" confirm_1000_6.csv
  python count6.py > count6.log
  diff -u "$src/count6.log" count6.log
)
```

All 256 pass the upper test and 255 pass both. The exception at zero-based index 236 is a verified violation of the experimental lower target. PHASE6.md records this design without an independent timestamp. A feasible 102-row change disproves the proposed lower target on this matrix. The paper’s finite theorem uses a smaller factor and allows exceptional matrices. Timing output is machine-dependent. The SHA-256 manifests cover supplied files, not files created by running the commands.
