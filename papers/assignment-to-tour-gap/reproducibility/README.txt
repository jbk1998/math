The cost gap between random assignment and the asymmetric traveling salesman problem
Jack Kenter | Preprint v1 | Reproducing the numerical and finite checks

Extract gap-checks.zip into an empty directory. Run from that directory.
Requires Python 3.11+ and NumPy already installed (reference: Python
3.13.17, NumPy 2.4.6). No network, data files, repository or solver needed.
Leave assertions enabled: no -O or -OO; unset PYTHONOPTIMIZE.

1. Check the three payload files against SHA256SUMS (relative to this
   directory). Use sha256sum -c SHA256SUMS or the following Python command:

python -c "import hashlib,pathlib; assert __debug__; assert all(hashlib.sha256(pathlib.Path(n).read_bytes()).hexdigest()==h for h,n in (r.split('  ') for r in pathlib.Path('SHA256SUMS').read_text().splitlines()))"

2. Run the checks:

python check.py

3. Require exit code zero and all eight lines in check.txt, ignoring line
   endings. For automatic comparison, this command runs the checks again:

python -c "import pathlib,subprocess,sys; assert __debug__; assert subprocess.check_output([sys.executable,'check.py'],text=True)==pathlib.Path('check.txt').read_text()"

Use the reference environment for exact replay: NumPy's version is printed
and other releases may change random samples. A mismatch needs inspection.

Section 1, equation (1), Corollary 2 and Numerical verification (page 13)
The first five lines give outward-rounded rational enclosures. See the
paper's Numerical verification paragraph for the analytic tails. The
logarithm of 2 uses 2 atanh(1/3); consecutive alternating sums bound 1/e.
In the Euler transform of the alternating zeta series, the binomial
difference of order i of (j+1)^(-s) at j=0 is the integral of (1-t)^i
against (-log t)^(s-1)/(s-1)! on [0,1]. It lies in [0,1], so the omitted
tail after n terms is at most 2^(-n) before the zeta conversion factor.

Section 2: cycle clauses and new loops
The second part resets NumPy default_rng to seed 6 per cost law. For each
of 300 six-city matrices per law it converts binary floats to exact integer
units, enumerates all permutations, checks cycle clauses at cutoffs 1, 2
and 5 against a separate assignment dynamic program, and checks the tour
by ordering cities after a fixed start. The new-loop cases disprove an
exact finite identity. These finite tests do not establish convergence.

The expected 1,800 clause and 600 tour comparisons agree. Singleton repair
creates new loops in 29 exponential and 36 uniform instances. The code does
not test the deferred-placement argument in Section 4.2 or prove any limit.
