# Thermal geometry and counts in random assignment | Jack Kenter, v1

Optional offline checks. Extract thermal-checks.zip into an empty directory.
From that directory run with Python 3.10+ (standard library only):

    python -I -B check.py

Do not add -O or -OO. Success means exit status zero and exactly:

    quadratic=0 cubic=-1/9 count_cube=3/4
    trees=120 permutations=86400 anchor_cases=2047952
    PASS

To check file integrity before running, use sha256sum -c SHA256SUMS where
available, or this Python command in the same directory:

    python -I -B -c "import hashlib,pathlib; p=pathlib.Path; assert __debug__ and all(hashlib.sha256(p(line[66:]).read_bytes()).hexdigest()==line[:64] for line in p('SHA256SUMS').read_text().splitlines()); print('Hashes OK')"

## What is checked

- Sections 3 and 6: rational arithmetic after the logistic substitution.
  The first two outputs multiply zeta(2) and zeta(3) in -t p(1/t).
  The centered coefficient reverses the cubic sign. The cube of the
  count constant is 3/4 times zeta(3). For n=2^k and u^2=k/n,
  an array of size n/2 has only half the normalization n u^2.
- Section 4: all 120 parent maps with parent[i] < i for i=1,...,5
  and root 0, every permutation on six vertices, every anchor subset.
  These are decreasing labelings, not all labeled trees. The encoder
  walks permutation cycles; the decoder sees only parents, anchor arcs,
  and grouped fresh heads and lengths. A length of one uses the previous
  head itself. Cycles without anchors wrap to their last head.
  Reconstructing every input rules out collisions in this finite test.

No external data or repository is required. These checks are not inputs to
the proofs. They do not verify the fixed-point formula, asymptotic errors,
random graph coupling, or any limiting probability assertion.
