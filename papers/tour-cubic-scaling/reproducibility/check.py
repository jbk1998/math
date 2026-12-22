"""Exact finite checks for the ATSP transition paper. Standard library only."""
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def verify_files():
    manifest = (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    names = ["README.md", "check.py", "expected.txt"]
    assert manifest == [
        f"{sha256((ROOT / name).read_bytes()).hexdigest()}  {name}" for name in names
    ], "payload differs from SHA256SUMS"


def tree_records():
    """Section 8.1: compare inferred runs to the actual permutation edges."""
    n = 5
    vertices = range(n)
    trees = sets = records = entrances = 0
    for choices in product(vertices, repeat=n-1):
        parent = (0,) + choices
        # A parent function defines a rooted tree iff all reach 0 in <= n-1 steps.
        ancestor = list(vertices)
        for _ in range(n-1):
            ancestor = [parent[i] for i in ancestor]
        if any(ancestor):
            continue
        trees += 1
        completions = {}
        for perm in permutations(vertices):
            jumps = frozenset((i, j) for i, j in enumerate(perm)
                              if j != i and j != parent[i])
            assert jumps not in completions, "two completions with the same jumps"
            completions[jumps] = perm

        for mask in range(1, 1 << n, 2):  # root is in S
            S = {i for i in vertices if mask & (1 << i)}
            if any(parent[i] not in S for i in S):
                continue
            sets += 1
            for jumps, perm in completions.items():
                records += 1
                heads = {j for _, j in jumps}
                tails = {i for i, _ in jumps}
                # Reconstruct the exterior without using perm.
                seen, ends = set(), set()
                entered = 0
                for v in heads - S:
                    while v not in S:
                        assert v not in seen, "intersection or repeat"
                        seen.add(v)
                        if v in tails:
                            ends.add(v)
                            break
                        v = parent[v]
                    else:
                        entered += 1
                # Direct test on the known assignment, independent of the traversal.
                assert seen == {i for i in vertices if i not in S and perm[i] != i}
                assert ends == tails - S
                assert entered == sum(i not in S and j in S and j == parent[i]
                                      for i, j in enumerate(perm))
                assert len(tails & S) == len(heads & S) + entered
                entrances += entered
    assert trees == n ** (n-2) and records == sets * factorial(n)
    return f"Trees: {trees}; closed sets: {sets}; records: {records}; entries: {entrances}"


def restart_marks():
    """Appendix A: density 2z is the law of the larger of two uniforms."""
    # All strict rank orders of independent continuous uniforms are equiprobable.
    counts = [0] * 4
    for u, v, a, b, c, d in permutations(range(6)):
        counts[2 * (u < max(a, b)) + (v < max(c, d))] += 1
    law = [Fraction(k, factorial(6)) for k in counts]
    p = 1 - Fraction(1, 3)  # integral of 1-v^2 from 0 to 1
    assert law == [(1-p)**2, (1-p)*p, p*(1-p), p**2]

    # Negative control: reuse the same mark, preserving both one-test laws.
    reused = [0] * 4
    for u, a, b, c, d in permutations(range(5)):
        reused[2 * (u < max(a, b)) + (u < max(c, d))] += 1
    bad = [Fraction(k, factorial(5)) for k in reused]
    assert bad[1] + bad[3] == bad[2] + bad[3] == p
    assert bad[3] == 1 - Fraction(2, 3) + Fraction(1, 5) != law[3]
    return f"One success: {p}; both (distinct): {law[3]}; both (reused): {bad[3]}"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required: run without -O or -OO.")
    verify_files()
    output = tree_records() + "\n" + restart_marks() + "\n"
    assert output == (ROOT / "expected.txt").read_text(encoding="ascii"), output
    print(output, end="")
