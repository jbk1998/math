# Cubic scaling and the logarithmic transition in the random asymmetric traveling salesman problem

Jack Kenter · v1 · Optional finite checks

Extract tours-checks.zip into an empty directory. From that directory run
with Python 3.10 or newer, standard library only, offline:

    python -I -S check.py

Leave assertions enabled. Success means exit code zero and exactly:

    Trees: 125; closed sets: 976; records: 117120; entries: 29952
    One success: 2/3; both (distinct): 4/9; both (reused): 8/15

The program first checks SHA256SUMS (paths relative to this directory),
then checks the identities and compares both lines against expected.txt.
No manuscript, repository, input data, randomness or package install is needed.

## What is checked

* Section 8.1, Lemma 8.2, extending a record. With root 0, enumerate all
  labelled trees on five vertices, every ancestor-closed set S containing
  the root and every permutation. A jump is neither an identity nor a
  parent edge. Jump sets determine completions uniquely. From jump heads
  outside S, trace parent steps until a jump tail or entrance into S.
  Compare the disjoint runs against the moved rows and entrance edges
  counted directly in the permutation. Inside tails equal inside heads
  plus entrances. Removing any retained jumps internal to S subtracts
  equally from both sides, giving the b+f count for new tails.
* Appendix A, coupling to the ideal value. At a fixed uniform mark v, a
  fresh prefix draw with density 2z exceeds v with probability 1-v².
  Represent each prefix by the larger of two independent uniforms.
  Enumerate all 6! rank orders for two tests with distinct independent
  marks, and all 5! orders with one reused mark. The latter is a negative
  control: both marginal probabilities stay at 2/3, but the joint success
  probability becomes the integral of (1-v²)², not the square of the
  integral of 1-v².

These checks do not establish that the coupling produces the required
independent marks. They do not test asymptotic estimates, prove the
transition theorem or compute the assignment coefficient.
