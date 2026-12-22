# Fresh finite-size test designed after phases 4 and 5

Lock before generating the seed. Use 256 new matrices at n=1000, one independent 32-byte system seed with separate SHAKE256 streams by index, treating the generated words as independent ideal bits for statistical inference. Use no phase 5 data in the count. Preserve the seed and count every failure, including a failed numerical certificate, with no replacement. The design and any changes are local records, without a third-party timestamp.

The primary endpoint for each matrix is a simultaneous certificate
0.08 d^3 <= F_1000(d) <= 10 d^3 on [0.10,0.25], using the phase 5 price grid and the acyclic stability test. Do not refine prices after seeing the results. Evaluate the one-sided exact binomial tail under success probability 0.95. Reject that null or worse only at 0.01. Report the actual count and tail. An inconclusive certificate is not a counterexample. A null rejection is statistical evidence under a generator assumption, never a deterministic distributional proof.

Use 56 bits to bin each uniform value. For the low bins with left endpoint below 1/16, bound the exponential inverse by a truncated 12-term positive logarithm series using integer floors at scale 2^56. Round down to units 2^-42, minimum one. Allow two such units of error per entry. High bins are never needed if the dual bounds exclude them. Require every reduced cost and dropped-arc bound to pass and protect against changes of optimizer and excess under rounding. Cross-check the interval argument with exact rational arithmetic.
