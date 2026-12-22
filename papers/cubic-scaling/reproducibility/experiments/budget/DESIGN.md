# Locked analysis for 10,000 rows

Internal prospective design. No external timestamp or public preregistration. The previous 128 exploratory cases informed the choices. They are excluded from confirmation. Any pilot implementation checks are also excluded.

## Question

For n = 10,000 and the lower quota of 500 freely chosen changed rows, how large a budget buys at least 95% population coverage, and what is the expected excess? Use a second quota of 1,000 on the same matrices for comparison. Costs are independent rate-one exponentials, summed in the original units. No claims for fixed named rows, other distributions, or other sizes. Compare against the limiting coefficient 0.5328312354.

## Design

Use 768 fresh matrices for both quotas, generated from a new 256-bit seed via SHAKE256 and integer bins. No stopping or dropping difficult samples. If a mathematical comparison is inconclusive, use bounds including zero and infinity as needed. A program bug requires a documented correction and rerunning the same indices. Keep the continuous model separate from the pseudorandom experiment.

The pilot suggests testing B = k d^3 (1+3/z+20/z^2) where z = d sqrt(n), k = 0.5328312354. For these two quotas the factors are 2.4 and 1.5. This is a candidate, not a theorem. The two simpler rounded budgets of 160 and 800 millionths respectively are slightly higher. Test each B using the count with a certified upper bound at most B. Failure to certify counts against the budget. Use an exact binomial upper confidence bound on the failure probability. State whether it is at most 5%. No generalization from two quotas. 

Independently of whether B works, calculate order-statistic brackets for the 95th percentile using certified lower and upper outcomes. Use exact binomial ranks. Bound the population mean by first bounding the mean clipped at B with product tests for bounded independent observations. Use fixed positive fractions 1 and 1.8 on the lower side and 0.5 and 0.6 on the upper side respectively for 500 and 1000. Use log-concavity of the survival function to control the remaining integral by B p / log(1/p), with p the upper failure bound. Use 0.005 error per one-sided statement (budget failure, lower and upper quantile, lower and upper clipped mean), for each of the two quotas. Simultaneous confidence at least 95% under ideal independent sampling, even under dependence between quotas. Round outward.

Also report descriptive lower/upper sample means, fixed-penalty responses, and a small-case enumeration check. These are not additional inferential claims. Keep the original manuscript unchanged. No transfer of the numerical outputs to any other model or sample size.
