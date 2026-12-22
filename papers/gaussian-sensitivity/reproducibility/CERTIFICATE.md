# Certificate for the reduced boundary problem

Jack Kenter, *Gaussian sensitivity and critical rearrangements in random assignment*, Appendix A, “The diffusion profile and the decimal”. The coefficient in Section 1 is obtained from the profile identified in Section 5.

This certifies only the deterministic zero-integration-constant branch
$M''=2M(z+M)/3$, $M'(0)=-1/2$, $M\ge0$, $M(\infty)=0$.
It does not identify the stochastic limit or establish the reduction.

## Offline replay

Extract `gaussian-calculation.zip` into an empty directory and run these commands there. Use Python 3.10 or later, standard library only. No repository, network, data files or installation of packages is needed. Leave assertions enabled: `-I` ignores environment overrides; do not add `-O` or `-OO`.

```sh
python -I -B -c "import hashlib, pathlib; print(__debug__ and all(hashlib.sha256(pathlib.Path(n).read_bytes()).hexdigest()==h for h,n in (s.split('  ') for s in pathlib.Path('SHA256SUMS').read_text().splitlines())))"
python -I -B enclose.py
```

The first command must print `True`. The manifest covers this guide and the program, not itself. It detects changes relative to the manifest, not replacement of the whole archive. With GNU coreutils, `sha256sum -c SHA256SUMS` also verifies both files. The second command must exit successfully and match all six lines below. Any discrepancy or arithmetic guard failure is a failed check. The final line gives integer endpoints in units of 10^-18. No simulation or floating-point arithmetic is involved.

```text
lower shot M(T): [-1883455, -1883454] * 10^-22
upper shot M'(T): [129330943, 129330944] * 10^-22
M(0): [6242746018880268427050082815, 6242746018880268427050082820] * 10^-28
H'(0): [-259812519041636272, -259812519041636271] * 10^-18
tail of integral H^2: [0, 1] * 10^-26
C: [443430850719555556, 443430850719555557] * 10^-18
```

## Why the two shots suffice

Vary the initial height between the printed endpoints. The first exit
from $M>0$, $M'<0$ is either through zero height with negative slope
or through zero slope at positive height. Simultaneous zeros contradict
IVP uniqueness. Both exits are transverse, hence open in initial height.
After the second type of exit the solution stays positive and increasing.
After the first it stays negative and decreasing as long as $z+M>0$,
which the program checks through $T=15$. Thus the two terminal signs
certify opposite exits. Connectedness gives a height with neither exit.
Before exit, height and derivative stay bounded, so this shot is global.
Convexity forces its slope to tend to zero, and a positive limiting
height would force unbounded slope. Two such solutions are impossible:
their difference $w$ solves $w''=2(z+M_1+M_2)w/3$ with zero initial
slope; a positive initial difference cannot decrease. Any nonnegative
decaying solution necessarily stays in the same region by convexity
and IVP uniqueness.

## Integer interval propagation

Each step starts at $s=j/D$, $D=32$. Use ordinary power-series
coefficients $m_n,v_n,q_n$ in $z-s$ for $M,V=M',Q=\int_0^z V^2$.
With $m_{-1}=0$ and stars denoting convolution, the recurrence is

$$
(n+1)(m_{n+1},v_{n+1},q_{n+1})
= (v_n,\tfrac23(s m_n+m_{n-1}+(m*m)_n),(v*v)_n).
$$

The code checks $|m_0|,|v_0|\le1$ at each step. Inductively
$|m_n|\le4^n$, $|v_n|\le4^{n+1}$: the bound on $|v_{n+1}|/4^n$
is $2(15+1/4+n+1)/(3(n+1))\le16$. Also
$|q_{n+1}|\le16\cdot4^n$ regardless of $q_0$. Thus the series
converge and solve the IVP throughout each step. The omitted tails after
degree 44 are bounded by $4\sum_{k>44}(4/D)^k$ each. Height varies
by at most $4/(D-4)$ within the step, explaining the second guard.

All endpoints are integer multiples of $10^{-55}$. Products use all
four corners, and divisions round out by floor and negated floor.
The third integration starts with the *whole* height bracket. For
$H=-V$, monotonicity gives
$0\le\int_T^\infty H^2\le H(T)M(T)$; the last bound uses the
upper endpoints for both nonnegative factors. Finally
$C=\int_0^\infty H(1-H)=M(0)-Q(T)-\int_T^\infty H^2$
and $H'(0)=-2M(0)^2/3$.
