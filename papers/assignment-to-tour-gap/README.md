[Paper index](../../README.md)

# The cost gap between random assignment and the asymmetric traveling salesman problem

**[Jack Kenter](https://orcid.org/0009-0006-9524-3903)** · 22 December 2026 · Preprint v1, not peer reviewed

| Edition | Public record | Read | Source |
| :--- | :--- | :--- | :--- |
| Main article | [Hexagon 2612.06154v1](https://hexagonmath.org/2612.06154v1) | [PDF · 13 pages](main/paper.pdf) | [Browse](main/source/) · [ZIP](https://hexagonmath.org/src/2612.06154v1) |
| Preprint and supporting files | [Zenodo 10.5281/zenodo.25538133](https://doi.org/10.5281/zenodo.25538133) | [Deposit PDF](zenodo/paper.pdf) | [ZIP](https://zenodo.org/api/records/25538133/files/gap-source.zip/content) |

**Reproducibility:** [Guide](reproducibility/README.txt) · [Browse files](reproducibility/) · [Download ZIP](https://zenodo.org/api/records/25538133/files/gap-checks.zip/content)

## What does it cost to turn an assignment into one tour?

Give each city one outgoing arc and one incoming arc. The cheapest assignment can split into cycles, including loops from a city to itself. A tour must visit every city in a single cycle. How much does that extra requirement cost?

For independent rate-one exponential or uniform $[0,1]$ arc costs, multiply the difference between the two optimum costs by the number $n$ of cities. The result has a random limit. Its **limiting mean** depends on the starting point:

- **Loops allowed:** $2.836171021629$.
- **Loops already forbidden:** $1.191236954781$.

These values are rounded to twelve decimal places. The difference is the limiting mean cost of eliminating loops, $\pi^2/6$, in the same units. Neither number predicts the cost on an individual instance.

Theorem 1 gives the joint limit. Section 2 reduces the problem to breaking short cycles, and §4 shows that the remaining cost of joining the pieces is negligible at this scale. The proof adapts methods from [D’Ambrosio’s work on exact asymmetric TSP](https://hexagonmath.org/2612.04605v1).

[Changing a tour](../tour-cubic-scaling/) starts from a different baseline: the cheapest **tour** rather than the cheapest assignment.

## Reproduce the calculations

From this paper’s directory, use Python 3.11 or newer with NumPy, with assertions enabled:

```sh
cd reproducibility
python check.py
```

Compare the eight lines with [check.txt](reproducibility/check.txt). The reference run used Python 3.13.17 and NumPy 2.4.6. The checks bound the integrals by rational arithmetic and test 300 six-city arrays for each cost law. The finite tests do not prove convergence.

## Build the paper

In [main/source](main/source/), use pdfLaTeX with the AMS packages, `geometry`, `xcolor`, `microtype`, `hyperref` and scalable Computer Modern fonts. On minimal TeX Live installations, install `cm-super` for the text symbols:

```sh
pdflatex -no-shell-escape -halt-on-error gap.tex
```

Repeat until references stabilize. The bibliography is included.

## Cite

Cite the [Hexagon preprint](https://hexagonmath.org/2612.06154v1) for the article ([BibTeX](https://hexagonmath.org/api/bibtex/2612.06154v1)). For the accompanying files, cite the [versioned Zenodo deposit](https://doi.org/10.5281/zenodo.25538133):

```bibtex
@misc{kenter2026TourGap,
  author    = {Kenter, Jack},
  title     = {The cost gap between random assignment and the asymmetric traveling salesman problem: preprint, source and reproducibility files},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25538133}
}
```

**Provenance and rights.** The two archives contain identical LaTeX source files. Both original PDFs are preserved here; the Hexagon copy carries its identifier. The unpacked checks come from Zenodo. Both records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The paper describes AI assistance on page 13. Hexagon records primarily AI-generated text and human checking and understanding of some parts, but not all.
