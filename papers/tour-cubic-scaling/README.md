[Paper index](../../README.md)

# Cubic scaling and the logarithmic transition in the random asymmetric traveling salesman problem

**[Jack Kenter](https://orcid.org/0009-0006-9524-3903)** · 22 December 2026 · Preprint v1, not peer reviewed

| Edition | Public record | Read | Source |
| :--- | :--- | :--- | :--- |
| Main article | [Hexagon 2612.06148v1](https://hexagonmath.org/2612.06148v1) | [PDF · 36 pages](main/paper.pdf) | [Browse](main/source/) · [ZIP](https://hexagonmath.org/src/2612.06148v1) |
| Preprint and supporting files | [Zenodo 10.5281/zenodo.25537478](https://doi.org/10.5281/zenodo.25537478) | [Deposit PDF](zenodo/paper.pdf) | [ZIP](https://zenodo.org/api/records/25537478/files/tours-source.zip/content) |

**Reproducibility:** [Guide](reproducibility/README.md) · [Browse files](reproducibility/) · [Download ZIP](https://zenodo.org/api/records/25537478/files/tours-checks.zip/content)

## How much more does a different tour cost?

Start with the cheapest directed tour through $n$ cities. Require a new tour to change at least a fraction $x$ of the outgoing arcs. For independent rate-one exponential costs, doubling that fraction multiplies the least extra cost by about eight in the cubic regime:

$$
\text{minimum excess cost} \sim \kappa x^3,\qquad
0.532831235 < \kappa < 0.532831236.
$$

This holds in probability for shrinking fractions with $x/\sqrt{\log(n)/n}\to\infty$. It does not extend down to changing just a few arcs. With high probability, the same second-cheapest tour meets every positive quota up to a constant times $\sqrt{n\log n}$ arcs.

Sections 2 and 7 connect the tour problem to the [assignment profile](../cubic-scaling/). Sections 8 and 9 treat the transition and the runner-up. The proof uses parts of [D’Ambrosio’s analysis of exact asymmetric TSP](https://hexagonmath.org/2612.04605v1). The [assignment-to-tour gap](../assignment-to-tour-gap/) compares the two unconstrained optima instead.

## Reproduce the calculations

From this paper’s directory, use Python 3.10 or newer, standard library only:

```sh
cd reproducibility
python -I -S check.py
```

The program verifies the manifest and compares its two output lines with [expected.txt](reproducibility/expected.txt). It enumerates 125 trees and 976 closed sets, then checks why reusing a random mark can change a joint probability. These are finite checks of the proof’s ingredients.

## Build the paper

In [main/source](main/source/), use pdfLaTeX with the AMS packages, `mathtools`, `booktabs`, `enumitem`, Latin Modern, `geometry`, `xcolor`, `microtype` and `hyperref`:

```sh
pdflatex -no-shell-escape -halt-on-error tours.tex
```

Repeat until references and contents stabilize. The bibliography is included.

## Cite

Cite the [Hexagon preprint](https://hexagonmath.org/2612.06148v1) for the article ([BibTeX](https://hexagonmath.org/api/bibtex/2612.06148v1)). For the accompanying files, cite the [versioned Zenodo deposit](https://doi.org/10.5281/zenodo.25537478):

```bibtex
@misc{kenter2026TourScaling,
  author    = {Kenter, Jack},
  title     = {Cubic scaling and the logarithmic transition in the random asymmetric traveling salesman problem: preprint, source and reproducibility files},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25537478}
}
```

**Provenance and rights.** The two archives contain identical LaTeX source files. Both original PDFs are preserved here; the Hexagon copy carries its identifier. The unpacked checks come from Zenodo. Both records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The paper describes AI assistance on page 36. Hexagon records primarily AI-generated text and human checking and understanding of some parts, but not all.
