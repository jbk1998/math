[Paper index](../../README.md)

# Gaussian sensitivity and critical rearrangements in random assignment

**[Jack Kenter](https://orcid.org/0009-0006-9524-3903)** · 22 December 2026 · Preprint v1, not peer reviewed

| Edition | Public record | Read | Source |
| :--- | :--- | :--- | :--- |
| Main article | [Hexagon 2612.06156v1](https://hexagonmath.org/2612.06156v1) | [PDF · 35 pages](main/paper.pdf) | [Browse](main/source/) · [ZIP](https://hexagonmath.org/src/2612.06156v1) |
| Preprint and supporting files | [Zenodo 10.5281/zenodo.25537486](https://doi.org/10.5281/zenodo.25537486) | [Deposit PDF](zenodo/paper.pdf) | [ZIP](https://zenodo.org/api/records/25537486/files/gaussian-source.zip/content) |

**Reproducibility:** [Guide](reproducibility/CERTIFICATE.md) · [Browse files](reproducibility/) · [Download ZIP](https://zenodo.org/api/records/25537486/files/gaussian-calculation.zip/content)

## How many matches change when every cost is noisy?

Suppose every cost estimate is revised slightly. Even if the cheapest assignment changes only once, many rows may switch partners together.

Start with independent rate-one exponential costs and add independent centered Gaussian errors with standard deviation $\eta$ to every entry. For $n^{-7/4}\ll\eta\ll n^{-1}$, the fraction of rows that change is asymptotic in probability to

$$
c_{\rm G}(n\eta)^{2/3},\qquad c_{\rm G}=0.4434308507\ldots
$$

The noise is large compared with $n^{-7/4}$ but small compared with $1/n$. At the lower boundary a random sequence of switches replaces this deterministic approximation. Sections 3 and 4 describe the first switches. Section 5 and Appendix A identify the coefficient, and §7 establishes uniformity over the shrinking range.

This paper tracks the **winner** under perturbations. The [thermal paper](../thermal-geometry/) counts alternatives on the original cost matrix.

## Reproduce the calculations

From this paper’s directory, use Python 3.10 or newer, standard library only:

```sh
cd reproducibility
python -I -B enclose.py
```

Compare the six lines with the [certificate](reproducibility/CERTIFICATE.md). Integer interval arithmetic bounds the integral in equation (1.3) between 0.443430850719555556 and 0.443430850719555557. The calculation checks the differential equation’s coefficient, not the probabilistic reduction.

## Build the paper

In [main/source](main/source/), use pdfLaTeX with the AMS packages, `mathtools`, `booktabs`, `enumitem`, `geometry`, Latin Modern, `microtype`, TikZ and `hyperref`:

```sh
pdflatex -no-shell-escape -halt-on-error gaussian.tex
```

Repeat until references and contents stabilize. The bibliography is included.

## Cite

Cite the [Hexagon preprint](https://hexagonmath.org/2612.06156v1) for the article ([BibTeX](https://hexagonmath.org/api/bibtex/2612.06156v1)). For the accompanying files, cite the [versioned Zenodo deposit](https://doi.org/10.5281/zenodo.25537486):

```bibtex
@misc{kenter2026GaussianSensitivity,
  author    = {Kenter, Jack},
  title     = {{G}aussian sensitivity and critical rearrangements in random assignment: preprint, source and reproducibility files},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25537486}
}
```

**Provenance and rights.** The two archives contain identical LaTeX source files. Both original PDFs are preserved here; the Hexagon copy carries its identifier. The unpacked checks come from Zenodo. Both records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The paper describes AI assistance on page 33. Hexagon records primarily AI-generated text and human checking and understanding of some parts, but not all.
