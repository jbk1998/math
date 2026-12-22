[Paper index](../../README.md)

# Thermal geometry and counts in random assignment

**[Jack Kenter](https://orcid.org/0009-0006-9524-3903)** · 22 December 2026 · Preprint v1, not peer reviewed

| Edition | Public record | Read | Source |
| :--- | :--- | :--- | :--- |
| Main article | [Hexagon 2612.06150v1](https://hexagonmath.org/2612.06150v1) | [PDF · 14 pages](main/paper.pdf) | [Browse](main/source/) · [ZIP](https://hexagonmath.org/src/2612.06150v1) |
| Preprint and supporting files | [Zenodo 10.5281/zenodo.25537482](https://doi.org/10.5281/zenodo.25537482) | [Deposit PDF](zenodo/paper.pdf) | [ZIP](https://zenodo.org/api/records/25537482/files/thermal-source.zip/content) |

**Reproducibility:** [Guide](reproducibility/README.md) · [Browse files](reproducibility/) · [Download ZIP](https://zenodo.org/api/records/25537482/files/thermal-checks.zip/content)

## How many assignments fit a small budget?

Start at the cheapest assignment and allow a little more spending. Count every assignment that fits the budget, including the cheapest one. There is no requirement that two choices differ on any minimum number of rows.

For an $n$ by $n$ matrix of independent rate-one exponential costs, let $N$ count assignments with total excess cost at most $u^3$. If $u\to0$ and $nu^2\to\infty$, then in probability

$$
\log N \sim \left(\frac{3\zeta(3)}{4}\right)^{1/3} n u^2.
$$

In this regime, an eightfold increase in the allowance multiplies the leading term for the **logarithm** of the count by four. The statement concerns a typical matrix, not the average count across matrices.

Theorem 2 states the count. Sections 3–6 connect [Shkrob’s fixed-temperature result](https://arxiv.org/abs/2611.30801v1) to a shrinking budget using the [extended assignment paper](../cubic-scaling/extended/paper.pdf). Section 7 studies the critical scale separately.

## Reproduce the calculations

From this paper’s directory, use Python 3.10 or newer, standard library only:

```sh
cd reproducibility
python -I -B check.py
```

The expected output ends with `PASS`. The checks cover the coefficient arithmetic and 2,047,952 marked cases on six vertices. They do not establish the limiting count.

## Build the paper

In [main/source](main/source/), use pdfLaTeX with the AMS packages, `geometry`, `xcolor`, Latin Modern, `microtype` and `hyperref`:

```sh
pdflatex -no-shell-escape -halt-on-error thermal.tex
```

Repeat until references stabilize. The bibliography is included.

## Cite

Cite the [Hexagon preprint](https://hexagonmath.org/2612.06150v1) for the article ([BibTeX](https://hexagonmath.org/api/bibtex/2612.06150v1)). For the accompanying files, cite the [versioned Zenodo deposit](https://doi.org/10.5281/zenodo.25537482):

```bibtex
@misc{kenter2026ThermalGeometry,
  author    = {Kenter, Jack},
  title     = {Thermal geometry and counts in random assignment: preprint, source and reproducibility files},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25537482}
}
```

**Provenance and rights.** The two archives contain identical LaTeX source files. Both original PDFs are preserved here; the Hexagon copy carries its identifier. The unpacked checks come from Zenodo. Both records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The paper describes AI assistance on page 14. Hexagon records primarily AI-generated text and human checking and understanding of some parts, but not all.
