[Paper index](../../README.md)

# Repairing a random assignment after simultaneous failures: cost and disruption

**[Jack Kenter](https://orcid.org/0009-0006-9524-3903)** · 22 December 2026 · Preprint v1, not peer reviewed

| Edition | Public record | Read | Source |
| :--- | :--- | :--- | :--- |
| Main article | [Hexagon 2612.06157v1](https://hexagonmath.org/2612.06157v1) | [PDF · 54 pages](main/paper.pdf) | [Browse](main/source/) · [ZIP](https://hexagonmath.org/src/2612.06157v1) |
| Preprint and supporting files | [Zenodo 10.5281/zenodo.25538182](https://doi.org/10.5281/zenodo.25538182) | [Deposit PDF](zenodo/paper.pdf) | [ZIP](https://zenodo.org/api/records/25538182/files/arxiv-main.zip/content) |

**Reproducibility:** [Guide](reproducibility/README.md) · [Browse files](reproducibility/) · [Download ZIP](https://zenodo.org/api/records/25538182/files/reproducibility.zip/content)

## What would it cost to keep more matches in place?

Suppose several winning pairs fail at once. A repair must replace each failed pair while still matching every row and column. Minimizing the extra bill can change many more partnerships than the failures alone.

For independent rate-one exponential costs, sample $k$ of the $n$ winning pairs uniformly without replacement. If $k\to\infty$ and $k/n\to0$, the cheapest repair changes order $\sqrt{nk}$ rows with high probability. That count includes the failures. The result gives bounds up to constant factors, not a limiting coefficient.

Section 6 asks what a small premium buys. In 32 simulated instances with 16,384 rows and 128 failures, allowing 5% more on the **extra repair bill** gave bounds of 29.999451% to 30.307492% on the mean fraction of changes that could be avoided. These are bounds for those instances, not a forecast for other sizes or real cost data.

Sections 3–5 treat the search for a repair satisfying both budgets. Appendix G asks which rows change. Appendix H explains how the finite bounds were certified.

## Reproduce the calculations

From this paper’s directory, use Python 3.11 or newer, standard library only for the quick check:

```sh
cd reproducibility
python -B verify.py
```

The quick check verifies the manifest, tests small cases and recomputes the table from stored summaries. Look for `Quick checks OK.` in the final line. To regenerate the 32 instances, run `python3 -B verify.py --full` in the same directory on x86-64 Linux with GNU g++ 13, libstdc++ 13 and the signed-overflow sanitizer. The full run checks the certificates separately and ends with `Full replay: 32/32 regenerated and certified.`

## Build the paper

In [main/source](main/source/), use pdfLaTeX with the AMS packages, `mathtools`, `booktabs`, `geometry`, Latin Modern, `microtype`, TikZ and `hyperref`:

```sh
pdflatex -no-shell-escape -halt-on-error repair.tex
```

Repeat until references and contents stabilize. The bibliography is included.

## Cite

Cite the [Hexagon preprint](https://hexagonmath.org/2612.06157v1) for the article ([BibTeX](https://hexagonmath.org/api/bibtex/2612.06157v1)). For the accompanying files, cite the [versioned Zenodo deposit](https://doi.org/10.5281/zenodo.25538182):

```bibtex
@misc{kenter2026AssignmentRepair,
  author    = {Kenter, Jack},
  title     = {Repairing a random assignment after simultaneous failures: cost and disruption (preprint, source and reproducibility files)},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25538182}
}
```

**Provenance and rights.** The two archives contain identical LaTeX source files. Both original PDFs are preserved here; the Hexagon copy carries its identifier. The unpacked checks come from Zenodo. Both records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The paper describes AI assistance on page 25. Hexagon records primarily AI-generated text and human checking and understanding of some parts, but not all.
