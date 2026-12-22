[Paper index](../../README.md)

# Cubic scaling and the square-root transition in random assignment

**[Jack Kenter](https://orcid.org/0009-0006-9524-3903)** · 20 December 2026 · Preprint, not peer reviewed

| Edition | Public record | Read | Source |
| :--- | :--- | :--- | :--- |
| Main article | [Hexagon 2612.05077v1](https://hexagonmath.org/2612.05077v1) | [PDF · 73 pages](main/paper.pdf) | [Browse](main/source/) · [ZIP](https://hexagonmath.org/src/2612.05077v1) |
| Extended edition and reproducibility files | [Zenodo 10.5281/zenodo.25464436](https://doi.org/10.5281/zenodo.25464436) | [PDF · 136 pages](extended/paper.pdf) | [Browse](extended/source/) · [ZIP](https://zenodo.org/api/records/25464436/files/extended-source.zip/content) |

**Code and data:** [Reproduction guide](reproducibility/README.md) · [Numerical checks](reproducibility/paper/checks/) · [Experiments](reproducibility/experiments/) · [Download the complete reproduction ZIP](https://zenodo.org/api/records/25464436/files/reproducibility.zip/content)

## What changes at the square-root scale?

Match $n$ people to $n$ jobs as cheaply as possible. Now require at least $k$ people to switch jobs, but let the optimizer choose which people switch. How much more must you spend?

For independent rate-one exponential costs and $\sqrt{n}\ll k\ll n$, the least **extra** cost is asymptotic in probability to

$$
\kappa (k/n)^3, \qquad \kappa = 0.532831235\ldots
$$

Here $k/\sqrt{n}$ grows without bound while $k/n$ tends to zero. Doubling the quota in this range multiplies the extra cost by about eight. When $k$ is instead proportional to $\sqrt{n}$, the scaled cost has a nondegenerate random limit. The cubic approximation gives no fixed-size error guarantee.

- **Main article:** §1 states the results. §§10–11 derive the coefficient and the cubic law. §12 treats the transition.
- **Extended edition:** §§15–19 and Appendices A–P add results and proofs. Appendix O compares two quotas for 10,000 rows. Appendix P asks how many different assignments fit a budget.

Section 14 discusses the simultaneous, independent work of [Ian D’Ambrosio](https://doi.org/10.5281/zenodo.25431799), including the same coefficient when the matrix-size limit is taken first.

## Reproduce the calculations

From this paper’s directory, with Python 3.11 or later and assertions enabled:

```sh
cd reproducibility
python checks/verify.py
```

This standard-library check compares 16 outputs with the archived logs. For the coefficient alone, run `python paper/checks/enclose.py` from the same `reproducibility` directory. The integer calculation bounds the coefficient between 0.5328312353995162 and 0.5328312354118709.

The [full guide](reproducibility/README.md) covers checksums, the finer enclosure, dependencies and the finite experiments. These checks validate calculations; the probability limits require the proofs.

## Build the PDFs

Use pdfLaTeX with the AMS packages, `enumitem`, `microtype` and scalable Computer Modern fonts. On a minimal TeX Live installation, the extended edition may need `cm-super` for the text symbols.

- In [main/source](main/source/): `pdflatex -no-shell-escape -halt-on-error CUBIC_ASSIGNMENT_SCALING.tex`
- In [extended/source](extended/source/): `pdflatex -no-shell-escape -halt-on-error extended.tex`

Repeat until references and contents stabilize. Both editions include the compiled bibliography.

## Cite

Cite the [Hexagon preprint](https://hexagonmath.org/2612.05077v1) for the main results ([BibTeX](https://hexagonmath.org/api/bibtex/2612.05077v1)). For the supplementary results, code or data, cite the separate [Zenodo deposit](https://doi.org/10.5281/zenodo.25464436):

```bibtex
@misc{kenter2026cubicExtended,
  author    = {Kenter, Jack},
  title     = {Cubic scaling and the square-root transition in random assignment:
               extended edition and reproducibility files},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25464436}
}
```

**Provenance.** The PDFs and unpacked files match the versions linked above. Both records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The main article describes AI assistance on page 72. As disclosed on Hexagon, a human checked and understood some parts, but not all.
