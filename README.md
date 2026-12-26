# Order and the inverse-square jump in the Nishimori spin glass chain

Yitzchak Shmalo

We study the one-dimensional Ising spin glass on the Nishimori line with independent Gaussian or binary bonds. At distance r the Gaussian variance and the binary second moment both equal 4r^(-α), where α is the decay exponent. For 1 < α ≤ 2 there is long-range order at low temperature and none at high temperature. For α > 2 there is no order at finite inverse temperature. At α = 2 the infinite-distance averaged correlation jumps from zero to at least 1/(8β_c²) at the critical inverse temperature β_c. The proof compares the information needed to locate two sign changes with the information carried by bonds crossing them. For α ≥ 3/2 free and plus exterior limits agree on all even local functions. We determine the spin tail and the laws of spatial magnetization and two-replica overlap in the free limiting state.

## Files

- `main.pdf`: the paper.
- `main.tex` and `sec_*.tex`: the source.
- `make_figures.py`: draws the figures into `figures/`.

## Building

```
python3 make_figures.py
pdflatex main.tex
pdflatex main.tex
pdflatex main.tex
```

The figure script needs Python 3 with matplotlib and NumPy.

Paper: [main.pdf](main.pdf)

DOI: [10.5281/zenodo.25652775](https://doi.org/10.5281/zenodo.25652775)
