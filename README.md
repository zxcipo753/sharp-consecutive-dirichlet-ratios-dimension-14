# Sharp consecutive Dirichlet eigenvalue ratios through dimension fourteen

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
December 26, 2026 · [Correspondence](mailto:zxcipo753@gmail.com) · [Preprint](main.pdf) · [LaTeX source](main.tex)

Take $m$ disjoint congruent balls. Their first eigenvalue occurs $m$ times, so the ratio at index $m$ equals the first ratio of one ball. Theorem 1 shows that this example is extremal. For every nonempty bounded open $\Omega\subset\mathbb R^d$ with $2\le d\le14$ and every integer $m\ge1$, counting multiplicities,

$$
\frac{\lambda_{m+1}(\Omega)}{\lambda_m(\Omega)}
\le C_d=\frac{j_{d/2,1}^2}{j_{d/2-1,1}^2}.
$$

Here $j_{\mu,1}$ is the first positive zero of $J_\mu$. Equality requires exactly $m$ components with the zero-extended Dirichlet spaces of congruent balls at first level $\lambda_m$. Every remaining component must start at or above $C_d\lambda_m$. These conditions suffice. Smooth connected domains approach the same supremum, with strict inequality on connected sets for $m\ge2$.

The paper extends the all-index range of [Huang, Song, Zhou and Zou in the plane](https://arxiv.org/abs/2611.40467) and [Zixuan He in dimensions three through nine](https://doi.org/10.5281/zenodo.25226606). Section 1 compares the proofs. Sections 3–5 use separate low-mode estimates and a signed coupling of derivatives to treat all paired angular degrees at once.

## Further results

- **Corollary 5** gives the same bound for bounded nonnegative potentials.
- **Corollary 6** applies [Zixuan He’s product argument](https://doi.org/10.5281/zenodo.25034620) to two or more factors of fixed dimensions $1\le d_i\le14$, with arbitrary total dimension. The optimal constant at every index is $1+(\sum_i(C_{d_i}-1)^{-1})^{-1}$, where $C_1=4$.
- **Proposition 7** rules out the two scalar weights with the fixed ball multiplier on the enlarged class of annular tests in dimensions $d\ge17$. The question for arbitrary open sets in $d\ge15$ remains unresolved here.

## Reproduce the interval calculation

[The verification script](verify.py) uses 160-bit Arb balls via python-flint. All parameters are included. The run itself needs no network access or external data. The tested environment was CPython 3.13.5, python-flint 0.9.0 and FLINT 3.6.0.

In a fresh virtual environment, install python-flint in the same interpreter that will execute the check. Run the following from the repository root.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install python-flint==0.9.0
python3 -I -B -W error -c "import flint; print(flint.__version__)"
python3 -I -B -W error verify.py
```

The import check ensures the selected interpreter has the dependency. If the import fails, the original script can fall back to a different interpreter without retaining all the flags.

A successful run exits with status zero and ends with

```text
PASS: radial certificates d=2..14 and obstruction inequalities d=17..129
```

The two `radial` entries need only be finite at the prescribed zero. The three `join` entries are the inward sums for the unpaired degree-one test, the paired remainder and the unpaired higher degrees, respectively. All three must be negative. Interval comparisons decide the inequalities before conversion to the printed decimals.

| Routines | What is checked | Manuscript |
| --- | --- | --- |
| `series_budget`, `root_and_profile` | Series remainders, brackets for squared Bessel zeros, derivative and coefficient bounds | §6.2 |
| `Data`, `tail` | Profile and weight positivity, the exterior axial inequality and the two infinite tails | §§6.3–6.4 |
| `advance`, `check` | Cell inequalities, radial cut and three joins in each dimension from 2 through 14 | §§6.1 and 6.5 |
| `bessel_zero`, `exterior17`, `obstruction` | Bessel brackets and the incompatible trace bounds for dimensions 17 through 129 | §9.5 |

The original script’s comments refer to `PROOF.md` and `OBSTRUCTION.md`. Their arguments appear in §§1–8 and §9 of the preprint, respectively. Neither file is an input. The spectral and topological reductions, the exact coefficient cancellations, the equality and sharpness arguments, the product deduction and the obstruction for $d\ge130$ are proved in the text.

## Build and cite

Run `tectonic main.tex` to rebuild the PDF. The bibliography is included in the source. See [CITATION.cff](CITATION.cff) for citation metadata and [LICENSE](LICENSE) for the MIT license.
