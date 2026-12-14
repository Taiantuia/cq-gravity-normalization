# Scalar normalization in classical–quantum gravity

**Research Note v0.1 · December 2026 · Haotian Zhou, Independent Researcher**

This preliminary note shares the derivations and computational checks for independent scrutiny. The author has completed an internal scientific review. The note has not undergone external peer review. A fuller manuscript is planned, with a broader literature review and further discussion of the physical implications.

[Comments, corrections and independent checks are welcome.](https://github.com/Taiantuia/cq-gravity-normalization/issues)

[Read the research note](manuscript/normalization.pdf) · [LaTeX source](manuscript/normalization.tex) · [Research discussion](DISCUSSION.md) · [Methods and review](METHODS.md)

Can a common scalar make the total probability equal to one for every input state? We test a specific way of discretizing a classical–quantum path integral. The Einstein–matter example uses four regulated scalar fields, ordinary matter endpoints and a squared Einstein residual.

## What the bound says

Fix the spatial regulator, a compact set of rescaled records and $\beta<1/4$ as in Theorem 1. One can choose two preparations with equal pointwise mean energy density and vanishing mean currents **before choosing the record measure**. If their integrated output traces are $T_+$ and $T_-$, then for every sufficiently small step and every admissible positive measure,

$$
\inf_{b>0}\max_{j=\pm}|bT_j-1|\ge C\sqrt{\epsilon}.
$$

The constant may depend on the fixed regulator and support. The conclusion covers the scalar normalization and endpoint pairing specified in the paper. Physical admission of the preparations, the gravitational measure and the outgoing physical pairing remain open. A decision about gravitationally generated entanglement requires further work.

## Reproduce the reduced checks

Use Python 3.12 in a fresh environment. From the repository root on macOS or Linux, run

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s tests -v
OPENBLAS_NUM_THREADS=1 .venv/bin/python examples/stationary_record.py
```

The six test modules contain 22 checks. For the final script expect a stationary record near 0.540902. The scaled trace contrast approaches 0.099745. The last step in the script gives about 0.096033. The optimal scalar error has half the leading contrast coefficient because the sum of the two divided traces tends to two.

| Question | Derivation or review | Executable check |
|---|---|---|
| When does one pair separate a whole family of record laws? | [Finite-source criterion](notes/finite-source.md) | [General kernel](tests/test_agent_c126_general_residual.py), [convex criterion](tests/test_agent_d_d141_general_residual.py) |
| What happens when the first coefficient vanishes? | [Velocity dimension](notes/energy-records.md), [remainder estimate](review/oscillator.md) | [Stationary record](examples/stationary_record.py) |
| How do the normal and spatial stress terms differ? | [Flat spatial measure](notes/spatial-effect.md), [ten stress means](notes/stress-means.md) | [Normal residual](tests/test_dirb_b_b158_normal_separator.py), [spatial effect](tests/test_dirb_b_b96_flat_subquarter_spatial_effect.py) |
| Can one keep preparations in a finite spectral band? | [Paper, Section 5](manuscript/normalization.pdf), [technical review](review/technical-audit.md) | [Moment corrections](tests/test_dirb_b_b188_affine_spectral_rate.py), [pure code](tests/test_dirb_b_b189_pure_spectral_code.py) |

The computations check reduced examples and identities. The analytic proofs and their hypotheses are in the paper. The short-history theorem uses shrinking elapsed time.

## Build the paper

With a standard TeX Live installation and pdfLaTeX, run these commands from the root.

```sh
mkdir -p build
pdflatex -no-shell-escape -halt-on-error -output-directory=build manuscript/normalization.tex
pdflatex -no-shell-escape -halt-on-error -output-directory=build manuscript/normalization.tex
```

The bibliography is embedded. Build products go to `build/`. To check the distributed files against their recorded hashes, run `shasum -a 256 -c SHA256SUMS`.

## Use and attribution

The code is available under the [MIT License](LICENSES/MIT.txt). The research notes, discussion, methods and reviews are available under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). The manuscript PDF and LaTeX source are excluded from both licenses. The author reserves all rights to these two files. See [rights and attribution](RIGHTS.md) for the scope of each license.
