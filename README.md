# Scalar normalization in classical–quantum gravity

**Research Note v0.4 · 27 December 2026 · Haotian Zhou, Independent Researcher**

[Read the paper (PDF)](manuscript/normalization.pdf) · [LaTeX source](manuscript/normalization.tex) · [Methods and review](METHODS.md) · [Previous version (v0.2.1)](https://github.com/Taiantuia/cq-gravity-normalization/tree/fe773ba86af9fe6c0fa885ba271e98fdc8fe9ebf)

Can a single choice of weights for classical metric histories make their probabilities sum to one for every quantum state? We test this question for a direct time slicing of a squared Einstein–stress residual with ordinary matter endpoints.

The author has reviewed this revision. It has not undergone external peer review. [Comments, corrections and independent checks are welcome.](https://github.com/Taiantuia/cq-gravity-normalization/issues)

## Main result

For a fixed spatial regulator, a fixed compact set of rescaled records and $\beta<1/4$, Theorem 1 constructs two preparations **before choosing the positive record measure**. At every spatial point, the mean energy densities agree and the mean currents vanish. If $T_+$ and $T_-$ are the integrated trace weights, every admissible measure gives, for sufficiently small step $\epsilon$,

$$
\inf_{b>0}\max_{j=\pm}|bT_j-1|\ge C\sqrt{\epsilon}.
$$

With quadratic lower confinement, Theorem 2 gives two pure states below a fixed energy cutoff. They assign identical probabilities to every measurement whose effects commute with total energy, including within degenerate eigenspaces. Their mean pressures can differ. The discrepancy concerns the **total** weight after summing over outcomes.

## What changed in v0.4

The revised note has 28 pages and 36 references. Section 1.3 distinguishes two ways of taking the quantum trace. One matches the final coordinates alone. The other matches both coordinates and velocities. Our test keeps the first prescription even though the stress depends on matter velocities.

Section 3.2 explains why three records suffice for the oscillator comparison. Section 10 distinguishes matching mean constraints from imposing constraints on the hybrid density. The main theorems and their proofs are unchanged from v0.2.1.

## Results introduced since v0.1

- Section 3 compares direct time slicing and a canonical energy measurement using the same three record weights.
- Section 6 proves the stronger energy-block statement and gives a sharp rate for a specified metric interpolation.
- Section 9.3 asks whether a trace-preserving correction also reproduces a stipulated spatial stress response. It shows why allowing record-dependent corrections matters.
- Section 10 gives a conditional test for transferring the result to a physical gravitational inner product. The required constrained preparations, reduced measure and outgoing trace remain open.

The short-history result in Section 7 uses a stronger confinement assumption and a shrinking elapsed time. The paper does not settle whether a consistent classical Einstein–matter interaction can generate entanglement.

## Reproduce the reduced checks

Use Python 3.12 in a fresh environment. From the repository root on macOS or Linux, run

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m unittest discover -s tests -v
OPENBLAS_NUM_THREADS=1 .venv/bin/python examples/stationary_record.py
```

The nine test modules contain 34 checks. The example uses a stationary record near 0.540902. For the phase pair in Section 3.3, the optimal scalar error divided by the time step approaches 2.518304. The last column reproduces the v0.1 signed trace contrast divided by the step, which approaches 0.099745 for a different pair. These two columns use different observables as well as different preparations.

| Question | Derivation or review | Executable check |
|---|---|---|
| When does one pair separate a whole family of record laws? | [Finite-source criterion](notes/finite-source.md) | [General kernel](tests/test_agent_c126_general_residual.py), [convex criterion](tests/test_agent_d_d141_general_residual.py) |
| What happens when the first coefficient vanishes? | [Velocity dimension](notes/energy-records.md), [remainder estimate](review/oscillator.md) | [Stationary record](examples/stationary_record.py) |
| How do the normal and spatial stress terms differ? | [Flat spatial measure](notes/spatial-effect.md), [ten stress means](notes/stress-means.md) | [Normal residual](tests/test_dirb_b_b158_normal_separator.py), [spatial effect](tests/test_dirb_b_b96_flat_subquarter_spatial_effect.py) |
| Can one keep preparations in a finite spectral band? | [Paper, Section 6](manuscript/normalization.pdf), [technical review](review/technical-audit.md) | [Moment corrections](tests/test_dirb_b_b188_affine_spectral_rate.py), [pure code](tests/test_dirb_b_b189_pure_spectral_code.py) |

The three additional modules check the [oscillator comparison](tests/test_energy_readout.py), [physical trace and calibration](tests/test_trace_comparison.py) and [measurement statistics and polarization](tests/test_measurement_statistics.py). These are reduced checks. The analytical proofs and hypotheses are in the paper. The [research discussion](DISCUSSION.md), notes and review extracts document earlier stages.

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
