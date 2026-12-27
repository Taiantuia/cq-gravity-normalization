# How the research was conducted

Haotian Zhou organized a collaboration across separate ChatGPT conversations. A coordinating conversation integrated contributions. Three research conversations explored models, derived bounds, exchanged objections and wrote computational checks. A separate conversation scrutinized proofs and challenged the proposed scope. A literature researcher subsequently joined the collaboration. The manuscript describes how the author used ChatGPT and Codex and which checks the author performed.

Separate roles made it possible to compare different derivations of a question. Shared tools, common model families and access to one another's results can produce correlated errors. A second derivation can help detect a mistake, while a repeated run of the same implementation checks reproducibility. The author reviewed v0.1, v0.2.1 and v0.4. The note has not undergone external peer review.

## Revision history

The integrated v0.2 received an internal mathematical review. The reviewer checked the oscillator comparison, the finite-energy construction, the calibration argument and the comparison of physical traces. The author reviewed v0.2.1 after clarifications about labelled mixtures, measurement statistics and the reconstruction of two quadratic forms.

Version 0.4 expands the literature review and clarifies the role of quantum endpoint data in the normalization argument. It also explains the quadrature used in the oscillator example and compares different ways to impose gravitational constraints. The theorem statements, proofs and accompanying code are unchanged from [v0.2.1](https://github.com/Taiantuia/cq-gravity-normalization/tree/fe773ba86af9fe6c0fa885ba271e98fdc8fe9ebf). The author verified the revised manuscript before public release.

The [earlier public note](https://github.com/Taiantuia/cq-gravity-normalization/tree/31901caffc2727ffb8ebb23f469845ea2f154b43) and its original example remain available. The notes and review extracts below record the earlier reasoning. Their oscillator states differ from the phase pair in Section 3 of v0.4.

## Reading the record

The manuscript gives the integrated argument. The selected working notes preserve their original notation and may consider auxiliary hypotheses. Labels such as C126 or D147 identify contributions in chronological research logs. A and B refer to research conversations, C to a third research conversation and D to the reviewing conversation.

* A196 and A183 explore the role of velocity dimension and the consequences of matching additional stress components.
* B96 treats an unrestricted flat measure separately from compact record laws.
* C126 connects the leading expansion to a finite-dimensional separation problem.
* [D147](review/oscillator.md) checks a stationary-record expansion, including the translation remainder. [D148](review/technical-audit.md) examines the general criterion, gravity proofs and scope of an earlier draft. The two accounts of the oscillator quadrature describe the same internal check.

The notes and reports are selected extracts. The discussion is an edited reconstruction of scientific exchanges. Administrative exchanges, contact details, individual conversation histories and build infrastructure have been omitted. The present manuscript takes precedence where its assumptions or notation differ.

## Computation

The reduced suite was run on Python 3.12.16 with the versions in [requirements.txt](requirements.txt). The example uses a fixed quadrature and wavefunction grid. Its finite-step deviations should be assessed by convergence toward the derived asymptotic coefficient. The main results require the estimates in the paper, including control of the remainder on the chosen states.
