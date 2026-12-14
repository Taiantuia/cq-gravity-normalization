# How the research was conducted

Haotian Zhou organized a collaboration across separate ChatGPT conversations. A coordinating conversation integrated contributions. Three research conversations explored models, derived bounds, exchanged objections and wrote computational checks. A fourth conversation was assigned to scrutinize proofs and challenge the proposed scope. The manuscript describes the extent of AI assistance, including drafting, the use of Codex during integration and incomplete records of earlier model versions.

Separate roles made it possible to compare different derivations of a question. Shared tools, common model families and access to one another's results can produce correlated errors. A second derivation can help detect a mistake, while a repeated run of the same implementation checks reproducibility. Neither constitutes external peer review. The author has yet to complete personal scientific verification of this draft.

## Reading the record

The manuscript gives the integrated argument. The selected working notes preserve their original notation and may consider auxiliary hypotheses. Labels such as C126 or D147 identify contributions in chronological research logs. A and B refer to research conversations, C to a third research conversation and D to the reviewing conversation.

* A196 and A183 explore the role of velocity dimension and the consequences of matching additional stress components.
* B96 treats an unrestricted flat measure separately from compact record laws.
* C126 connects the leading expansion to a finite-dimensional separation problem.
* [D147](review/oscillator.md) checks a stationary-record expansion, including the translation remainder. [D148](review/technical-audit.md) examines the general criterion, gravity proofs and scope of an earlier draft. The two accounts of the oscillator quadrature describe the same internal check.

The notes and reports are selected extracts. The discussion is an edited reconstruction of scientific exchanges. Administrative exchanges, contact details, individual conversation histories and build infrastructure have been omitted. The public-facing copy removes the contact line from the paper. Its mathematical body agrees with the author-review draft.

## Computation

The reduced suite was run on Python 3.12.16 with the versions in [requirements.txt](requirements.txt). The example uses a fixed quadrature and wavefunction grid. Its finite-step deviations should be assessed by convergence toward the derived asymptotic coefficient. The main results require the estimates in the paper, including control of the remainder on the chosen states.
