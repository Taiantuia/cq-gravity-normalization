# Three questions that changed the argument

These exchanges summarize the reasoning behind the revisions. They are paraphrases. Each links to the relevant calculation.

## What can two states with the same source demonstrate?

The team wanted to know whether an arbitrary choice of positive weights for the classical record could undo a probability mismatch. Finding a different pair of states for every law would answer a weaker question. The authors of the finite-source calculation asked when one could choose the pair in advance.

The idea was to remove the linear span of the matched observables, including the identity, from the leading trace effect. If the convex hull of the resulting effects excludes zero, separation gives one functional of definite sign. Its positive and negative parts yield normalized states with identical source means. The proof also needs a uniform expansion and a finite-dimensional realization on the stated domain. [Derivation](notes/finite-source.md)

## Does a vanishing first coefficient settle normalization?

A dimension-dependent sign in the oscillator example prompted a check of the exceptional one-dimensional case. A stationary record makes the leading derivative vanish. At this fixed record, the reviewer checked the next term, including the effect of translating the incoming wavefunction.

With $r=\sqrt{\epsilon}$, the translation is $r^{3/2}z$. Parity removes the first derivative term. The translation remainder is $O(r^3)$, so the order-$r^2$ difference in the squared-potential expectations survives. That calculation gives a positive error of order $\epsilon$ for this pair and this fixed law. A record tuned with the step poses another question. [Dimension calculation](notes/energy-records.md) · [Review and numerical comparison](review/oscillator.md)

## Which stress data are held fixed?

The Einstein application matches the normal source means that enter the initial energy and momentum constraints. A stronger test asks for equality of all ten mean stress components. For the specified uniform grid, special record laws can put the leading effect in the enlarged source span. This limits what the same leading-order witness can prove.

The resulting distinction matters twice. A normalized trace on a chosen input space still leaves the intended short-time dynamics to be checked. Matching source means also leaves the physical gravitational preparation and endpoint pairing to be derived. [Stress calculation](notes/stress-means.md) · [Technical review](review/technical-audit.md)
