# Can a positively curved tank have a silent boundary source?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal proposer contributions including supervision and computing resources.

[14-page note](proof.pdf) · [Text](proof.md) · [Strict sign tests](trials.json) · [Selected research records](development.jsonl)

We ask whether the limiting internal-wave single layer in Section 1 is injective for all smooth tanks with strictly positive curvature. We give arguments for review that in the larger class of tanks with two nondegenerate extrema in each characteristic coordinate there are nonconvex counterexamples, including in the two dynamical regimes described in Section 8. **The convex case remains unresolved here.** The cited literature concerns a broader class, and its uniqueness theorems use an extra support condition.

## Verify strict signs

Tested on Python 3.12.3. Use assertions.

~~~sh
python -m pip install python-flint==0.9.0
python verify.py
python negative.py
~~~

[verify.py](verify.py) with no arguments checks the three examples and their expected outcomes. Printed fields are sign (+1, −1 or 0 for unresolved), certified positive curvature throughout, certified negative curvature somewhere, center and error bound. The last two are balls. Computations use at least 128 bits. See Sections 10–11 for the error proof. [negative.py](negative.py) includes the negative-sign nonconvex control and checks that it is not accepted as a disproof.

To test a possible counterexample, supply **one object** like an entry in trials.json:

~~~sh
python verify.py candidate.json
~~~

This succeeds only for a strictly negative real sign **and** positive curvature everywhere. The reference objects must all fail this test. Sections 9, 10 and 13 justify why a strict certificate suffices, including how to pass from a strict sign to an exact zero. Rejection need not imply injectivity.

- Use rational strings or integers, no JSON floats. The optional label is ignored.
- r is the real disk parameter in [0,1). d is the constant coefficient of a(s) = s − g(s). A gives the remaining real cosine/sine coefficient pairs starting at harmonic 1.
- V and W give real/imaginary pairs for the **derivatives** of the two trial corrections on page 11, starting at harmonic 1. V uses negative frequencies, W positive ones.
- N is an integer mesh count, strip the rational half-width. Optional bits sets the integer working precision (minimum 128).

## Numerical diagnostics and rebuilding

~~~sh
python -m pip install numpy==2.5.5 scipy==1.18.1
OPENBLAS_NUM_THREADS=1 python testbranch.py
OPENBLAS_NUM_THREADS=1 python scan.py
OPENBLAS_NUM_THREADS=1 python fit.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

[testbranch.py](testbranch.py) finds a root by a different truncated moment system, using the identity that the mean of exp(ikg) against the mass-one density is r to power k for positive integer k. Indeed exp(ig) is the inverse disk automorphism of exp(ih), analytic with value r at zero. The script also integrates the original product logarithm at interior probes. [scan.py](scan.py) explores asymmetric shapes near a sampled curvature threshold. These are not rigorous tests. [fit.py](fit.py) overwrites trials.json with approximate coefficients for interval verification; solver details can change rounding. The note uses Pandoc, pdfLaTeX, New TX, Source Sans Pro and [layout.tex](layout.tex).

OpenAI Codex (gpt-6.3-astra xhigh) assisted with literature search, derivation, programming, verification and writing. Tool records are selected excerpts.
