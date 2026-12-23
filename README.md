# A certified closeness bound for a Kummer K3 surface

**For one Kummer K3 surface, a glued, hand-built geometry is proved, with interval arithmetic, to lie within an explicit distance of the true Ricci-flat one for every bubble size up to 0.03 (at most 0.121974 at 0.03), making Kobayashi's qualitative 1990 estimate explicit.**

![Pinning down a hidden shape: A curved space nobody can write down, held close to one that we can. Within 0.29%, at bubble size 0.01 (conditional).](brand/header.svg)

[![DOI 10.5281/zenodo.24216647](brand/doi.svg)](https://doi.org/10.5281/zenodo.24216647) ![Licence: text and data CC BY 4.0, code MIT](brand/licence.svg) [![Moki & Julio lab map](brand/lab.svg)](https://github.com/Hashirama1337s)

Moki & Julio · 2026 · version 1.0.1

**Read** [paper.md](paper.md) · **PDF** [paper.pdf](paper.pdf) · **Re-run** [code/RUN.md](code/RUN.md) · **Check** [CLAIMS.md](CLAIMS.md) and [SCORECARD.md](SCORECARD.md)

## In plain words

**The question.** Some four-dimensional shapes can carry a perfectly balanced geometry, one that solves Einstein's equations for empty space. One such shape is called a K3 surface. Yau proved in 1978 that its perfect geometry exists, but nobody can write it down. How close can we get by hand, and can we prove how close?

**The analogy.** Think of a fitted sheet on a mattress. We fold a flat four-dimensional doughnut, which leaves 16 sharp corners, and sew a small rounded pocket into each. That is the sheet. The perfect geometry is the mattress. How far must the sheet stretch, at worst, to fit exactly?

**The surprise.** The argument was already there. Kobayashi's 1990 proof, later re-proved and improved by others, says "some constant" at every step. Put a proved number in each place, do one step differently, and it closes with room to spare.

**What nobody knew.** As far as our dated search found, nobody had a closeness bound with computed constants for a K3 surface sewn together this way.

**Where we are.** At pocket size 0.01, the two geometries agree to within 0.3 percent, in every direction at every point. The proof covers every size up to 0.03, where the bound has loosened to about 14 percent, and it assumes standard computer rounding and cited facts. Of 15 sealed tests, 8 held, 3 failed and 4 were void. Not yet reviewed by a human expert.

**Why it matters.** "Small enough" is now a number anyone can check.

**Magic-trick line.** A geometry nobody can write down is pinned against one sewn together by hand.

**Ceiling line.** One surface, with 16 equal pockets, up to size 0.03. Uneven pockets are open.

<details>
<summary><b>The longer story: credits, exact numbers and every miss</b></summary>

**The question.** A K3 surface is a four-dimensional shape that can carry a perfectly balanced geometry, a
**Ricci-flat metric** (a space that solves Einstein's equations with nothing in it, with no time direction). Yau proved
in 1978 that it exists, but nobody can write it down. How close can we get by hand, and can we prove how close?

**The analogy.** A fitted sheet on a mattress. The hand-built version (the **Kummer construction**) folds a flat
four-dimensional doughnut in half, leaving 16 sharp corners, and sews a small, known rounded pocket of size a (an
Eguchi-Hanson "bubble") into each. That glued geometry is the sheet; the perfect one is the mattress. Since 1990
(Kobayashi) the sheet has been known to fit "if the pockets are small enough". The question becomes: how far must the
sheet stretch or shrink, at worst, to lie exactly on the mattress? Where the picture breaks: this mattress cannot be
measured, only proved to exist. So the fit is proved: the sheet is bent into the mattress step by step under control
(the continuity method), at every point and in every direction.

**The surprise.** The argument is not ours, and it needed numbers (plus one step done a different way), not a new
idea. Kobayashi's proof, re-proved by Lye (2023) and improved by Jiang (2025), says "some constant" at every step; Fu,
Liu, Xiao and Yau found the structure of the correction. Put a proved number in each place and it closes with room to
spare.

**What nobody knew.** As far as our dated search found (arXiv and Zenodo, to 13 November 2026), no closeness bound with
computed constants existed for a Kummer K3; Fu, Liu, Xiao and Yau called a certified size limit open.

**Where we are.** For every pocket size a up to 0.03, the perfect geometry stretches or shrinks the glued one by at
most a factor 1/(1 − d), with d at most 0.002851 at a = 0.01 (under 0.3 percent), proved with interval arithmetic
(every number carries a guaranteed error bar). Every test was sealed (prediction and pass bar hashed) before its run:
of 15 settled seals, 8 held, 3 FAILED and 4 were VOID. The misses stay on the record: two early sampling probes that
shaped the hand-built geometry FAILED some predictions (K1, K1c); one certificate run (WP2a) FAILED as sealed because
two predictions used rounded constants as targets, though its exact bounds are valid and are what the proof uses; a
sharpened-bound test (S2) was VOID because its comparator lost digits, and its re-test (S2b) held; three seals were
replaced before any run. The three load-bearing pieces were redone by blind code written separately. Checked by the
lab's own referee seats, not peer reviewed; full limits below.

**Why it matters.** "Small enough" is now a number anyone can check, and 0.03 is not where the method runs out: a
lemma bounding the surface's diameter (its greatest width) is proved only that far.

**Magic-trick line.** A geometry nobody can write down is pinned against a hand-sewn one: at bubble size 0.01 the two
agree to within about 0.3 percent, in every direction at every point, proved.

**Ceiling line.** One Kummer surface (16 equal bubbles on one fixed grid), bubble sizes up to 0.03 only, and no better
rate than the known one; uneven or tilted bubbles are open.

</details>

If you want to build on this, re-run the final assembly from the shipped inputs in about a minute:
`python code/run_chain.py --from-shipped` ends with `[run_chain] ALL IDENTICAL`.

![A staircase on a log scale: the certified closeness bound d rises from about 2 millionths at the smallest bubbles to 0.122 at bubble size 0.03](figures/closeness-bound.svg)

*How close is the hand-built K3 geometry to the perfect one? For each bubble size a, the perfect (Ricci-flat) geometry lies between (1 + d)⁻¹ and (1 − d)⁻¹ times the glued one, at every point and in every direction. The bound d is proved on 30 intervals of width 0.001 covering (0, 0.03]; each step is an upper bound for every a under it, so the true d(a) lies on or below the step (shaded; log scale). At a = 0.01, d ≤ 0.002851 (under 0.3 percent); at a = 0.03, d ≤ 0.121974. Bubble sizes above 0.03 are not covered.*

## At a glance

- **Claim (computer-assisted).** For every a in (0, 0.03]: (1 + d(a))^-1 ω_a ≤ ω_CY ≤ (1 − d(a))^-1 ω_a, with
  d(0.01) ≤ 2.851e-3, d(0.03) ≤ 0.121974, d(a)/a^3 ≤ 2275.00 for a in (0, 1e-4], and limsup d(a)/a^3 ≤ 2269.27
  (the a = 0 value of a continuous bound; it does not bound d(a)/a^3 at any a > 0). Upper bounds are rounded up.
- **Where it stops.** a0 = 0.03 is the proved range of our diameter lemma, not a limit of the method: the
  continuity-method smallness quantity is at most 1.1694 there, against the threshold 2.
- **How.** The continuity method of Kobayashi and Lye with every constant explicit: a Li-Yau/Doeblin heat-kernel
  bound for the C^0 step, Yau's second-order inequality for the C^2 step, and certified inputs (residual, Ricci,
  curvature, diameter, positivity) from four interval-arithmetic runs.
- **Conditions.** IEEE floating-point outward rounding in parts of three runs; standard facts whose sources we did not
  open (heat-kernel facts, Yau and Calabi, Schauder theory, the F4 Weyl chamber); the review status in
  [What we do not claim](#what-we-do-not-claim).
- **Not new.** The qualitative estimate (Kobayashi 1990, Lye 2023, Jiang 2025), the method, and the Green-sum structure of
  the correction (Fu, Liu, Xiao and Yau; Correction 2026-11-17: author list updated). New: the explicit certified constants and interval. Full credit in
  [paper.md](paper.md), Section 8.
- **Checked.** Clean-room rebuild identical to the originals; all three load-bearing pieces (the assembly, the bulk
  residual peak, the full core) replicated by blind independent code; nine hostile referee reports; the algebraic
  steps of two lemmas checked in Lean. Not replicated blind: the curvature certificate and the outer-region cover.
- **Honesty.** Every test was sealed before its run: 15 settled seals, 8 HOLD, 3 FAILED, 4 VOID.

![The method's safety number U stays between 1.000 and 1.169 on every bubble-size interval, far below its limit of 2](figures/where-it-stops.svg)

*Where the certificate stops, and why. The continuity method closes as long as its safety number U stays below 2. U is certified on every bubble-size interval and reaches only U ≤ 1.1694 at a = 0.03. The proof stops at 0.03 because a lemma about the surface's diameter is proved only that far, not because U runs out of room.*

![Scorecard of every settled sealed test](scorecard.svg)

## What we do not claim

- No better rate than the known one: our order a^3 comes from the approximant's a^8 residual; the qualitative
  method on the same approximant gives the same order.
- Not a certified K3 metric in general: this is one Kummer surface (Hurwitz lattice, 16 equal bubbles). Certified
  metrics on the Fermat quartic, a different K3 at a fixed Kähler class, are due to Douglas, Gómez-Serrano, Lehmann,
  Platt and Qi, and to Liu and Zhang.
- The certificate run WP2a was scored FAILED as sealed: two predictions used rounded constants as containment targets.
  Its exact enclosures are valid and are what the proof uses.
- The prediction V5 of the assembly run is POST HOC.
- The last text edits of the analysis chain and the definitions are not re-refereed; several lemmas had one referee
  pass each. The blind replication of the full core produced its results before its instrument file was pinned
  (disclosed in its verdict).
- The floating-point layer (IEEE round-to-nearest with outward rounding) is an assumption every certified line rests on.
- Review status: the referee reports and blind replications are internal checks by the lab's own AI-assisted seats, not
  external peer review.

## How it works

### The idea

```mermaid
flowchart LR
  A[Glued metric: flat torus + 16 bubbles] --> B[Certified inputs: residual, Ricci, curvature, diameter, positivity]
  B --> C[C0 step: heat-kernel bound]
  C --> D[C2 step: Yau inequality]
  D --> E[Continuity method closes for every a up to 0.03]
  E --> F[Two-sided bound with explicit d]
```

### A worked example

At a = 0.01 the certified inputs are the residual constant C_q ≤ 17226.21 (the logarithm of the ratio of the two volume forms is at
most C_q a^8 in size), the curvature input a^2 C0 ≤ 2.0000353, and the heat-kernel constant Γ̂(0) ≤ 4.530841. The chain
turns them into d(0.01) ≤ 2.851e-3: the true metric and the glued one agree to within about 0.3 percent in every
direction at every point. Every interval of width 0.001 from 0 to 0.03 is listed in [paper.md](paper.md),
Appendix A.

## Reproduce and reuse

```
git clone https://github.com/Hashirama1337s/certified-kummer-k3
cd certified-kummer-k3
pip install python-flint==0.9.0 numpy mpmath
python code/run_chain.py --from-shipped
```

Expected last line: `[run_chain] ALL IDENTICAL` (the assembly from the shipped inputs, about one minute). Without
`--from-shipped` the runner re-runs the whole chain (about 35 to 70 minutes). Details: [code/RUN.md](code/RUN.md).

Reusable pieces: `tools/numcheck.py` traces every printed number to a result file and checks its rounding direction;
`code/wp5/wp5.py` evaluates the explicit continuity-method bound in ball arithmetic and can be fed other certified
inputs.

## Words you will meet

- **K3 surface**: a four-dimensional shape that admits a Ricci-flat metric.
- **Ricci-flat metric**: a geometry in which volumes do not change on average along geodesics; the "perfect" one here.
- **Kummer construction**: fold a flat torus in half and smooth the 16 corner points.
- **Eguchi-Hanson bubble**: the known Ricci-flat smoothing of one corner point; a is its size.
- **Interval (ball) arithmetic**: every number is stored with a guaranteed error bar, so results are bounds.
- **Continuity method**: deform the glued metric step by step into the perfect one while keeping control.
- **Sealed test**: a prediction and its pass bar hashed before the run, scored as written.

## Open doors

What this work leaves open, and what we noticed along the way but did not follow up, for anyone who wants to take the next step.

- **Bigger bubbles: push the window past a = 0.03.** The certificate stops at a = 0.03 because that is as far as our
  diameter lemma is proved, not because the method fails: the key smallness number is 1.1694 there, against a threshold
  of 2. A sharper diameter lemma, with the certified inputs (residual, curvature) recomputed on a larger range, could push
  the window further; we did not attempt it. *Status:* UNTESTED observation from this work. *Start here:* paper.md
  Section 1 (where a0 comes from) and Section 3; `code/wp5/wp5.py` takes other certified inputs. *Ceiling:* the same
  explicit closeness bound over a wider range of bubble sizes.
- **Many K3 shapes at once: uneven bubbles and a tilted torus.** We treat one surface: equal bubbles on one fixed grid.
  It has long been known qualitatively that the perfect geometry stays close for nearby choices (bubble sizes, torus
  shape), but always "for small enough" parameters and with constants that are not computed. Counting parameters as
  Jiang (2025) does (10 for the torus, 3 for each of the 16 bubbles, 58 in all), keeping every bubble aligned, as one
  fixed complex structure requires, leaves 10 + 2 + 16 = 28 directions; we expect, without having shown it, that the
  method used here extends to all 28. *Status:* open as far as our dated search found (17 November 2026; arXiv, Zenodo,
  web search and the citers of Jiang 2025: no explicit constant uniform over torus shape or unequal bubble sizes).
  *Start here:* the assembly in `code/wp5/` and the curvature and residual covers in `code/`. *Ceiling:* explicit
  closeness bounds for a whole neighbourhood of K3 metrics, not just one.
- **Tilting bubbles: the other 30 directions.** If each bubble may tilt its own way, the geometry can no longer be described
  by one Kähler potential, and our maximum-principle steps do not apply. Jiang (2025) proved qualitatively that the
  Kummer construction fills all 58 directions and explains why fixing one complex structure does not reach them all. An
  explicit version needs a different step: a computable bound for the inverse of the linearised "hyperkähler triple"
  operator. An idea we did not check: on this background the triple problem may reduce, up to a small correction, to
  three copies of the scalar Laplacian, whose gap we already bound. *Status:* open as far as our dated search found
  (17 November 2026; arXiv, Zenodo, web search and the citers of Jiang 2025: no explicit constant uniform over bubble
  orientations). *Start here:* the approximant and its certified residual and curvature (Sections 2 and 4) carry over;
  the Stage 2 spectral constant of Section 1 is the scalar gap. *Ceiling:* explicit closeness bounds for every K3 metric
  near the Kummer point, in all 58 directions.
- **Other Kummer-type K3 surfaces.** The same assembly (certified residual and curvature, then a heat-kernel C^0 step and
  Yau's C^2 step) should apply whenever the correction obeys one scalar equation with a maximum principle and the bubble
  metric is explicit, for example the four-torus divided by a three-fold symmetry, whose bubbles are explicit too. We also
  noticed that the largest residual sits at the midpoints between neighbouring bubbles, a symmetric point of the lattice
  cell, which may recur in other such gluings. Neither was tested. *Status:* UNTESTED observation from this work.
  *Start here:* paper.md Sections 3-4, the covers in `code/`, and `code/rep/rep2/rep2.py` (where the largest residual is
  located). *Ceiling:* a second certified Kummer-type K3 family with explicit constants.

## How to cite

```
Moki & Julio (2026). A computer-certified closeness bound for the Kummer K3 surface of the Hurwitz lattice. Version 1.0.1. Zenodo. https://doi.org/10.5281/zenodo.24216647
```

The DOI always resolves to the newest archived version. Version 1.0.1 is 10.5281/zenodo.24318282; version 1.0 is 10.5281/zenodo.24216648. Machine-readable: [CITATION.cff](CITATION.cff). Text and data: CC BY 4.0 (`LICENSE`). Code: MIT (`LICENSE-CODE`).

v1.0.1: adds Open doors and figures; corrections dated 2026-11-17; no change to the certified results.

## Related projects

- [certified-page-instanton](https://github.com/Hashirama1337s/certified-page-instanton): a certified count for a compact Einstein 4-space: the Page instanton has exactly one unstable direction (DOI 10.5281/zenodo.24638248).
- [certified-evans-coleman](https://github.com/Hashirama1337s/certified-evans-coleman): a certified Evans-Coleman critical solution of radiation collapse, with exactly one growing spherical mode
- [certified-bowen-york-spin](https://github.com/Hashirama1337s/certified-bowen-york-spin): certified spin, mass and horizons of the Bowen-York spinning black-hole family
- [certified-chen-lebrun-weber](https://github.com/Hashirama1337s/certified-chen-lebrun-weber): a certified approximation of the Chen-LeBrun-Weber Einstein metric
- [large-d-gregory-laflamme](https://github.com/Hashirama1337s/large-d-gregory-laflamme): the Gregory-Laflamme threshold of a black string as an exact large-dimension series
- All projects: [the Moki & Julio lab map](https://github.com/Hashirama1337s)

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
