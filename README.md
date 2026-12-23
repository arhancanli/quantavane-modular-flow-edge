# Instantaneously geometric modular flow of a free scalar field needs an umbilic edge

**Arhan Canli** (Quantavane). Preprint, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Full title: *Instantaneously geometric modular flow of a free scalar field on a spacelike slice needs an umbilic edge in dimension D ≥ 4*.

## The question
Jensen, Sorce and Speranza ([arXiv:2306.01837](https://arxiv.org/abs/2306.01837), eq. (2.6), assumption A4 and Section 6.3) conjectured: if a vector field looks like a boost near the edge of a region, then the integral of the stress tensor along it, over one Cauchy slice, generates the modular flow of some state. They asked for a proof or a counterexample in a theory under control, and whether the extrinsic curvature of the edge matters.

## The answer for a free scalar field, spacelike slices, D ≥ 4
Everything is assumed smooth up to the edge.

**Theorem.** If the flow extends to the von Neumann algebra of the region, then the edge is totally umbilic (both second fundamental forms are multiples of the metric), whatever smooth local terms φ² and φπ are added to the generator. For the stress tensor with coupling ζ ≠ (D−2)/(4(D−1)), in particular the minimal one, the edge is totally geodesic.

**Corollary.** In Minkowski space there is no such state for any region whose compact smooth edge has a component that is not a round sphere, whatever improvement term is used. For the minimal stress tensor there is none for round balls either; there the conformal improvement term repairs the failure, as is known from Hislop and Longo.

**Theorem.** In the static patch of de Sitter space, D = 3 and 4, such states exist for many vector fields.

## Credit
- **Adam Helfer** found the obstruction inside the region: [gr-qc/9602060](https://arxiv.org/abs/gr-qc/9602060) (1996) and [hep-th/9908011](https://arxiv.org/abs/hep-th/9908011) (1999): Theorem 4, the conjecture stated after it, and Theorem 5 for the conformally coupled field, where the second fundamental form of the slice must be pure trace. Our Theorem 10(a) is this conjecture, and the extension of his Theorem 5, for the algebra of a subregion.
- Caminiti, Capeccia and Sorce ([arXiv:2604.19861](https://arxiv.org/abs/2604.19861)) announced that a normality criterion for Gaussian states can decide the question in free field theory. That is the route taken here.
- We have not found the condition at the edge in the literature (search of 23 and 24 December 2026).

## Why it is true
For the flow, the slice is a sudden change of the metric. A sudden change creates pairs of particles. Inside the region their number is finite only if the vector field solves Killing's equation projected to the slice. At the edge the changed metric has curvature (extrinsic curvature)/(distance), and each scale contributes the same amount in D = 4: the number of pairs diverges logarithmically. A φ² term creates pairs without a preferred direction, so it can only cancel a round edge.

## What it means, and what it does not
- The derivation "generalised entropy = entropy of the algebra" for general regions uses this state. For a free scalar and an edge that is not umbilic, this step is missing.
- It is **not** shown that the two entropies differ. The type of the crossed product algebra is not touched.
- **Not refuted:** the sentence of the same paper about arbitrary automorphism groups that look like a boost at the edge; states whose modular flow is only "approximately local" near a slice, the weaker form in which [arXiv:2607.20678](https://arxiv.org/abs/2607.20678) describes the conjecture; conformal fields in a ball.
- **Not treated:** interacting fields, gravitons, Maxwell and Dirac fields, null slices, data that are not smooth at the edge, D = 3 with a curved edge.

## Programs
The proofs do not depend on them. Python 3.9 or newer with numpy, scipy and sympy. Each needs a few seconds and ends with one line `RESULT ALL CHECKS PASSED`. Details are in `programs/README.txt`.

| Program | What it tests |
|---|---|
| `check_symbols.py` | the symbols of Lemma 9 and the curvature of the frozen metric at the edge, exactly |
| `check_edge.py` | the algebra of the edge theorem, exactly |
| `ball_waves.py` | the logarithm for the unit ball in D = 4, partial wave by partial wave, in floating point arithmetic |
| `edge_response.py` | the limit problem at the edge in D = 4, for round and other edges, in floating point arithmetic |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
