# Shapes after the circle buckles: a numerical exploration (20 December 2026)

The author asked on 20 December 2026 for the shapes that the circles of Theorem 4.1 give way to, when they fail the Michell test, to be computed for F_C, and for his original toy to be read against the paper. He chose “Yes, all three stages” on the plan that followed: build a computer model of F_C and check it against Theorem 4.1, follow the shapes that leave the circle with Lk = 2, and compare the two shapes open to the circle with Lk = 3.

Nothing in the paper changes. This is **numerical exploration of a discretisation, not proof**. Where a sentence below rests on a run, the run is `explorations/buckled_shapes.py` on the commit recorded in each JSON file of `explorations/2026-12-20-buckled-shapes/`; the code is `filament/buckled.py`, and `tests/test_buckled.py` makes each of its guards fail. The runs were made on commit dc1277d, the thresholds on 074fe37, which differs from it only in this record; where a file says `dc1277d+dirty`, the one uncommitted file at the time was this record, not the code. Every part was run twice, once before the code was committed and once after, and gave the same numbers.

## The toy

The assessment of the toy is in the plan of 20 December 2026 (Claude Doc “Shapes after the circle buckles: the toy and a costed plan”). In short: its shapes come from about thirty open ribbons clamped to two hubs, squeezed and twisted by hand, with fixed lengths, bending one way only, contact and friction between the ribbons; F_C is one closed loop with none of these. What carries over is that a ribbon is a framed curve, that twist turns into writhe, and that the twisted lantern is, as a braid, the cage of Proposition 5.1. The words on the photographs (pion, monopole, dipole, spin state) are not claims the paper can make. The computation below is about F_C alone.

## The model, and its check against Theorem 4.1

A closed polygon of N vertices carries the field on its edges, as a complex number in a frame carried from edge to edge by parallel transport, so that the writhe enters through the frame's turn round the loop. All five terms of equation (4) are discretised; the Möbius energy is measured on the curve of circular arcs through the edge midpoints, which makes a regular polygon give exactly 4 and makes the sum converge at second order (`tests/test_buckled.py`). The writhe is computed exactly for the polygon, segment by segment, so Wr + Tw stays at its integer to rounding while the loop does not cross itself and the field does not vanish. Gradients and Hessians come from automatic differentiation (JAX).

The polygon circles reproduce Theorem 4.1. With α_T = α_K = α_θ = 0.5 (the paper's values) the edges of the Lk = 2 stability window, found where the polygon circle's Hessian gains a downhill direction, are:

| Repulsion α_ex | Lower edge, N = 64, 128, extrapolated | Upper edge, N = 64, 128, extrapolated | Upper edge from the theorem |
| --- | --- | --- | --- |
| 0 | 3.9447, 3.9470, 3.9478 | 7.410, 7.186, 7.111 | 7.115 |
| 0.02 | 3.9447, 3.9470, 3.9478 | 10.759, 10.206, 10.021 | 10.035 |
| 0.04 | 3.9447, 3.9470, 3.9478 | 23.96, 20.96, 19.96 | 20.13 |

The lower edge from the theorem is 3.9478 (`results/circle.json`). The upper edge from the theorem is the root of criterion (eq. michell) with h = πR α_ex / 3. The extrapolation assumes an error falling as 1/N², which the Möbius test supports. The agreement with self-repulsion switched on is an independent check, by a different route, of the Hessian of E_M in Appendix A of the paper. At λ = 20 with no repulsion the circles with Lk = 0 and 1 have no downhill direction, Lk = 2 has two (the mode n = 2 and its turned copy) and Lk = 3 has four at N = 128 (modes n = 2 and n = 3), confirming the arithmetic of the plan that for Lk = 3 the mode n = 3 is also unstable, by a small margin. At N = 64 the discretisation error hides that margin (two downhill directions): the conclusion needs N = 128 or more. For the circle with Lk = 3 at λ = 20, the repulsion above which each mode is stable is, at N = 128, 256 and extrapolated, 0.17383, 0.17421, 0.174343 for n = 2 and 0.00296, 0.00392, 0.004239 for n = 3, against 0.174343 and 0.004239 from the theorem.

The numbers of vertices, the values α_ex = 0.02 and 0.04 (both below 0.0567, above which the Lk = 2 circle has no upper loss of stability, Remark 4.2) and the size of the first nudge off a circle are Claude's choices for the exploration, not the author's values.

## Stage B: the circle with Lk = 2

**It gives way suddenly, not gently.** The family of shapes that leaves the circle at the top of its window exists for λ *below* the threshold, where the circle is still stable, and each of its shapes has one downhill direction: these are mountain passes between the stable circle and something lower. Near the threshold λ − λ_c ≈ c A², A being the largest distance of the loop from the circle's plane, with c ≈ −15 (α_ex = 0), −23 (0.02) and −63 (0.04) at N = 128 (`onset.json`). In the language of bifurcation theory this is a subcritical pitchfork, at all three strengths of repulsion. So once λ passes the threshold no nearby buckled shape takes over from the circle: the loop must move a long way. This is the abrupt loss that Goriely (2006) describes for the classical twisted ring, now seen for F_C.

**The height of the pass.** Followed down through the window at α_ex = 0 (`saddles.json`), the passes lie above the circle's energy by about 0.0001 at λ = 7.0, 0.007 at λ = 6.0, 0.035 at λ = 5.0 and 0.098 at λ = 4.2 (N = 128; N = 64 agrees to about 10%, partly because its threshold is shifted). Their writhe grows from 0 to about 0.2. They are saddle-shaped rings, bent out of the plane in the pattern of the mode n = 2. The family continues below the bottom of the window and below λ = 3.84, where the circle itself no longer exists; it was not followed further.

**Where it goes.** Starting from the unstable circle nudged along its unstable mode, the energy was lowered step by step until it stopped (`descents/`). Lowering the energy is not a law of motion, and where it ends depends on where it starts; it shows one low place in the landscape that the circle can reach downhill, not the shape a moving filament would take.

| Case (N = 128) | How it ended | Energy, from the circle's | Wr, Tw | Least distance of the loop from itself |
| --- | --- | --- | --- | --- |
| λ = 20, α_ex = 0.02 | a critical point with no downhill direction (a local minimum) | 13.119, from 14.013 | 1.092, 0.908 | 0.188 |
| λ = 25, α_ex = 0.04 (at λ = 20 this circle is stable) | a local minimum | 13.805, from 14.118 | 0.911, 1.089 | 0.496 |
| λ = 20, α_ex = 0 | the loop touched itself, the edge of the domain of F_C | 12.580 at contact, from 13.933 | 0.988, 1.012 | below 0.02 |

In all three the loop folds into a **figure of eight**: one strand passes over the other at the centre, and about one of the two turns of twist has become writhe. With repulsion the two strands are held apart, further for the stronger repulsion; without it nothing in F_C stops them meeting, and the descent stops where they touch, which is where Goriely's sequence of shapes for the classical ring also ends. A shape at contact is not a critical point, and its energy is not a minimum.

## Stage C: the circle with Lk = 3 at λ = 20

This circle is unstable to two modes at once only for weak repulsion (below about α_ex = 0.004, by the arithmetic of criterion (eq. michell)), so the two were compared at α_ex = 0 and 0.002, and the mode n = 2 alone at 0.02.

| Case (N = 128) | How it ended | Energy, from the circle's | Wr, Tw |
| --- | --- | --- | --- |
| n = 2, α_ex = 0 | contact | 16.944, from 19.658 | 0.964, 2.036 |
| n = 3, α_ex = 0 | contact | 16.878, from 19.658 | 1.007, 1.993 |
| n = 2, α_ex = 0.002 | contact | 14.604, from 19.666 | 1.976, 1.025 |
| n = 3, α_ex = 0.002 | contact | 15.059, from 19.666 | 1.632, 1.368 |
| n = 2, α_ex = 0.02 | still creeping after 4000 steps, its least distance from itself steady near 0.16 | 15.940, from 19.738 | 1.971, 1.029 |

With no repulsion both modes reach contact at a figure of eight with about one unit of writhe, at nearly the same energy. With weak repulsion the strands meet and then slide along one another and twist round each other over a stretch at the centre, converting nearly two of the three turns into writhe before the least distance falls below 0.02; the route that began along n = 2 ends lower than the one that began along n = 3. With α_ex = 0.02 only the mode n = 2 is open; the route from it reached a figure of eight with nearly two units of writhe, its strands held about 0.16 apart, and was still lowering its energy very slowly when it was stopped, so it is not counted as a critical point. Which of the two a moving filament would follow is not decided by F_C, which fixes no law of motion (Remark 4.2 and Section 6.1); these runs show only that both routes lead to coiled figures of eight.

## Correction (21 December 2026): the Lk = 3 runs are poorly resolved

Checking the shape files before rendering them found what the guards of the descents did not look for: the edges of the polygon had stopped being nearly equal in some runs. In the run with n = 2 and α_ex = 0.02 two neighbouring vertices coincide (one edge has collapsed to under 1e-10), so its numbers in the table above (energy 15.940, Wr 1.971) cannot be trusted, and “still creeping” was a vertex sliding into its neighbour rather than the shape settling. In the two runs at α_ex = 0 the shortest edge is 7% and 9% of the mean; at α_ex = 0.002 it is 40% and 49%. The figures of eight with about one and nearly two units of writhe are therefore indicated, not established, for Lk = 3. The runs with Lk = 2, on which the sentence of Remark 4.2 rests, keep their edges between 97% and 110% of the mean at α_ex = 0.02 and 0.04, and between 49% and 119% at α_ex = 0, where the descent ends at contact. The spacing penalty would have to be stronger, or the polygon re-spaced during the descent, before the Lk = 3 runs could be relied on; that has not been done.

## What this supports, and what it does not

It supports, as numerical exploration at N = 128 with the checks above: that at the paper's coefficients the circle with Lk = 2 loses stability abruptly at the top of its window, with or without the repulsion strengths tried; that the shapes between the stable circle and buckling are saddle-shaped mountain passes whose height falls to zero at the threshold; and that lowering the energy from the unstable circles leads to figures of eight, in which about one turn of twist has become writhe, held apart by repulsion where there is some and touching otherwise.

It does not support: any statement of proof; any statement of which shape a filament takes in time; any claim about the toy, which is a different mechanical system; or any claim about physics. The shapes found by lowering the energy are those found from one nudge each; other low shapes may exist. The descents that ended at contact say what happens at the edge of the domain, not beyond it. Discretisation error at N = 128 is about 1% in the thresholds and is not estimated for the shapes beyond the comparison at N = 64 of the passes.

## In the paper

On 21 December 2026 the author asked for one sentence on these results for the paper, and chose “Add the sentence as written” on a decision card (row S1 of `registers/decisions.csv`). It ends Remark 4.2:

> A numerical exploration of a discretisation of $F_C$ at these coefficients, which is a computation and not a proof, finds this pattern for $X_*^{(2)}$: it loses stability abruptly at the upper end of its window, and lowering the energy from it beyond that end leads towards a figure-of-eight loop in which part of the twist has become writhe (`explorations/buckled_shapes.py` in the code that builds this paper).

It rests on `onset.json` (the branch bends back into the window at α_ex = 0, 0.02 and 0.04) and on the three Lk = 2 descents of `descents.json` (Wr between 0.91 and 1.09). “Towards” is there because without self-repulsion the descent ends at self-contact, not at a critical point. `tests/test_buckled_sentence.py` holds the words and those facts.

On 21 December 2026 he chose to add the settled loop at α_ex = 0.02 as Figure 12, after Figure 11, and signed off its caption and pointing sentence as written (row G1). The figure reads `results/buckled_shape.json`, which `filament/buckled_shape.py` checks against the exploration: the edges stay between 97% and 110% of the mean, the field's modulus above 0.99, and the twist and the exact writhe recomputed agree with the record to 1e-6.

## Files

- `filament/buckled.py`: the discretised F_C, continuation, descent and the guards.
- `explorations/buckled_shapes.py`: the runs, in four parts; `requirements-explore.txt` adds JAX.
- `explorations/2026-12-20-buckled-shapes/`: `thresholds.json`, `onset.json`, `saddles.json`, `descents/` and `shapes/`, the vertices and field of every final shape, from which pictures can be rendered on the author's PC if he wants them.
- `tests/test_buckled.py`.
- `explorations/render_buckled_shapes.py`: photographs five of the end shapes in Blender on the author's PC (all but the collapsed run), as a tube with the field as a ribbon, into `explorations/2026-12-20-buckled-shapes/renders/` with a record of each picture; `tests/test_render_buckled.py` makes each of its guards fail.
- `explorations/model_buckled_loop.py`: a smooth model of the loop of Figure 12 (the periodic cubic spline through its 128 vertices, eight points to an edge, and the computed field carried along it), saved as a Blender scene on a turntable in `explorations/2026-12-20-buckled-shapes/model/` with pictures from five sides and a turntable picture, made on the author's PC after he asked on 21 December 2026 whether a place in Figure 12 shows a “twist in twist”. Its guards show the smoothing moves the curve by less than a twentieth of the tube's radius and keeps the writhe (1.0920) and twist (0.9080) recorded to within 4 × 10⁻⁵, adding up to 2; `tests/test_model_buckled.py` makes each fail. It changes nothing in the paper.
