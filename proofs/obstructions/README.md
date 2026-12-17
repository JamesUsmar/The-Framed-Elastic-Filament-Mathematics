# The four open obstructions of Section 6: what can and cannot be done

On 14 December 2026 James asked for the four obstructions of Section 6 to be solved. This directory records the attempt. Each obstruction was attempted by one AI session and then attacked by a second, which re-derived the key steps with fresh code, reran every script and corrected or downgraded what did not hold. Both passes are Claude's; no person has checked any of it. On 15 December 2026 James answered “Yes, all four items” to rewriting Section 6, and the section now carries the wordings below as narrowed by a further check against the notes: hypotheses were attached to the convergence, CHSH-threshold, fourth-order and instability statements; “no growing mode” became “no exponentially growing mode”; “purely repulsive” became “positive interaction energy”; the claim that a charge unit would need added structure became “not shown to supply either”; the per-strand conclusion was limited to the two kinds of confinement rule the note covers; and the sentence on numerical comparisons was replaced by one on rules that stipulate N = 3. The wordings below are kept as they were proposed.

**In one paragraph.** None of the four is solved in the sense of bridging to established physics, and for three of them part of the reason is now a proved statement, not a gap. Dynamics: a law of motion can be written down and has good proved properties near the circles, but F_C does not choose it. Quantum probability: no local classical completion of F_C can reach the quantum correlations (the CHSH bound, proved in the note); quantising is possible only as an added postulate. Lorentzian geometry: a Poincaré-invariant action with F_C as its static limit can be written down, but it is added structure, the Möbius term does not fit it, and under the simplest such action the circles of Section 4 are linearly unstable. N = 3 and charge: for the natural several-strand extension the energy per strand never favours three strands, and F_C defines neither a charge unit nor an electromagnetic coupling.

Each subdirectory has `note.md` (statements, proofs, the status of every claim, what is not shown), the scripts with their logs, and `verify/` with the second pass's independent code.

## 1. Dynamics

Directory: `1-dynamics/`.

**What stands after verification.**

The attempt survives adversarial checking: I found no error of substance. Independent code reproduced every formula and number, and `dynamics.py` reran to an identical `run.txt`.

What stands, all at alpha_ex = 0, alpha = 1/2, lambda = 20, Lk = 0, +-1:
- **Proved:** F_C alone leaves the law undetermined (non-uniqueness, not a no-go theorem). The first variation, the dissipation identity, the Lagrangian equations and four conservation laws hold for smooth solutions, whose existence is not shown.
- **Computer-assisted:** the linearisation at the circles has only decaying or oscillating modes plus six symmetry modes. I strengthened the rate claim: sigma_* = 0.4996381349 is now shown at n = 0 for every n by interval arithmetic.
- **Theorem 5** (convergence to a displaced circle) holds as written, but only for an added, non-local, chart-bound law, and no person has checked it.

Still not shown: existence for the L2 gradient flow and the Lagrangian equations, anything for alpha_ex > 0 (the Möbius claims are conditional and unchecked), and anything away from the circles.

I corrected a harmless sign slip, a rounding ("4%" is 4.1%), a false git statement and several status wordings, and narrowed the proposed paper wording. Whether it enters the paper is James's decision.

Everything is in /home/claude/abelian-higgs-framed-filament/proofs/obstructions/1-dynamics/ (note.md, verify/).

**Proposed wording for the item of Section 6 (as proposed on 14 December 2026).**

\textbf{Dynamics.} $F_C$ scores static shapes and does not itself select a time-evolution law: a dissipative law needs a metric on the space of filaments and a conservative law a kinetic energy, and either is added structure that is not unique. With such a choice a law can be written down. At $\alpha_{\mathrm{ex}} = 0$ and for one such choice, a reparametrisation-invariant $L^2$ form with two added constants, $F_C$ decreases along any smooth solution of the gradient flow; energy, momentum, angular momentum and a $U(1)$ charge are constant along any smooth solution of the Lagrangian law; and the linearisation of each law at the circles $X_*^{(0)}$, $X_*^{(\pm 1)}$ of Theorem~\ref{thm:barrier} has no growing mode: apart from the six symmetry modes, every mode decays under the first and oscillates under the second (computer-assisted, as Proposition~\ref{prop:localmin}). For a gradient flow in a non-local energy-space metric tied to the chart of Proposition~\ref{prop:localmin}, shapes near these circles converge exponentially to a displaced circle (a computer-assisted proof is recorded with the paper's code). Existence of solutions of the $L^2$ gradient flow and of the Lagrangian equations, the case $\alpha_{\mathrm{ex}} > 0$, any dynamics away from the circles, and a principle that would single out one law remain open.

## 2. Quantum probability

Directory: `2-quantum/`.

**What stands after verification.**

Obstruction 2 is not solved, and the attempt did not claim it was. After verification this stands.

Proved, self-contained: the CHSH bound |S| ≤ 2 for any local, measurement-independent, factorising completion on any classical state space; the sharp bound |S| ≤ 2 + 2(ε_A + ε_B); the preparability-signalling proposition; the Peres–Mermin four-level contradiction; a classical model for one spin-1/2.

Conditional on three added postulates (a kinetic term, a Lagrangian, ħ), none supplied by F_C: the mass matrix, the normal-mode frequencies, the inertias, a divergent zero-point sum with a logarithm, and one path's action S ≈ 3.75. I reproduced all these numbers with independent code.

Two real errors were corrected. The √2 − 1 threshold was misstated in the note and the proposed wording: it belongs to 2√2, summed over both stations. The claim that the Möbius term cannot be a relevant non-locality was overclaimed: only "static energy of one curve" is established.

Still not shown: any classical non-local dynamics reproducing quantum statistics; positivity of S; renormalisability; exclusion of half-integer spin; anything at α_ex > 0 beyond a lower bound. Theorem 4.4 and the quantum collective Hamiltonian were not re-derived. No person has checked either pass.

**Proposed wording for the item of Section 6 (as proposed on 14 December 2026).**

Quantum probability. A classical configuration (γ, v) in R^3 carries definite local values, and F_C supplies no dynamics, no probability measure on configurations and no notion of a measurement setting or outcome, so by itself it yields no statistics at all. A local classical completion cannot yield the quantum ones: whatever dynamics and whatever probability measure on configurations are added to F_C, if each outcome is a function of the configuration, of the local setting and of local independent noise, and the settings are chosen independently of the configuration, then the CHSH combination of correlations satisfies |S| ≤ 2, whereas the quantum target is 2√2; reaching that value requires the far settings to change the near outcomes by at least √2 − 1 in mean, added over the two stations. The Möbius term of F_C is non-local only as a static energy of one curve and by itself supplies no such dependence. The filament can instead be quantised, but only by adding a kinetic term, a Lagrangian and a constant ħ, none of which F_C provides; that postulates quantum probability and does not derive it.

Shorter alternative (changes only the last clause of the present item): "… locality and non-contextuality; static energy basins supply neither, and by the CHSH bound no local classical completion of them with freely chosen settings reaches the quantum value."

Notes for the author's decision. (1) The earlier closing clause on the divergent zero-point energy and the tunnelling action is removed: it holds only for one chosen kinetic term, in harmonic order and at α_ex = 0, and would need a remark stating those conditions. (2) The bound is proved in the note, not in the paper, so the wording needs either the short proofs of Theorems A1 and A2 in the paper or references for them; no reference was looked up or DOI resolved. (3) 2, 2√2 and √2 − 1 stay as exact symbols; no computed number from Part B is quoted.

## 3. Emergent Lorentzian geometry

Directory: `3-lorentz/`.

**What stands after verification.**

Obstruction 3 stands; nothing Lorentzian or gravitational is derived from F_C. I tried to break the attempt and its mathematics survived: every number reproduced, and the surprising result (the circles are unstable under the covariant action) was confirmed by an independent derivation with different code and a different chart, by a hand calculation of the breathing mode, and by rigorous ball arithmetic.

What truly stands:
- **Added structure only:** the covariant action (A1) is a modelling choice; under it E² = p² + M² holds for a boosted circle (proved for (A1)).
- **Möbius term:** the slice-wise term is not boost invariant (proved); no replacement exists yet.
- **Fourth order, negative energy:** forced for any local invariant lift, but only in the linearisation about a straight filament (proved after I repaired a gap in the proof).
- **Instability:** Lk = 0 for all coefficients (proved); Lk = ±1 at the paper's parameters for n = 0 and 2..200 (computer-assisted).
- **Einstein's equations:** not obtainable from F_C as written; this is by inspection, not a no-go theorem.

Overclaims corrected in note.md: C7's "linearly stable, proved", the generality of A4, and two phrases of the proposed wording. Both sessions are the same AI model; no person has checked any of it.

**Proposed wording for the item of Section 6 (as proposed on 14 December 2026).**

Emergent Lorentzian geometry. $F_C$ is defined on a static Euclidean arena $\mathbb{R}^3$ and contains no time, no limiting speed and no metric degree of freedom. A Poincaré-invariant worldsheet action whose static configurations have action $-\int dt\,F_C$ (at $\alpha_{\mathrm{ex}} = 0$) can be written down, and under it a static energy is the rest energy of a boosted solution, $E^2 = |p|^2 + M^2$; but this is an added structure and not a consequence of $F_C$: it is not unique, its speed is a free constant, the Möbius term evaluated on time slices is not boost invariant and no invariant replacement for it is constructed, and with $\alpha_K > 0$ the linearisation of any such local action about a straight filament is of fourth order in time with a negative-energy branch, the circular states of Section 4 being, at the parameters used there, linearly unstable solutions of the simplest such action. Passing to a $(3+1)$-dimensional Lorentzian manifold with Einstein's field equations would further require a metric field and a source–geometry response law; $F_C$ has neither, and none is obtained here.

(This is a proposal for James to decide; it changes what the paper says. No person has checked the supporting note.)

**Einstein's route (15 December 2026).** `3-lorentz/einstein-route.md` assesses whether Einstein's own route to the field equations is an avenue. It reframes the finding as a conditional target statement and does not change it.

## 4. N = 3 selection and charge normalisation

Directory: `4-n3-charge/`.

**What stands after verification.**

The attempt is sound in its mathematics and numbers: I found no algebra or sign error, and all three scripts reproduce run.txt exactly. Its faults were of scope and wording, and I corrected them in note.md.

What stands after verification:
- **Proved:** the scaling law and the three invariant parameter combinations; the U(1) symmetry is global; no connection or field strength on a strand; the Lk = 0 circle is the global minimiser (given Fenchel and E_M >= 4).
- **Proved for one modelling choice (Definition B):** energy per strand is least at N = 1 when the free circle is admitted, and never decreases with N under any hereditary rule (B1', added by me). So no packing gap selects N = 3 by that criterion for that extension.
- **Proved for all N:** epsilon_N^(N-1) = delta_N^N (Lemma C3, added by me).
- **Computed only:** the tables for rules T, H, Q and L, as upper bounds within ansatz families.
- **Not shown:** whether F_C selects N = 3 under another extension, another criterion, or as one strand passing several times through a chamber; any necessity claim about what a charge unit would require.

The charge result is a proved absence in F_C as written, not a no-go theorem. No person has checked either pass; cited theorems are from memory.

**Proposed wording for the item of Section 6 (as proposed on 14 December 2026).**

\textbf{$N = 3$ selection and charge normalisation.} If $F_C$ is extended to several separate closed strands by its own terms alone (the M\"obius energy of their union, a modelling choice that adds no coefficient), the interaction between strands is purely repulsive. The energy per strand is then least for a single strand under every confinement that admits the free circle, and never decreases with $N$ under any confinement rule that still holds when a strand is removed; so for this extension no packing gap selects $N = 3$ by least energy per strand. Numerical comparisons of $N = 1,\dots,6$ strands within restricted families of shapes returned $N = 3$ only where the rule stipulates it. Whether another extension, another criterion, or a single strand passing several times through a chamber behaves differently is open. Independently, $F_C$ fixes only quantities unchanged by a change of the units of length and energy: in any physical reading one length and one energy scale are free, its $U(1)$ symmetry is global, and it contains no gauge field and, in the extension above, no interaction between strands that depends on the phase. It therefore defines neither an elementary charge unit $e_0$ nor an electromagnetic coupling constant; either would have to be supplied by added structure, beyond the dynamics and quantisation of items 1 and 2.

## The frame of the chart (17 December 2026)

On 17 December 2026 James chose the frame $e_1 = e_2 \times T$ for the paper's chart, so that $(e_1, e_2, T)$ is right-handed, $e_1$ points to the centre of the circle and Lk is the usual Gauss linking number of the curve with its push-off along $v$. The paper, `filament/`, `figures/` and `proofs/local-minimality/` use that frame from that day.

The scripts and notes of this directory were written before that choice and are kept as they were run. They use the mirror-image frame $e_1 = T \times e_2$ (`1-dynamics/geometry.py`, `1-dynamics/verify/`, `2-quantum/verify/verify_b_modes.py`, `3-lorentz/c_fluctuations.py`, `3-lorentz/verify/v_independent.py`). In that frame a field with $\theta = \mathrm{Lk}\,\varphi$ is the same framed curve as one with $\theta = \pi - \mathrm{Lk}\,\varphi$ in the paper's frame, so a state these records label Lk is the state the paper now labels $-$Lk, and an entry of a Hessian that couples the binormal displacement $w$ to another coordinate has the opposite sign.

No statement of Section 6 is affected. The reflection $z \mapsto -z$ leaves $F_C$ unchanged and exchanges the states Lk and $-$Lk, and every statement taken from these records is made for Lk $= 0$, for both of Lk $= \pm 1$, or for every Lk. This is inferred from that symmetry; the scripts were not run again in the paper's frame.
