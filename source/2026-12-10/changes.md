# Proposed fixes to the filament paper, 10 December 2026

Each edit below was located exactly once in the .tex you sent (SHA-256 a9086c74…c7d4c8) and applied to make the revised copy beside this file. They are proposals until you accept them. Edits marked **your call** change what the paper claims; the rest correct, qualify or tidy. Nothing new is asserted that was not checked in the review or its scripts.

Not done here, because each needs something I can't supply honestly: a derivation of the bound M(ρ_c) in Proposition 4.3; the saddle's index in the full 3D problem; sources for Michell, Zajac, Eckhaus, Kato, Bogomol'nyi, Fenchel, Rellich–Kondrachov, Langer–Ambegaokar, the string method, Bell and Kochen–Specker (each would need resolving and reading before citing); publishing the audit script; the font.

## F1 (**your call**)

Review 3: F_C is a reduced model of PAM's Section 11 class (no caging or routing fields, no hard thickness, no burdens), so 'closure' and 'core' overstate it. Your scientific choice; other wordings are possible.

Before:

```latex
\title{\textbf{Topological Metastability and Variational Closure of an Abelian--Higgs Framed Filament}\\
\large A Constrained One-Substrate Mathematical Core for Archematrix Mechanics}
```

After:

```latex
\title{\textbf{Topological Metastability and Variational Existence for an Abelian--Higgs Framed Filament}\\
\large A Reduced One-Field Model Related to Archematrix Mechanics}
```

## F2

Review 2.8: the paper drops hard thickness rather than resolving it.

Before:

```latex
preserving reparametrisation invariance on a fixed Sobolev domain, and resolving the empty-interior regularity mismatch between $W^{2,2}$ curvature control and hard tube-thickness constraints.
```

After:

```latex
preserving reparametrisation invariance on a fixed Sobolev domain, and replacing the hard tube-thickness constraint, whose admissible set has empty interior in $W^{2,2}$, by the M\"obius self-repulsion energy.
```

## F3

Review 2.2: Proposition 4.3 is conditional on M(rho_c), which is not derived.

Before:

```latex
In the fixed-modulus limit $\lambda \to \infty$, a holomorphic Cauchy bound certifies explicit $W^{2,2}$ convex stability radii for $Lk \in \{-1, 0, +1\}$. Third (Theorem~\ref{thm:barrier}), we prove finite-barrier topological metastability:
```

After:

```latex
In the fixed-modulus limit $\lambda \to \infty$, a holomorphic Cauchy bound gives explicit $W^{2,2}$ convex stability radii for $Lk \in \{-1, 0, +1\}$, conditional on a bound on the complexified energy. Third (Theorem~\ref{thm:barrier}), we prove a finite-barrier lower bound:
```

## F4

Review 2.5 and 3: the optimised bound and the saddle are numerical; the index was counted among circles only; the audit script is not published, so 'reproducible' cannot be claimed yet.

Before:

```latex
must cross a global Bogomol'nyi--Fenchel energy barrier of at least $\Delta F \ge 0.919$ ($\Delta F \ge 1.407$ optimised), while a Newton-refined index-1 circular phase-slip saddle supplies an upper bound of $\Delta F = 2.448$, sandwiching the exact 3D mountain-pass barrier in $[1.407, 2.448]$. All analytical results are cross-checked by a reproducible, fail-closed numerical audit package.
```

After:

```latex
must cross a global Bogomol'nyi--Fenchel energy barrier of at least $\Delta F \ge 0.919$ ($\Delta F \ge 1.407$ after a numerical minimisation over the length), while a Newton-refined phase-slip saddle, of index~1 within the family of planar circular states, gives a numerical upper bound of $\Delta F = 2.448$, so that the 3D mountain-pass barrier lies in $[1.407, 2.448]$. The analytical results are cross-checked by a numerical audit.
```

## F5

Review 2.8: existence under hard thickness is standard; the empty interior obstructs second-variation analysis, not existence.

Before:

```latex
Close inspection of that earlier multi-field formulation reveals two technical obstructions that block variational closure.
```

After:

```latex
Close inspection of that earlier multi-field formulation reveals two technical obstructions to its local variational analysis.
```

## F6

Review 2.8: |d_s gamma| = 1 identically, so the intended expression is in the parameter u.

Before:

```latex
Second, writing filament tension as $\int_I |\partial_s \gamma|^2\,ds$ on a fixed interval $I$ breaks
```

After:

```latex
Second, writing filament tension as $\int_I |\partial_u \gamma|^2\,du$ on a fixed interval $I$ breaks
```

## F7

Follows F2 and F5.

Before:

```latex
In this paper we resolve both obstructions by passing to
```

After:

```latex
In this paper we avoid both obstructions by passing to
```

## F8

Review 2.2 and 2.5.

Before:

```latex
exact Eckhaus--Michell spectral decoupling (Theorem~\ref{thm:eckhaus_michell}), explicit $W^{2,2}$ local stability radii (Proposition~\ref{prop:cauchy}), and rigorous finite-barrier topological metastability between distinct linking sectors (Theorem~\ref{thm:barrier}).
```

After:

```latex
exact Eckhaus--Michell spectral decoupling (Theorem~\ref{thm:eckhaus_michell}), explicit $W^{2,2}$ local stability radii conditional on a bound on the complexified energy (Proposition~\ref{prop:cauchy}), and a lower bound on the energy barrier between distinct linking sectors (Theorem~\ref{thm:barrier}).
```

## F9

Review 2.8: T needs a non-vanishing derivative.

Before:

```latex
where $T(u) = \dot{\gamma}(u)/|\dot{\gamma}(u)|$ is the unit tangent vector (well-defined everywhere since
```

After:

```latex
where $\mathrm{Emb}(S^1, \mathbb{R}^3)$ denotes regular embeddings ($\dot{\gamma} \neq 0$), and $T(u) = \dot{\gamma}(u)/|\dot{\gamma}(u)|$ is the unit tangent vector (well-defined everywhere since
```

## F10 (**your call**)

Review 3: the identification is a choice, not a consequence. Your scientific choice.

Before:

```latex
Thus the intrinsic normal-bundle formulation automatically fixes the covariant phase coupling $q_\theta = 1$, removes local $SO(2)$ frame-gauge redundancy identically, and identifies the radial modulus $r = |v|$ with the amplitude/inversion degree of freedom.
```

After:

```latex
Thus the intrinsic normal-bundle formulation automatically fixes the covariant phase coupling $q_\theta = 1$ and removes local $SO(2)$ frame-gauge redundancy identically. We take the radial modulus $r = |v|$ as the amplitude/inversion degree of freedom; this is a modelling choice, and unlike a two-well inversion depth the modulus cannot change sign.
```

## F11

Review 2.8: the symmetry holds for every curve, since J = T x (.) is parallel for the normal connection.

Before:

```latex
as well as under global $U(1)$ normal-bundle rotations of $v$ when $\gamma$ is planar.
```

After:

```latex
as well as under global $U(1)$ rotations of $v$ in the normal plane, for every $\gamma$: rotation by a fixed angle commutes with $\nabla_s^\perp$.
```

## F12

Review 2.8.

Before:

```latex
Thus $\mathrm{Emb}(S^1, \mathbb{R}^3) \cap W^{2,2}(S^1; \mathbb{R}^3)$ is open in $W^{2,2}$, resolving the empty-interior obstruction of hard thickness.
```

After:

```latex
Thus $\mathrm{Emb}(S^1, \mathbb{R}^3) \cap W^{2,2}(S^1; \mathbb{R}^3)$ is open in $W^{2,2}$: embeddedness, unlike hard thickness, is an open condition.
```

## F13

Review 2.7: 'if and only if' holds only at alpha_ex = 0.

Before:

```latex
We therefore compute the exact spectrum at $\alpha_{\mathrm{ex}} = 0$, which serves as a rigorous lower bound for all $\alpha_{\mathrm{ex}} \ge 0$.
```

After:

```latex
We therefore compute the exact spectrum at $\alpha_{\mathrm{ex}} = 0$, which serves as a rigorous lower bound for all $\alpha_{\mathrm{ex}} \ge 0$. The criteria of Theorem~\ref{thm:eckhaus_michell} are therefore necessary and sufficient at $\alpha_{\mathrm{ex}} = 0$, and sufficient for every $\alpha_{\mathrm{ex}} > 0$.
```

## F14

Review 2.6: the edges of criteria (18) and (19), confirmed by the full Hessian (review run).

Before:

```latex
this creates a genuine re-entrant stability window $\lambda \in [3.953, 7.107]$ in which
```

After:

```latex
this creates a genuine re-entrant stability window $3.9478 < \lambda < 7.1152$ in which
```

## F15

Review 2.3: with this convention equation (24) is exactly the least ratio (review run, part 5); with unhalved coefficients it would be half. Please confirm it is the convention the audit script used.

Before:

```latex
equipped with the $W^{2,2}$-equivalent norm $\|\xi\|_{\mathcal{H}}^2 := \tilde{a}_0^2 + \sum_{n\ge 2} n^4(A_n^2 + B_n^2)$,
```

After:

```latex
equipped with the $W^{2,2}$-equivalent norm $\|\xi\|_{\mathcal{H}}^2 := \tilde{a}_0^2 + \sum_{n\ge 2} n^4(A_n^2 + B_n^2)$, where
\begin{equation}
\begin{aligned}
\tilde{u} &= \tilde{a}_0 + \sum_{n \ge 2}(a_n\cos n\phi + a_n'\sin n\phi), &
\tilde{w} &= \sum_{n\ge 2}(b_n\cos n\phi + b_n'\sin n\phi), \\
A_n^2 &:= \tfrac12(a_n^2 + a_n'^2), & B_n^2 &:= \tfrac12(b_n^2 + b_n'^2),
\end{aligned}
\end{equation}
```

## F16

Review 2.2: E was undefined. This reading (phase minimised out) is inferred from the last line of the proof; please confirm.

Before:

```latex
On $\mathcal{H}_\perp$, the exact $W^{2,2}$ coercivity constant of $D^2(E \circ \Xi)(0)$ is attained at $n = 2$:
```

After:

```latex
Write $E[\gamma] := \min_\theta F_{\mathrm{ring}}[\gamma, \theta]$, the minimum being taken in the linking class of $X_*^{(Lk)}$. On $\mathcal{H}_\perp$, the exact $W^{2,2}$ coercivity constant of $D^2(E \circ \Xi)(0)$ is attained at $n = 2$:
```

## F17

Review 2.2.

Before:

```latex
If $|E[\Xi(\zeta)] - E[\Xi(0)]| \le M(\rho_c)$ on this ball, then
```

After:

```latex
If $|E[\Xi(\zeta)] - E[\Xi(0)]| \le M(\rho_c)$ on this ball (a bound not derived here, on which the remaining statements are conditional), then
```

## F18

Review 2.2: the lift to F_ring in the last line is asserted, not proved.

Before:

```latex
\begin{proof}
Because $E\circ\Xi$ is holomorphic
```

After:

```latex
\begin{proof}[Sketch of proof]
Because $E\circ\Xi$ is holomorphic
```

## F19 (**your call**)

Review 2.4: strict local minimality is certified only in the fixed-modulus limit.

Before:

```latex
The three quotient-distinct circular equilibria $X_*^{(0)}$, $X_*^{(+1)}$, and $X_*^{(-1)}$ are linearly stable local minimisers of $F_C$ in $\mathcal{D}_F$ separated by a strictly positive, finite global energy barrier:
```

After:

```latex
The three quotient-distinct circular equilibria $X_*^{(0)}$, $X_*^{(+1)}$, and $X_*^{(-1)}$ are linearly stable critical points of $F_C$ in $\mathcal{D}_F$ separated by a strictly positive, finite global energy barrier:
```

## F20

Review 2.5; moved out of the display, which the longer words made too wide.

Before:

```latex
\ge 0.9188 > 0
\quad (\text{and } \ge 1.4067 \text{ after optimising over } L),
\end{equation}
```

After:

```latex
\ge 0.9188 > 0,
\end{equation}
and $\ge 1.4067$ after a numerical minimisation over the length $L$,
```

## F21

Review 2.5.

Before:

```latex
while there exists an explicit finite-energy circular phase-slip path whose peak energy above $X_*^{(\pm 1)}$ is $2.4476$.
```

After:

```latex
while a numerically computed finite-energy circular phase-slip path has peak energy $2.4476$ above $X_*^{(\pm 1)}$.
```

## F22

Review 2.5.

Before:

```latex
Minimising $\Delta_{\mathrm{geom}}(L) + \min_{r_* \in [0,1]} \max\{2\sqrt{10}(r_* - r_*^3/3), 5L(1-r_*^2)^2\}$ over all $L > 0$ sharpens the global 3D lower bound to $E_0 + 3.9811$ ($\Delta F \ge 1.4067$). Finally, the circular minimum-energy path computed in Section~\ref{sec:audit} connects $X_*^{(+1)}$ to $X_*^{(0)}$ across an exact index-1 saddle at $E_{\mathrm{sad}} = E_0 + 5.0220$ ($\Delta F = 2.4476$), proving finiteness of the barrier.
```

After:

```latex
Minimising $\Delta_{\mathrm{geom}}(L) + \min_{r_* \in [0,1]} \max\{2\sqrt{10}(r_* - r_*^3/3), 5L(1-r_*^2)^2\}$ numerically over $L > 0$ sharpens the global 3D lower bound to $E_0 + 3.9811$ ($\Delta F \ge 1.4067$). Finally, the circular minimum-energy path computed in Section~\ref{sec:audit} connects $X_*^{(+1)}$ to $X_*^{(0)}$ across a saddle at $E_{\mathrm{sad}} = E_0 + 5.0220$ ($\Delta F = 2.4476$), of index~1 within the family of planar circular states, which bounds the barrier above.
```

## F24 (**your call**)

Review 3.

Before:

```latex
While Theorems~\ref{thm:existence}--\ref{thm:barrier} close the static variational core of $F_C$, four
```

After:

```latex
While Theorems~\ref{thm:existence}--\ref{thm:barrier} settle existence and the stability of circular states for $F_C$, four
```

## F25

Review 2.8: the theorems constrain hidden-variable accounts of measurement statistics, not interference as such. Still uncited: a source for each theorem is needed.

Before:

```latex
\item \textbf{Quantum probability.} A classical configuration $(\gamma, v)$ in $\mathbb{R}^3$ carries definite local values; by Bell's theorem and Kochen--Specker contextuality, static energy basins cannot generate complex probability amplitudes, interference, or the Born rule without either quantising the filament or introducing a non-local pre-quantum dynamics.
```

After:

```latex
\item \textbf{Quantum probability.} A classical configuration $(\gamma, v)$ in $\mathbb{R}^3$ carries definite local values. Reproducing quantum statistics would require either quantising the filament or a dynamics outside the hypotheses of Bell's theorem and the Kochen--Specker theorem, locality and non-contextuality; static energy basins supply neither.
```

## F26

Review 2.8 and 5: typo 'Sections'; a working file name is drafting history.

Before:

```latex
All analytical claims in Sections~\ref{sec:stability} were independently audited by a self-contained Python verification script (\texttt{OptionC-Attempt2.py}, SHA-256 prefix \texttt{f767f6da})
```

After:

```latex
The analytical claims of Section~\ref{sec:stability} were checked by a self-contained Python verification script (SHA-256 prefix \texttt{f767f6da})
```

## F27

Review 2.2 and 5.

Before:

```latex
and exact evaluation of the holomorphic Cauchy bounds. All four fail-closed gates passed (\texttt{passed\_option\_c\_verification}).
```

After:

```latex
and evaluation of the holomorphic Cauchy bounds for the value of $M(\rho_c)$ it uses. All four fail-closed gates passed.
```

## F28

Review 5: tables split the reference list.

Before:

```latex
\begin{table}[h]
\centering
\caption{Test 1:
```

After:

```latex
\begin{table}[!htbp]
\centering
\caption{Test 1:
```

## F29

Review 5.

Before:

```latex
\begin{table}[h]
\centering
\caption{Tests 2--4:
```

After:

```latex
\begin{table}[!htbp]
\centering
\caption{Tests 2--4:
```

## F30

Review 2.7.

Before:

```latex
$Lk$ & $R_*$ & $r_0$ & $E_{Lk}$ ($\alpha_{\mathrm{ex}}=0$) & Min $n=2$ Schur eig. & Stable at $\lambda=20$ \\
```

After:

```latex
$Lk$ & $R_*$ & $r_0$ & $E_{Lk}$ ($\alpha_{\mathrm{ex}}=0$) & Min $n=2$ Schur eig. & Stable at $\lambda=20$, $\alpha_{\mathrm{ex}}=0$ \\
```

## F31

Review 2.2 and 2.6.

Before:

```latex
and Proposition~\ref{prop:cauchy} $W^{2,2}$ Cauchy certificates ($\rho_c = 0.15$, fixed-modulus limit $\lambda \to \infty$).}
```

After:

```latex
and Proposition~\ref{prop:cauchy} $W^{2,2}$ Cauchy certificates ($\rho_c = 0.15$, fixed-modulus limit $\lambda \to \infty$, conditional on the value of $M(\rho_c)$ used by the script). Window edges are exact solutions of~\eqref{eq:eckhaus}, \eqref{eq:michell} and $\mathrm{disc} = 0$, rounded.}
```

## F32

Review 5: Table 2 ran past the right margin; wrapped columns, set ragged right.

Before:

```latex
\begin{tabular}{@{}ll@{}}
```

After:

```latex
\begin{tabular}{@{}>{\raggedright\arraybackslash}p{0.34\textwidth}>{\raggedright\arraybackslash}p{0.62\textwidth}@{}}
```

## F33

Review 2.6.

Before:

```latex
Exists $\lambda \ge 1.507$; stable $\lambda \ge 1.787$
```

After:

```latex
Exists $\lambda > 1.5$; stable $\lambda > 1.786$
```

## F34

Review 2.6.

Before:

```latex
Exists $\lambda \ge 3.843$; stable $\lambda \in [3.953, 7.107]$
```

After:

```latex
Exists $\lambda > 3.84$; stable $3.948 < \lambda < 7.115$
```

## F35

Review 2.6.

Before:

```latex
Exists $\lambda \ge 4.861$;
```

After:

```latex
Exists $\lambda > 4.86$;
```

## F36

Review 2.5.

Before:

```latex
3D lower bound, optimised (Test 3)
```

After:

```latex
3D lower bound, numerically optimised (Test 3)
```

## F37

Review 2.5.

Before:

```latex
Exact circular saddle (Test 3)
```

After:

```latex
Circular saddle (Test 3)
```

## F38

Review 2.5.

Before:

```latex
Saddle Morse index (Test 3) & $\|\nabla F\|_\infty = 6.60\times 10^{-14}$; $1$ neg.
```

After:

```latex
Saddle Morse index among circular states (Test 3) & $\|\nabla F\|_\infty = 6.60\times 10^{-14}$; $1$ neg.
```

## F39

Review 5: keeps the floats out of the reference list.

Before:

```latex
\begin{thebibliography}{9}
```

After:

```latex
\clearpage
\begin{thebibliography}{9}
```

## D-Artin1947

Review 4: DOI as recorded resolving in PAM's registers/references.csv.

Before:

```latex
(1947), 101--126.
```

After:

```latex
(1947), 101--126. \href{https://doi.org/10.2307/1969218}{doi:10.2307/1969218}
```

## D-Birman2007

Review 4: DOI as recorded resolving in PAM's registers/references.csv.

Before:

```latex
(2007), 746--776.
```

After:

```latex
(2007), 746--776. \href{https://doi.org/10.1016/j.jalgebra.2007.02.002}{doi:10.1016/j.jalgebra.2007.02.002}
```

## D-Calugareanu1961

Review 4: DOI as recorded resolving in PAM's registers/references.csv.

Before:

```latex
(1961), 588--625.
```

After:

```latex
(1961), 588--625. \href{https://doi.org/10.21136/CMJ.1961.100486}{doi:10.21136/CMJ.1961.100486}
```

## D-Freedman1994

Review 4: DOI as recorded resolving in PAM's registers/references.csv.

Before:

```latex
(1994), 1--50.
```

After:

```latex
(1994), 1--50. \href{https://doi.org/10.2307/2946626}{doi:10.2307/2946626}
```

## D-Fuller1971

Review 4: DOI as recorded resolving in PAM's registers/references.csv.

Before:

```latex
(1971), 815--819.
```

After:

```latex
(1971), 815--819. \href{https://doi.org/10.1073/pnas.68.4.815}{doi:10.1073/pnas.68.4.815}
```

## D-vonderMosel1999

Review 4: DOI as recorded resolving in PAM's registers/references.csv.

Before:

```latex
(1999), 137--166.
```

After:

```latex
(1999), 137--166. \href{https://doi.org/10.1016/S0294-1449(99)80010-9}{doi:10.1016/S0294-1449(99)80010-9}
```

## D-White1969

Review 4: DOI as recorded resolving in PAM's registers/references.csv.

Before:

```latex
(1969), 693--728.
```

After:

```latex
(1969), 693--728. \href{https://doi.org/10.2307/2373348}{doi:10.2307/2373348}
```

## F40

Presentation: display (23) ran past the right margin; split over two lines, nothing else changed.

Before:

```latex
\mathcal{H}_\perp = \left\{ \xi = (\tilde{u}, \tilde{w}) \in W^{2,2}(S^1)^2 : \int_0^{2\pi}\!\tilde{u}\cos\phi = \int_0^{2\pi}\!\tilde{u}\sin\phi = \int_0^{2\pi}\!\tilde{w} = \int_0^{2\pi}\!\tilde{w}\cos\phi = \int_0^{2\pi}\!\tilde{w}\sin\phi = 0 \right\},
```

After:

```latex
\begin{aligned}
\mathcal{H}_\perp = \Big\{ \xi = (\tilde{u}, \tilde{w}) \in W^{2,2}(S^1)^2 :\; & \int_0^{2\pi}\!\tilde{u}\cos\phi = \int_0^{2\pi}\!\tilde{u}\sin\phi = 0, \\
& \int_0^{2\pi}\!\tilde{w} = \int_0^{2\pi}\!\tilde{w}\cos\phi = \int_0^{2\pi}\!\tilde{w}\sin\phi = 0 \Big\},
\end{aligned}
```

## F41

Needed by F32.

Before:

```latex
\usepackage{booktabs}
```

After:

```latex
\usepackage{booktabs, array}
```
