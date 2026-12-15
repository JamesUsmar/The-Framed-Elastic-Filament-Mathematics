# Obstruction 1 (dynamics): what can be defined, what is proved, and what stays open

Section 6, item 1 of the paper says: “The functional $F_C$ scores static shapes and supplies no conservative or dissipative time-evolution law.” This note is an attempt to remove as much of that obstruction as can honestly be removed. It is Claude's work of 14 December 2026; no person has checked it. Nothing in the paper is changed by it. Whether any of it enters the paper is James's decision.

**Verification pass (same day, a second Claude session acting as adversarial verifier; still no person).** The formulas, the linearisation, the numbers and Step 1 of Theorem 5 were re-derived with fresh code in `verify/` (log in `verify/run_verify.txt`), and `dynamics.py` was rerun and reproduced `run.txt` byte for byte. No error of substance was found. Corrections made to this note: a sign in the proof of Lemma 4a and the matching remark on $j$ (the chart's frame has $e_1\times e_2 = -T$; nothing else depends on it); “4%” for one Galerkin run is $4.1\%$; the working copy *is* a git checkout (Section 9); the sense of “impossible” in Section 7 is stated exactly; the example in Proposition 2(c) is now exact at $Lk = 0$; and the proposed wording of Section 8 is narrowed. One claim is strengthened by a new interval-arithmetic script, `verify/verify_gap.py`: $\sigma_*$ is attained at $n = 0$ for every $n$, not only for $n\le3000$. Section 7 lists the verifier's verdicts beside the statuses.

**Outcome in one paragraph.** The obstruction cannot be removed in the sense of the sentence as written, and that part is a fact, not a gap: $F_C$ fixes the rest points and their stability type, and it fixes nothing else about a law of motion (Proposition 2). What can be done is to *add* a structure, a metric for a dissipative law or a kinetic energy for a conservative one, and then prove properties of the law so defined. With the reparametrisation-invariant $L^2$ form this gives explicit equations, a dissipation identity, conservation laws, and the complete linearised dynamics at the circles $Lk = 0, \pm 1$: every mode other than the six symmetry modes decays (dissipative law) or oscillates (conservative law). For one dissipative law, the gradient flow in the energy-space metric of the chart of Proposition 4.5, there is a full nonlinear result: solutions that start near a circle exist for all time and converge exponentially to a displaced circle (Theorem 5). For the $L^2$ gradient flow and for the conservative law, existence of solutions of the nonlinear equations is **not shown**; only a conditional stability statement is available (Proposition 6).

Statuses used: **[proved]** an argument written out in full here; **[computer-assisted]** rests on the exact and interval arithmetic of `proofs/local-minimality/local_minimality.py` (Proposition 4.5 and its Lemmas 1 to 5, referred to as “PM Lemma k”); **[computed]** a floating-point number or check from `dynamics.py`, log in `run.txt`; **[conditional]** with the condition stated; **[modelling choice]** an assumption $F_C$ does not supply; **[not shown]**; **[impossible]**.

Throughout, $G$ is $F_C$ at $\alpha_{\mathrm{ex}} = 0$; Section 6 below says what changes for $\alpha_{\mathrm{ex}} > 0$. Numbers are at $\alpha_T = \alpha_K = \alpha_\theta = 1/2$, $\lambda = 20$. The physics words used (wave, mass, charge, momentum) are target language for features of the added model. Nothing here is derived from, or compared with, any physical system.

## 1. Notation, invariant velocities, first variation

For a pair $(\gamma, v)$ with $v \cdot T = 0$ write $P^\perp = I - TT^\top$, $\nabla_s Y = P^\perp \partial_s Y$ for a normal field $Y$, $W(v) = \tfrac{\lambda}{4}(|v|^2 - 1)^2$, and
$$ j := \langle T \times v, \nabla_s v\rangle \quad (= r^2 D_s\theta \text{ in the notation of Section 2 of the paper, for a normal frame with } e_1\times e_2 = T). $$
The frame of the chart of Proposition 4.5 has $e_1 = T\times e_2$, so $e_1\times e_2 = -T$, and in that frame $j = -r^2D_s\theta$; at the circle $X_*^{(Lk)}$, $j = -Lk\,r_0^2/R_*$ [checked numerically, `verify/verify_static.py`, part B]. $j$ itself is defined without a frame, and no formula below depends on this sign.
A variation $(\xi, \eta)$ of $(\gamma, v)$ is admissible when it keeps the constraint to first order: $\eta \cdot T + v \cdot \partial_s \xi = 0$. Define its **invariant parts**, two normal fields:
$$ \xi^\perp := P^\perp \xi, \qquad \tilde\eta := P^\perp\eta - \langle \xi, T\rangle\,\nabla_s v . $$

**Lemma 0 (tangent vectors modulo reparametrisation) [proved].** The generator of the reparametrisation $u \mapsto u + \epsilon f/|\dot\gamma|$ is $(\xi, \eta) = f\,(T, \partial_s v)$. The map $(\xi, \eta) \mapsto (\xi^\perp, \tilde\eta)$ from admissible variations to pairs of normal fields is onto, and its kernel is exactly the set of these generators. *Proof.* For $(\xi, \eta) = f(T, \partial_s v)$: $\xi^\perp = 0$ and $P^\perp\eta = f\nabla_s v$, so $\tilde\eta = 0$. Conversely if $\xi^\perp = 0$ then $\xi = fT$; $\tilde\eta = 0$ gives $P^\perp \eta = f\nabla_s v$; the constraint gives $\eta\cdot T = -v\cdot\partial_s(fT) = -f\,v\cdot K = f\,\partial_s v \cdot T$; so $\eta = f\partial_s v$. Onto: given normal $(V, \zeta)$ take $\xi = V$, $\eta = \zeta - (v\cdot\partial_s V)T$. $\square$

So a velocity of the unparametrised filament is a pair of normal fields $(V, \zeta)$: $V = P^\perp\gamma_t$ is the normal velocity of the curve and $\zeta = P^\perp v_t - \langle\gamma_t, T\rangle\nabla_s v$ is the rate of change of $v$ seen by an observer who moves with the curve along its normals. In the normal gauge ($\gamma_t \perp T$), $\zeta = D_t v := P^\perp v_t$.

**Lemma 1 (first variation of $G$) [proved; checked numerically].** For $\gamma \in C^4$, $v \in C^2$ and every admissible $C^2$ variation,
$$ dG[\xi, \eta] = \int_\gamma \big(\langle A^\perp, \xi^\perp\rangle + \langle B, \tilde\eta\rangle\big)\,ds, $$
$$ A^\perp = \alpha_K\big(2\nabla_s^2 K + |K|^2K\big) - \big(\alpha_T + W(v) - \alpha_\theta|\nabla_s v|^2\big)K - 2\alpha_\theta\nabla_s\big(j\,T\times K\big), \qquad B = -2\alpha_\theta\nabla_s^2 v + \lambda(|v|^2 - 1)v . $$

*Proof.* By Lemma 0, $(\xi, \eta) = (\xi^\perp, \eta') + \langle\xi, T\rangle(T, \partial_s v)$ with $P^\perp\eta' = \tilde\eta$. $G$ is invariant under reparametrisation, so $dG$ vanishes on the second term, and it is enough to take $\xi$ normal, with $P^\perp \eta = \tilde\eta$. By linearity treat (i) $\xi = 0$ and (ii) $\xi$ normal, $P^\perp\eta = 0$.

(i) $\xi = 0$, $\eta$ normal: $\delta|\nabla_s v|^2 = 2\langle\nabla_s v, \nabla_s\eta\rangle$ and $\delta W = \lambda(|v|^2-1)\langle v, \eta\rangle$. Since $\partial_s\langle X, Y\rangle = \langle\nabla_s X, Y\rangle + \langle X, \nabla_s Y\rangle$ for normal $X, Y$, integration by parts gives $\int\langle B, \eta\rangle ds$.

(ii) Let $\gamma_\epsilon$ be the family, $D_\epsilon := P^\perp\partial_\epsilon$ on normal fields, and $D_\epsilon v = 0$. Because $\xi$ is normal, $\partial_s\xi = \nabla_s\xi - \langle\xi, K\rangle T$, so $\delta(ds) = \langle\partial_s\xi, T\rangle ds = -\langle\xi, K\rangle ds$, $\partial_\epsilon T = \nabla_s\xi$, and $\partial_\epsilon\partial_s = \partial_s\partial_\epsilon + \langle\xi, K\rangle\partial_s$. Hence:

- $\delta\int\alpha_T\,ds = -\alpha_T\int\langle K, \xi\rangle ds$, and $\delta\int W ds = -\int W\langle K, \xi\rangle ds$ because $\partial_\epsilon|v|^2 = 2\langle v, D_\epsilon v\rangle = 0$.
- $D_\epsilon K = P^\perp(\partial_s\nabla_s\xi + \langle\xi, K\rangle K) = \nabla_s^2\xi + \langle\xi, K\rangle K$, so $\delta(|K|^2ds) = (2\langle K, \nabla_s^2\xi\rangle + |K|^2\langle\xi, K\rangle)ds$, which integrates to $\int\langle 2\nabla_s^2K + |K|^2K, \xi\rangle ds$.
- For normal $v$: $D_\epsilon\nabla_u v = P^\perp\partial_\epsilon\partial_u v + (v\cdot T_u)T_\epsilon$ and $\nabla_u D_\epsilon v = P^\perp\partial_u\partial_\epsilon v + (v\cdot T_\epsilon)T_u$, so $D_\epsilon\nabla_s v = \langle\xi, K\rangle\nabla_s v + \nabla_s D_\epsilon v + (v\cdot K)\nabla_s\xi - (v\cdot\nabla_s\xi)K$. With $D_\epsilon v = 0$,
$$ \langle\nabla_s v, D_\epsilon\nabla_s v\rangle = \langle\xi, K\rangle|\nabla_s v|^2 + \langle\nabla_s\xi, Q\rangle, \qquad Q = (v\cdot K)\nabla_s v - \langle\nabla_s v, K\rangle v = K\times(\nabla_s v\times v) = j\,T\times K, $$
using $\nabla_s v\times v = -jT$. So $\delta(|\nabla_s v|^2 ds) = (|\nabla_s v|^2\langle\xi, K\rangle + 2\langle\nabla_s\xi, jT\times K\rangle)ds$, which integrates to $\int\langle|\nabla_s v|^2K - 2\nabla_s(jT\times K), \xi\rangle ds$.

Adding the three with their coefficients gives $A^\perp$. $\square$

*Check [computed].* `dynamics.py`, step 1: on nine random chart configurations the geometric $G$ equals the integral of the integrand $L$ of `local_minimality.py` to $3.5\times10^{-16}$ (relative), and the formula of Lemma 1 equals the derivative of $G$ taken by the complex-step method to $8.2\times10^{-15}$, and the central-difference derivative of $\int L\,d\varphi$ to $4.9\times10^{-7}$ (the accuracy of the difference quotient). The comparison with $L$ is numerical, not symbolic. At a circle Lemma 1 reduces to $\alpha_T + W = (\alpha_K + \alpha_\theta Lk^2r_0^2)/R^2$ and $2\alpha_\theta Lk^2/R^2 = \lambda(1 - r_0^2)$, the two conditions behind equation (16) of the paper [proved by substitution].

**Two remarks.** $\langle B, T\times v\rangle = -2\alpha_\theta\,\partial_s j$: the phase equation is the conservation of the current $j$. And the term $-2\alpha_\theta\nabla_s(jT\times K)$ is how twist acts on the shape of the curve.

## 2. The added structure [modelling choice]

For constants $\mu, \nu > 0$ (not supplied by $F_C$; authored, set to 1 in the tables) put
$$ g_{(\gamma, v)}\big((V, \zeta), (V', \zeta')\big) := \int_\gamma\big(\mu\langle V, V'\rangle + \nu\langle\zeta, \zeta'\rangle\big)ds . $$
By Lemma 0 this is a well-defined positive-definite form on velocities of the unparametrised filament, invariant under $SE(3)$ and the $U(1)$ rotation of $v$ [proved]. It is the simplest choice with those symmetries, not the only one.

The expression $\tfrac12\int(\mu|\gamma_t^\perp|^2 + \nu|D_t v|^2)ds$ with $D_tv = P^\perp v_t$ at fixed parameter is **not** invariant under time-dependent reparametrisation: $D_t v$ changes by $f\nabla_s v$. It agrees with $g$ only in the normal gauge. The invariant form needs $\zeta$ [proved, by Lemma 0].

Other choices, none explored here: a material kinetic energy $\tfrac12\int(\mu|\gamma_t|^2 + \dots)$ at fixed material parameter (reparametrisation is then no longer a symmetry, and $F_C$ has no restoring force for sliding along the curve); Sobolev metrics (Section 4.3); a relativistic kinetic term, which needs a speed; first-order-in-time laws built on a symplectic form instead of a metric; damped second-order laws.

## 3. Which law does $F_C$ select? None

**Proposition 2 [proved].** (a) Let $g$ and $g'$ be two positive-definite forms on velocities for which gradients exist. The flows $\dot x = -\mathrm{grad}_g G$ and $\dot x = -\mathrm{grad}_{g'}G$ both decrease $G$ and have the same rest points, the critical points of $G$. (b) At a critical point with second variation $H$ and for any positive-definite mass form $M$ on a finite-dimensional invariant block, the numbers of negative, zero and positive generalised eigenvalues of $Hx = \sigma Mx$ equal those of $H$ itself. So whether a mode decays or grows under a gradient law, and whether it oscillates or grows under a Lagrangian law $\tfrac12 g(\dot x, \dot x) - G$, does not depend on the choice. (c) The values of $\sigma$ do depend on it.

*Proof.* (a) $\frac{d}{dt}G = -g(\dot x, \dot x) \le 0$, and $\mathrm{grad}_gG = 0$ iff $dG = 0$. (b) Sylvester's law of inertia applied to $M^{-1/2}HM^{-1/2}$. (c) An example suffices. At $Lk = 0$ the closed form of Section 4.2 gives, for $(\mu, \nu) = (1, 1)$, least positive value $1$ at $n = 0$ and every value at $n = 2$ at least $12/5$; for $(1, 10)$ the value $1$ at $n = 0$ is unchanged, while $n = 2$ has the root $8.2 - \sqrt{62.44} < 1$ of $s^2 - 16.4s + 4.8$. The ratio of two rates changes, so the two laws differ by more than a change of time unit [exact, from the computer-assisted blocks]. The computed table shows the same at $Lk = \pm1$. $\square$

*Scope of Proposition 2.* It is a statement about the family of laws of gradient type and of natural Lagrangian type ($\tfrac12g(\dot x,\dot x) - G$), and (b) is about finite-dimensional invariant blocks, which is what the circles have. It is not a no-go theorem against every conceivable selection principle: it shows that the function $F_C$ alone leaves the law undetermined within these families, so that anything which picks one member (simplicity, locality, an invariance, a value of $\mu/\nu$) is added to $F_C$, not read off from it.

So $F_C$ supplies the equilibria and their stability type, and nothing else. The metric or kinetic term is extra data, and so is the choice between first order and second order in time. Statement (b) does not cover laws with velocity-dependent (gyroscopic) terms.

## 4. Dissipative laws

### 4.1 The $L^2$ gradient flow: definition and dissipation

**Definition [modelling choice].** The $L^2$ gradient flow of $G$ is $g(\,(V, \zeta), \cdot\,) = -dG$, that is, by Lemma 1,
$$ \mu\,P^\perp\gamma_t = -A^\perp, \qquad \nu\,\zeta = -B, $$
with the tangential part of $\gamma_t$ free (it only reparametrises). In the normal gauge:
$$ \gamma_t = -\frac1\mu\Big[\alpha_K(2\nabla_s^2K + |K|^2K) - (\alpha_T + W - \alpha_\theta|\nabla_sv|^2)K - 2\alpha_\theta\nabla_s(jT\times K)\Big], \qquad v_t = \frac1\nu\Big[2\alpha_\theta\nabla_s^2v - \lambda(|v|^2-1)v\Big] - \langle v, \partial_s\gamma_t\rangle T . $$
The last term keeps $v\cdot T = 0$.

**Proposition 3 (dissipation identity) [proved].** For any path with $\gamma \in C^1_tC^4_u$, $v \in C^1_tC^2_u$, in any parametrisation, $\frac{d}{dt}G = \int(\langle A^\perp, V\rangle + \langle B, \zeta\rangle)ds$. Along a solution of the flow of that regularity,
$$ \frac{d}{dt}G = -\int_\gamma\big(\mu|V|^2 + \nu|\zeta|^2\big)ds = -\int_\gamma\Big(\frac{|A^\perp|^2}{\mu} + \frac{|B|^2}{\nu}\Big)ds \le 0, $$
with equality only at critical points. *Proof.* Lemma 1 with $\epsilon = t$. $\square$ [computed] Step 4 of the script confirms the first identity on a space-time test field to $8\times10^{-13}$.

**Order and type.** In the normal gauge the curve equation is of fourth order in $\gamma$ (leading term $-(2\alpha_K/\mu)\nabla_s^2K$) and the equation for $v$ of second order (leading term $(2\alpha_\theta/\nu)\nabla_s^2 v$). They are coupled through $j$: third derivatives of $\gamma$ times $j$ and second derivatives of $v$ enter the curve equation; $K$ and $\partial_s\gamma_t$ enter the equation for $v$. As written the system is degenerate, because reparametrisations are symmetries; a gauge has to be fixed before it can be parabolic. At the circles, in the chart of Proposition 4.5, the principal part of the linearisation with orders $(4, 4, 2, 2)$ in $(u, w, \rho, \theta)$ is the matrix $S(0)$ of PM Lemma 4, which is positive definite [computer-assisted]; so the linearised system is a coupled fourth-order and second-order parabolic system there. Parabolicity of the nonlinear system away from the circles, in a gauge and in a sense strong enough for an existence theorem, is **[not shown]**. One warning for whoever tries: in the polar-angle chart the coordinate $\theta$ is measured in a frame built from $T$, so $\theta_t$ contains $\partial_\varphi(u_t, w_t)$ with a coefficient that vanishes at the circle; that chart is good for the linearisation and for Galerkin truncations but is probably not the right gauge for a PDE existence proof.

### 4.2 The linearised $L^2$ flow at the circles

**Lemma 4a (the mass matrix) [proved; checked numerically].** At a circle $X_*^{(Lk)}$, for chart velocities $h = (u_t, w_t, \rho_t, \theta_t) = \hat h_0 + \sum_{n\ge1}\mathrm{Re}(\hat h_ne^{in\varphi})$,
$$ g(h, h) = 2\pi\,\hat h_0^\top M\hat h_0 + \pi\sum_{n\ge1}\hat h_n^*M\hat h_n, \qquad M = R_*\,\mathrm{diag}\big(\mu R_*^2,\ \mu R_*^2,\ \nu,\ \nu r_0^2\big). $$
*Proof.* At the circle $T = e_\varphi$, $e_2 = e_z$, $e_1 = e_r$ and $ds = R_*d\varphi$. $\gamma_t = R_*(u_te_r + w_te_z)$ is normal, so $V = \gamma_t$ and $\langle\gamma_t, T\rangle = 0$. Differentiating the frame of the chart at $T_z = 0$: $\partial_te_2 = -(\partial_tT_z)T$ and $\partial_te_1 = \partial_tT\times e_z$, which is tangential because $\partial_tT\perp T$. Hence $P^\perp v_t = \rho_t n_1 + r_0\theta_t n_2$ with $n_1 = \cos(Lk\varphi)e_1 + \sin(Lk\varphi)e_2$, $n_2 = \partial n_1/\partial\theta = -\sin(Lk\varphi)e_1 + \cos(Lk\varphi)e_2 = -T\times n_1$ (the sign because $e_1\times e_2 = -T$ in this chart; an earlier version of this line had $n_2 = T\times n_1$, which does not change the norms), and $|V|^2 = R_*^2(u_t^2 + w_t^2)$, $|\zeta|^2 = \rho_t^2 + r_0^2\theta_t^2$. $\square$ [computed] Step 2: the Gram matrix of $g$ on modes $n \le 4$ differs from this by less than $2\times10^{-14}$.

**Proposition 4 (linearised $L^2$ gradient flow) [proved from PM Lemmas 3 and 4, which are computer-assisted; the numbers are computed].** With $H_n$ the blocks of PM Lemma 3 (`filament/minimality.py`, `block`), the linearisation at $X_*^{(Lk)}$, $Lk \in \{0, \pm1\}$, of the $L^2$ gradient flow is, mode by mode,
$$ M\,\partial_t\hat h_n = -H_n\hat h_n . $$
Let $\sigma_{n,1}\le\dots\le\sigma_{n,4}$ be the generalised eigenvalues of $H_nx = \sigma Mx$. Then:

1. All $\sigma_{n,k}\ge0$. $\sigma = 0$ occurs exactly twice at $n = 0$ (the modes $\hat w_0$ and $\hat\theta_0$: vertical translation and constant rotation of $v$) and twice at $n = 1$ (a two-dimensional complex kernel: the two horizontal translations and the two tilts). These are six real zero modes, the tangent space of the symmetry orbit. All other $\sigma_{n,k}$ are positive.
2. $\sigma_{n,k}\to\infty$ as $n\to\infty$: two eigenvalues behave as $2\alpha_Kn^4/(\mu R_*^4)$ and two as $2\alpha_\theta n^2/(\nu R_*^2)$, to relative order $1/n$. So $\sigma_* := \min\{\sigma_{n,k} > 0\} > 0$.
3. The linearised operator $\mathcal A = M^{-1}D^2G(0)$ is self-adjoint and non-negative on $L^2(S^1;\mathbb R^4)$ with the inner product of $M$, with compact resolvent. It generates an analytic contraction semigroup, and with $P_0$ the $M$-orthogonal projection onto the six zero modes,
$$ \|e^{-t\mathcal A}h - P_0h\|_M \le e^{-\sigma_*t}\|h - P_0h\|_M . $$
This is linear asymptotic stability modulo the symmetries: every perturbation decays at rate at least $\sigma_*$ to an infinitesimal rigid motion and rotation of $v$.

*Proof.* The flow is $g_x(\dot x, k) = -DG(x)[k]$ for all $k$. At $x = 0$, $DG(0) = 0$, so the linearisation is $g_0(\dot h, k) = -D^2G(0)[h, k]$. Lemma 4a and PM Lemma 3 give both forms the same Fourier normalisation, hence the block equation. Item 1: the symmetry orbit consists of critical points, so its six tangent directions lie in the kernel, two of them in mode 0 and four in mode 1 (they are listed in the proof of Theorem 5). PM Lemma 4(b) gives positive-definite $2\times2$ sub-blocks of $H_0$ and $H_1$, so each has at least two positive and at least two zero eigenvalues, hence exactly two of each. PM Lemma 4(a) gives $H_n > 0$ for $n\ge2$. Proposition 2(b) transfers the counts to $(H_n, M)$. Item 2: by PM Lemma 4(a), $\hat h^*H_n\hat h \ge c_\infty(n^4|\hat u|^2 + n^4|\hat w|^2 + n^2|\hat\rho|^2 + n^2|\hat\theta|^2) \ge c_\infty n^2|\hat h|^2$ for $n\ge2$, so $\sigma_{n,1}\ge c_\infty n^2/\max_iM_{ii}$; the minimum over $n$ is therefore attained and positive. The stated asymptotic constants are [computed] (within $6.7\times10^{-4}$ at $n = 3000$). Item 3: $D^2G(0)$ is a bounded symmetric form on $X$, non-negative, and by items 1 and 2 $D^2G(0)[h,h] + \|h\|_M^2$ is equivalent to $\|h\|_X^2$; so it is a closed form on $L^2$ with form domain $X$, compactly embedded. The semigroup bound is the spectral theorem. $\square$

**Numbers [computed], $\mu = \nu = 1$** (`run.txt`, step 3; $\sigma$ is the decay rate here and $\omega^2$ in Section 5):

| $n$ | $Lk = 0$: $\sigma_{n,1..4}$ | $Lk = \pm1$: $\sigma_{n,1..4}$ |
| --- | --- | --- |
| 0 | 0, 0, 1, 40 | 0, 0, 0.499638, 38.993929 |
| 1 | 0, 0, 2, 41 | 0, 0, 0.962398, 39.544034 |
| 2 | 2.788897, 9, 17.211103, 44 | 0.649994, 2.999438, 4.931051, 41.200679 |
| 3 | 7.892049, 49, 64, 82.107951 | 3.482624, 13.782876, 24.699234, 44.061423 |
| 4 | 14.938032, 56, 225, 257.061968 | 7.088445, 45.096472, 50.635982, 77.601187 |

$\sigma_* = 1$ at $n = 0$ for $Lk = 0$, and $\sigma_* = 0.499638135$ at $n = 0$ for $Lk = \pm1$, over $n\le3000$ in the floating-point search. The spectra of $Lk = +1$ and $-1$ coincide. No negative eigenvalue occurs for $n\le3000$ (smallest ratio to the largest in a block: $-7\times10^{-17}$, rounding).

**$\sigma_*$ for every $n$ [computer-assisted; added by the verification pass, `verify/verify_gap.py`].** At $\mu = \nu = 1$ and $Lk = \pm1$: (a) the four leading principal minors of $D(H_{1/t} - \tfrac35M)D$, $D = \mathrm{diag}(t^2, t^2, t, t)$, are positive on $[0, \tfrac12]$ (arb balls at 200 bits, interval evaluation with bisection), so $H_n - \tfrac35M > 0$ and every $\sigma_{n,k} > \tfrac35$ for all $n\ge2$; (b) at $n = 1$ the two non-zero values are $0.962398414991\ldots$ and $39.5440342611\ldots$, both above $\tfrac35$, by the trace and the second symmetric function of $M^{-1/2}H_1M^{-1/2}$ and the two-dimensional kernel of item 1; (c) at $n = 0$ the block decouples and the smaller value of the $(u, \rho)$ pencil is $0.499638134898\ldots$ (ball of radius below $10^{-12}$). Hence $\sigma_* = 0.4996381349\ldots$ is attained at $n = 0$ and only there, over all $n$, and the least frequency of Section 5 is $\sqrt{\sigma_*} = 0.7068508\ldots$. This rests on the closed-form blocks of PM Lemma 3, as everything in this section does.

**Closed form at $Lk = 0$ [computer-assisted blocks, elementary algebra; checked numerically to $4.5\times10^{-16}$].** There $R_* = r_0 = 1$ and the blocks decouple: $\sigma\in\{(n^2-1)^2/\mu,\ (2\lambda + n^2)/\nu\}$ for $u$ and $\rho$, and for $(w, \theta)$ the two roots of $s^2 - (n^4/\mu + n^2/\nu)s + n^4(n^2-1)/(\mu\nu) = 0$. The smaller root is at least $n^2(n^2-1)/(\nu n^2 + \mu)$. At $\mu = \nu = 1$ this is at least $12/5$ for $n\ge2$, so $\sigma_* = 1$ exactly, attained by the change of radius, $\hat u_0$.

**Dependence on the added constants [computed].** Least positive $\sigma$ and its mode:

| $(\mu, \nu)$ | $Lk = 0$ | $Lk = \pm1$ |
| --- | --- | --- |
| (1, 1) | 1.000000 at $n = 0$ | 0.499638 at $n = 0$ |
| (10, 1) | 0.100000 at $n = 0$ | 0.049979 at $n = 0$ |
| (1, 10) | 0.298101 at $n = 2$ | 0.098055 at $n = 2$ |
| (0.1, 1) | 2.981015 at $n = 2$ | 0.980553 at $n = 2$ |
| (1, 0.1) | 1.000000 at $n = 0$ | 0.499793 at $n = 0$ |

### 4.3 A dissipative law with a complete nonlinear theory near the circles

Let $X = H^2\times H^2\times H^1\times H^1$, the chart $x = (u, w, \rho, \theta)$ and the slice $\Sigma$ be those of Proposition 4.5. By PM Lemma 2, $G$ is $C^\infty$ on a ball $U\subset X$ about $0$; write $\nabla G(x)\in X$ for its gradient in the inner product of $X$.

**Definition [modelling choice].** Let $g_x(h, k) = \langle\mathsf A(x)h, k\rangle_X$ be a Riemannian metric on $U$ with $\mathsf A\in C^1(U;\mathcal L(X))$ symmetric and $m\|h\|_X^2\le g_x(h,h)\le\bar m\|h\|_X^2$, $m > 0$. The energy-space gradient flow is the ordinary differential equation in $X$
$$ \dot x = -\mathsf A(x)^{-1}\nabla G(x). $$
The basic case is $\mathsf A = I$, which in Fourier terms reads $\partial_t\hat x_n = -W_n^{-1}\widehat{E(x)}_n$, $W_n = \mathrm{diag}(1+n^4, 1+n^4, 1+n^2, 1+n^2)$, with $E(x)$ the Euler–Lagrange expression of the integrand $L$; that is $u_t = -(1+\partial_\varphi^4)^{-1}E_u$, and so on. It is non-local in $\varphi$.

**Theorem 5 (global existence and exponential convergence near the circles) [proved, resting on the computer-assisted coercivity of Proposition 4.5].** Let $\alpha_T = \alpha_K = \alpha_\theta = 1/2$, $\lambda = 20$, $Lk\in\{0, \pm1\}$ and $g$ as above. There are $\delta, C, \kappa > 0$ such that for every $x_0\in X$ with $\|x_0\|_X < \delta$:

1. there is a unique solution $x\in C^1([0,\infty); X)$ with $x(0) = x_0$, and $\|x(t)\|_X\le C\|x_0\|_X$ for all $t$;
2. $\frac{d}{dt}G(x(t)) = -g_x(\dot x, \dot x)\le0$ and $0\le G(x(t)) - G(0)\le(G(x_0) - G(0))e^{-2\kappa t}$;
3. $x(t)$ converges in $X$ to a limit $x_\infty$ with $\|x(t) - x_\infty\|_X\le C\|x_0\|_Xe^{-\kappa t}$, and $x_\infty$ is the chart image of the circle $X_*^{(Lk)}$ moved by a rigid motion and with its normal field turned by a constant angle.

So for this law the circles are nonlinearly asymptotically stable modulo the symmetries, in the energy space, with an exponential rate.

*Proof.* Step 0 (local theory). $\nabla G$ is $C^\infty$ and $\mathsf A^{-1}$ is $C^1$, so the vector field is locally Lipschitz, and bounded and Lipschitz on some closed ball $\bar B_{\rho_0}\subset U$. Picard–Lindelöf gives a unique solution, which continues as long as it stays in $B_{\rho_0}$. Also $\frac{d}{dt}G = \langle\nabla G, \dot x\rangle_X = -\langle\mathsf A\dot x, \dot x\rangle_X$.

Step 1 (the orbit). For $a = (a_1,\dots,a_5)$ and $\beta$ near $0$ let $\iota(a, \beta)\in X$ be the chart coordinates of the circle moved by the rigid motion $g(a)$ (translations along the three axes, rotations about the $x$- and $y$-axes) with its normal field turned by $\beta$. The moved circle is $(a, \psi)\mapsto g(a)\Gamma_*(\psi)$, smooth in both variables; its polar angle $\Phi_a(\psi)$ is smooth with $\partial_\psi\Phi_a > 0$, so by the finite-dimensional inverse function theorem its inverse is smooth in $(a, \varphi)$, and $u, w, \rho, \theta$ are smooth functions of $(a, \beta, \varphi)$ jointly. Hence $\iota$ is $C^\infty$ into $C^k(S^1)^4$ for every $k$, so into $X$. To first order: a translation $\tau$ along $x$ or $y$ gives $u = (\tau/R_*)\cos\varphi$ or $(\tau/R_*)\sin\varphi$; along $z$, $w = \tau/R_*$; a tilt by a small angle gives $w$ proportional to $\sin\varphi$ or $\cos\varphi$ (and a change of $\theta$ in mode 1); $\beta$ gives $\theta = \beta$. The components $(\hat u_{1c}, \hat u_{1s}, \hat w_0, \hat w_{1c}, \hat w_{1s}, \hat\theta_0)$ of these six vectors form an invertible matrix, so $\mathcal T := \mathrm{range}\,D\iota(0)$ has dimension 6 and $\mathcal T\cap\Sigma = \{0\}$, because the six conditions that define $\Sigma$ are the vanishing of exactly these components. As $\Sigma$ has codimension 6, $X = \mathcal T\oplus\Sigma$.

Every $p = \iota(a, \beta)$ satisfies $G(p) = G(0)$, by invariance of $G$, and $DG(p) = 0$: $p$ is a smooth configuration, $A^\perp$ and $B$ of Lemma 1 are built from operations that commute with rigid motions and constant rotations of $v$, so they vanish at the moved circle as they do at the circle; so $DG(p)[h] = 0$ for smooth $h$, and for all $h\in X$ by density and continuity of $DG(p)$.

Step 2 (coordinates). $\Psi(a, \beta, \sigma) := \iota(a, \beta) + \sigma$ is $C^\infty$ from $\mathbb R^6\times\Sigma$ to $X$ and $D\Psi(0)$ is an isomorphism by Step 1. By the inverse function theorem there are a neighbourhood $N\subset B_{\rho_0}$ of $0$ and $C_1$ such that every $x\in N$ is $x = p + \sigma$ with $p = \iota(a, \beta)$, $\sigma\in\Sigma$, and $\|p\|_X + \|\sigma\|_X\le C_1\|x\|_X$.

Step 3 (a Łojasiewicz inequality with exponent $\tfrac12$). Let $c_\Sigma > 0$ be the coercivity constant of Proposition 4.5: $D^2G(0)[\sigma, \sigma]\ge c_\Sigma\|\sigma\|_X^2$ on $\Sigma$. $D^2G$ is continuous in the operator norm, so after shrinking $N$, $\|D^2G(y) - D^2G(0)\|\le c_\Sigma/2$ on the convex hull of the points used below. For $x = p + \sigma\in N$, since $DG(p) = 0$ and $G(p) = G(0)$,
$$ G(x) - G(0) = \int_0^1(1-s)\,D^2G(p + s\sigma)[\sigma, \sigma]\,ds, \qquad \langle\nabla G(x), \sigma\rangle_X = \int_0^1D^2G(p + s\sigma)[\sigma, \sigma]\,ds . $$
Therefore $\tfrac{c_\Sigma}{4}\|\sigma\|^2\le G(x) - G(0)\le C_2\|\sigma\|^2$ with $C_2 = \tfrac12\|D^2G(0)\| + \tfrac{c_\Sigma}4$, and $\|\nabla G(x)\|_X\ge\tfrac{c_\Sigma}{2}\|\sigma\|_X$. Hence
$$ G(x) - G(0)\le\frac1{c_L}\|\nabla G(x)\|_X^2, \qquad c_L := \frac{c_\Sigma^2}{4C_2}, \qquad x\in N . $$
In particular a point of $N$ with $G(x) = G(0)$, or with $\nabla G(x) = 0$, has $\sigma = 0$ and lies on the orbit.

Step 4 (the flow). Put $\mathcal E(t) = G(x(t)) - G(0)\ge0$ while $x(t)\in N$. Then $\dot{\mathcal E} = -\langle\mathsf A^{-1}\nabla G, \nabla G\rangle\le-\bar m^{-1}\|\nabla G\|^2\le-(c_L/\bar m)\mathcal E$, so $\mathcal E(t)\le\mathcal E(0)e^{-2\kappa t}$ with $\kappa = c_L/(2\bar m)$. Also $\|\dot x\|\le m^{-1}\|\nabla G\|$, and while $\mathcal E > 0$,
$$ \frac{d}{dt}\sqrt{\mathcal E} = \frac{\dot{\mathcal E}}{2\sqrt{\mathcal E}}\le-\frac{\|\nabla G\|^2}{2\bar m\sqrt{\mathcal E}}\le-\frac{\sqrt{c_L}}{2\bar m}\|\nabla G\|\le-\frac{m\sqrt{c_L}}{2\bar m}\|\dot x\| . $$
(If $\mathcal E$ reaches $0$ the solution is at a rest point and stays there.) So for $s\le t$, $\|x(t) - x(s)\|\le\int_s^t\|\dot x\|\le C_3\sqrt{\mathcal E(s)}$, $C_3 = 2\bar m/(m\sqrt{c_L})$. With $\sqrt{\mathcal E(0)}\le\sqrt{C_2}\,C_1\|x_0\|$ this gives $\|x(t)\|\le(1 + C_3\sqrt{C_2}C_1)\|x_0\|$. Choose $\delta$ so that this bound keeps $x(t)$ inside a ball contained in $N$; then the solution never leaves $N$ and is global. The estimate $\|x(t) - x(s)\|\le C_3\sqrt{\mathcal E(0)}e^{-\kappa s}$ shows that $x(t)$ is Cauchy, with limit $x_\infty\in N$ and the stated rate. By continuity $G(x_\infty) = G(0)$, so $x_\infty$ lies on the orbit by Step 3. $\square$

**What Theorem 5 does not give.** No explicit $\delta$, $C$, $\kappa$ (they inherit the non-explicit $\varepsilon$ and $c_\Sigma$ of Proposition 4.5). The metric with $\mathsf A = I$ is tied to the chart about one circle and is not invariant under rigid motions, so the law is defined only near that circle and a moved initial shape does not give exactly the moved solution; an invariant Sobolev metric would be the natural repair, and whether it satisfies the $C^1$ hypothesis in the chart is **[not shown]**. The law is an ordinary differential equation in a function space, non-local along the curve; it is a mathematically convenient descent law and no claim is made that it is a natural one. Only $\alpha_T = \alpha_K = \alpha_\theta = 1/2$, $\lambda = 20$, $Lk = 0, \pm1$.

**Linear rate [computed].** For $\mathsf A = I$ the linearisation is $W_n\partial_t\hat h_n = -H_n\hat h_n$. The least positive generalised eigenvalue of $(H_n, W_n)$ over $n\le3000$ is $0.431022548$ ($Lk = 0$) and $0.133107425$ ($Lk = \pm1$), both at $n = 2$; the eigenvalues stay bounded as $n\to\infty$ (near $1$, respectively $0.70$ to $0.71$), as they must for a bounded vector field.

### 4.4 The nonlinear $L^2$ flow: what is and is not available

**Existence and uniqueness of solutions of the nonlinear $L^2$ gradient flow: [not shown]**, even for short time and smooth data near a circle. Proposition 4 gives the linearised problem completely. Passing to the nonlinear one needs a quasilinear parabolic theory for a coupled fourth-order and second-order system in a suitable gauge, and then a Łojasiewicz–Simon argument with the $L^2$ gradient; neither is done here. (From memory and unverified: results of this kind exist for the elastic flow of curves and for related flows of elastic rods; none is cited in support.) Nonlinear asymptotic stability under the $L^2$ flow is therefore also **[not shown]**.

What Proposition 4.5 does give, for any law whatever, is the following.

For $p\in\mathcal D_F$ let $d_\Sigma(p) := \inf\{\|y\|_X : y\in\Sigma,\ \|y\|_X < \varepsilon,\ p \text{ is } \Xi(y) \text{ moved by a rigid motion, reparametrised, with } v \text{ turned by a constant angle}\}$, and $+\infty$ if there is no such $y$. Here $\varepsilon, c$ are those of Proposition 4.5, with $\varepsilon$ shrunk if necessary so that $\hat y = y$ for $y\in\Sigma$, $\|y\|_X < \varepsilon$ (uniqueness in the implicit function theorem of PM Lemma 5).

**Proposition 6 (energy trapping; orbital stability for any law that does not raise the energy) [conditional on hypothesis (ii)].** Let $\alpha_{\mathrm{ex}}\ge0$, the parameters and $Lk$ as in Proposition 4.5, and $p:[0, T)\to\mathcal D_F$ any map such that (i) $F_C(p(t))\le F_C(X_*^{(Lk)}) + \eta$ for all $t$, with $\eta < c\,\varepsilon^2/4$; (ii) $t\mapsto\min(d_\Sigma(p(t)), \varepsilon)$ is continuous; (iii) $d_\Sigma(p(0)) < \varepsilon/2$. Then for all $t\in[0, T)$
$$ d_\Sigma(p(t))\le\sqrt{\eta/c} < \varepsilon/2 . $$
*Proof.* Let $t_1 = \sup\{t : d_\Sigma(p(\tau)) < \varepsilon \text{ on } [0, t]\} > 0$. For $t < t_1$ and any admissible $y$ representing $p(t)$, Proposition 4.5 and the invariance of $F_C$ give $c\|y\|_X^2\le F_C(p(t)) - F_C(X_*)\le\eta$; taking the infimum, $d_\Sigma(p(t))\le\sqrt{\eta/c} < \varepsilon/2$. If $t_1 < T$, continuity gives $\min(d_\Sigma(p(t_1)), \varepsilon)\le\varepsilon/2$, so $d_\Sigma < \varepsilon$ on a neighbourhood of $t_1$, a contradiction. $\square$

Hypothesis (i) holds along any smooth solution of the $L^2$ flow that starts with $F_C(p(0))\le F_C(X_*) + \eta$ (Proposition 3) and along any smooth solution of the conservative law of Section 5 whose total energy is at most $F_C(X_*) + \eta$ (Lemma 8). Hypothesis (ii) is what one expects of a solution that is continuous in the energy topology; it is not verified here, because no solution has been constructed. So: *if* solutions exist and are continuous in that sense, the circles are orbitally stable for both laws. Convergence as $t\to\infty$ does not follow from this argument.

**A numerical illustration [computed; a Galerkin truncation, not the equation itself].** Step 5 of the script integrates the truncation to Fourier modes $n\le5$ (44 coefficients) of both gradient flows from a random start near each circle, with $\mu = \nu = 1$.

| Circle | Metric | $G - G(\text{circle})$ at start | at the end | End time | Fitted late decay rate of the excess | $2\sigma_*$ (linear theory) |
| --- | --- | --- | --- | --- | --- | --- |
| $Lk = 0$ | $L^2$ | 0.3358 | $5\times10^{-15}$ | 12.0 | 1.999978 | 2.000000 |
| $Lk = 0$ | energy space | 0.3358 | $4\times10^{-15}$ | 27.8 | 0.897165 | 0.862045 |
| $Lk = +1$ | $L^2$ | 0.1227 | below $10^{-15}$ | 24.0 | 1.000069 | 0.999276 |
| $Lk = +1$ | energy space | 0.1227 | $4\times10^{-15}$ | 90.2 | 0.266052 | 0.266215 |
| $Lk = -1$ | $L^2$ | 0.0510 | $1\times10^{-14}$ | 24.0 | 1.000071 | 0.999276 |
| $Lk = -1$ | energy space | 0.0510 | $2\times10^{-15}$ | 90.2 | 0.265736 | 0.266215 |

In every run $G$ is non-increasing at all 121 sampled times. The late decay rate of $G - G(\text{circle})$, fitted on $[6/\sigma_*, 10/\sigma_*]$, agrees with $2\sigma_*$ of the linear theory to better than $0.2\%$ in five runs and to $4.1\%$ in the sixth ($Lk = 0$, energy space, where the next eigenvalue, $0.529$, is close to the least, $0.431$, and has not yet died out in the fitting window). The end state is a critical point with the circle's energy whose symmetry coordinates ($\hat w_0$, $\hat\theta_0$, $\hat u_1$, $\hat w_1$) are not zero: a displaced circle, as Theorem 5 states for the energy-space flow.

## 5. A conservative law

**Definition [modelling choice].** Kinetic energy $\mathsf T := \tfrac12g((V, \zeta), (V, \zeta)) = \tfrac12\int_\gamma(\mu|V|^2 + \nu|\zeta|^2)ds$, Lagrangian $\mathcal L = \mathsf T - G$, action $S = \int\mathcal L\,dt$. By Lemma 0 and the invariance of $G$, $\mathcal L$ is invariant under time-dependent reparametrisations, rigid motions, constant rotations of $v$ and time translation. Write $\mathfrak D_tY := P^\perp\partial_tY - \langle\gamma_t, T\rangle\nabla_sY$ for the derivative of a normal field along the normal trajectories (in the normal gauge, $\mathfrak D_t = D_t$), and
$$ \mathsf p := \langle T\times v, \zeta\rangle, \qquad \mathsf m := \langle\zeta, \nabla_sv\rangle . $$

**Lemma 7 (equations of motion) [proved; checked numerically].** For smooth fields and smooth compactly supported (or time-periodic) admissible variations, $\delta S = -\iint(\langle E_\gamma, \xi^\perp\rangle + \langle E_v, \tilde\eta\rangle)\,ds\,dt$ with
$$ E_v = \nu\big(\mathfrak D_t\zeta - \langle V, K\rangle\zeta\big) + B, $$
$$ E_\gamma = \mu\big(\mathfrak D_tV - \langle V, K\rangle V + \tfrac12|V|^2K\big) + \nu\big(\nabla_s(\mathsf p\,T\times\nabla_sV) - \nabla_s(\mathsf mV) - \mathsf m\nabla_sV + \tfrac12|\zeta|^2K\big) + A^\perp . $$
The equations of motion are $E_\gamma = 0$, $E_v = 0$.

*Proof.* All quantities are invariant under time-dependent reparametrisation, so work in the normal gauge, $\gamma_t = V\perp T$, where $\partial_t(ds) = -\langle V, K\rangle ds$ and $\partial_tT = \nabla_sV$. The variation of $-\int G\,dt$ is Lemma 1. As there, split into (i) $\xi = 0$, $\eta$ normal, and (ii) $\xi$ normal, $D_\epsilon v = 0$.

(i) $\delta\zeta = D_t\eta$, so $\delta\mathsf T = \nu\int\langle\zeta, D_t\eta\rangle ds$; integrating by parts in $t$ with $\partial_t(ds) = -\langle V, K\rangle ds$ gives $-\nu\iint\langle D_t\zeta - \langle V, K\rangle\zeta, \eta\rangle ds\,dt$.

(ii) Curve part: $\delta|P^\perp\gamma_t|^2 = 2\langle V, \xi_t\rangle$ (the term from $\delta T$ carries the factor $\langle\gamma_t, T\rangle = 0$), and $\delta(ds) = -\langle\xi, K\rangle ds$; integrating by parts in $t$, $\delta\int\!\!\int\tfrac\mu2|V|^2ds\,dt = -\mu\iint\langle D_tV - \langle V, K\rangle V + \tfrac12|V|^2K, \xi\rangle ds\,dt$. Field part: $\zeta = D_tv - a\nabla_sv$ with $a = \langle\gamma_t, T\rangle$, $a = 0$ in the gauge but $\delta a = \langle\xi_t, T\rangle + \langle V, \nabla_s\xi\rangle = \langle V, \nabla_s\xi\rangle - \langle\xi, \nabla_sV\rangle$. As in Lemma 1, $D_\epsilon D_tv = D_tD_\epsilon v + (v\cdot T_t)T_\epsilon - (v\cdot T_\epsilon)T_t = (v\cdot\nabla_sV)\nabla_s\xi - (v\cdot\nabla_s\xi)\nabla_sV$, and $\langle\zeta, (v\cdot\nabla_sV)\nabla_s\xi - (v\cdot\nabla_s\xi)\nabla_sV\rangle = \langle\nabla_s\xi, \nabla_sV\times(\zeta\times v)\rangle = \langle\nabla_s\xi, \mathsf p\,T\times\nabla_sV\rangle$. So
$$ \delta\big(\tfrac\nu2|\zeta|^2ds\big) = \nu\Big[\langle\nabla_s\xi, \mathsf p\,T\times\nabla_sV\rangle - \big(\langle V, \nabla_s\xi\rangle - \langle\xi, \nabla_sV\rangle\big)\mathsf m - \tfrac12|\zeta|^2\langle K, \xi\rangle\Big]ds, $$
and integrating by parts in $s$ gives $-\nu\langle\nabla_s(\mathsf pT\times\nabla_sV) - \nabla_s(\mathsf mV) - \mathsf m\nabla_sV + \tfrac12|\zeta|^2K, \xi\rangle$. $\square$

*Check [computed].* Step 4: on a $160\times160$ space-time torus with test fields that solve nothing and are not in the normal gauge, $dS/d\epsilon$ by the complex-step method and the formula of Lemma 7 agree to $7.3\times10^{-15}$ (relative).

**Lemma 8 (conserved quantities) [proved; checked numerically].** For any smooth path, solution or not,
$$ \frac{d}{dt}(\mathsf T + G) = \int(\langle E_\gamma, V\rangle + \langle E_v, \zeta\rangle)ds, \qquad \frac{d\mathbf P}{dt} = \int(E_\gamma - \langle E_v, \nabla_sv\rangle T)ds, $$
$$ \frac{d\mathbf J}{dt} = \int\big(\gamma\times(E_\gamma - \langle E_v, \nabla_sv\rangle T) + \langle E_v, T\times v\rangle T\big)ds, \qquad \frac{dQ}{dt} = \int\langle E_v, T\times v\rangle ds, $$
where
$$ \mathbf P = \int(\mu V - \nu\,\mathsf m\,T)ds, \qquad \mathbf J = \int\big(\gamma\times(\mu V - \nu\,\mathsf m\,T) + \nu\,\mathsf p\,T\big)ds, \qquad Q = \nu\int\mathsf p\,ds . $$
Hence along a smooth solution the energy $\mathsf T + G$, the linear momentum $\mathbf P$, the angular momentum $\mathbf J$ and the $U(1)$ charge $Q$ are constant. Reparametrisation invariance gives no further quantity: its Noether charge vanishes identically, because velocities enter only through $(V, \zeta)$.

*Proof.* Noether's theorem for the invariances listed in the definition. For a symmetry with generator $(\xi, \eta)$ the charge is $g((V, \zeta), (\xi^\perp, \tilde\eta))$ and its time derivative is $\int(\langle E_\gamma, \xi^\perp\rangle + \langle E_v, \tilde\eta\rangle)ds$, by Lemma 7 applied to the variation $\epsilon(t)(\xi, \eta)$. Translation along a constant $c$: $\xi = c$, $\eta = 0$, so $\xi^\perp = P^\perp c$, $\tilde\eta = -\langle c, T\rangle\nabla_sv$. Rotation about $a$: $\xi = a\times\gamma$, $\eta = a\times v$, so $P^\perp\eta = \langle a, T\rangle T\times v$ and $\tilde\eta = \langle a, T\rangle T\times v - \langle a\times\gamma, T\rangle\nabla_sv$. Rotation of $v$: $\xi = 0$, $\tilde\eta = T\times v$. Time translation gives the energy. $\square$ [computed] Step 4 confirms the four balance laws on the test field to between $9\times10^{-14}$ and $10^{-12}$.

**Proposition 9 (small oscillations about the circles) [proved from Proposition 4; numbers computed].** The linearisation of $E_\gamma = E_v = 0$ at $X_*^{(Lk)}$, $Lk\in\{0, \pm1\}$, is $M\,\partial_t^2\hat h_n = -H_n\hat h_n$. Its squared frequencies are $\omega_{n,k}^2 = \sigma_{n,k}$, the same numbers as in Proposition 4 and its table. So all $\omega_{n,k}^2\ge0$: the circles are spectrally (linearly) stable under the conservative law, with exactly six zero modes; all other modes are oscillations with $\omega\ge\sqrt{\sigma_*}$, which is $1$ for $Lk = 0$ and $0.706850858$ for $Lk = \pm1$ at $\mu = \nu = 1$. As $n\to\infty$, two branches have $\omega\approx n^2\sqrt{2\alpha_K/\mu}/R_*^2$ and two have $\omega\approx n\sqrt{2\alpha_\theta/\nu}/R_*$. At $Lk = 0$ the modulus branch is exactly $\omega^2 = (2\lambda + n^2)/\nu$.

*Proof.* The linearised Lagrangian is $\tfrac12g_0(\dot h, \dot h) - \tfrac12D^2G(0)[h, h]$: terms of $\mathsf T$ beyond $g_0$ are quadratic in velocities with coefficients that vanish at $h = 0$, hence of third order. Lemma 4a and PM Lemma 3 give the block equation. $\square$

Three consequences, stated plainly. (1) Each zero mode has, besides the constant solution, a solution growing linearly in time (a circle drifting, tilting or with $v$ turning at a constant rate), so the circles are stable only modulo the symmetries, and never asymptotically: there is no dissipation. (2) The bending branch $\omega\sim n^2$ has no finite speed of propagation; only the $v$ branch is wave-like, with speed $\sqrt{2\alpha_\theta/\nu}$. The model with this kinetic term is therefore not relativistic, and nothing about relativity is claimed. (3) Existence of solutions of the nonlinear conservative equations is **[not shown]**; orbital stability is available only in the conditional form of Proposition 6.

**Proposition 10 (the linking number under evolution) [local constancy proved; the energy threshold is conditional on the bound in the paper's proof of Theorem 4.4, not rechecked here, on a law being written down for $\alpha_{\mathrm{ex}} > 0$, and on existence of solutions continuous in $\mathcal D_F$].** $Lk(\gamma, \hat v)$ is an integer-valued function that is continuous on $\mathcal U = \{\gamma \text{ embedded}, |v| > 0\}$ in the topology of $C^1\times C^0$, hence constant along any path that is continuous in $W^{2,2}\times W^{1,2}$ and stays in $\mathcal U$. So under any of the laws above the linking number is conserved for as long as the solution exists, the curve stays embedded and $v$ has no zero. It is not a Noether charge and neither law protects it for ever: $v$ may reach zero at finite energy. For $\alpha_{\mathrm{ex}} > 0$ finite energy keeps the curve embedded, and by the bound in the proof of Theorem 4.4 a configuration with a zero of $v$ has $F_C\ge E_0 + 3.4932$, which is $F_C(X_*^{(\pm1)}) + 0.9188$; so along a gradient-flow solution that starts below that level, or a conservative solution with total energy below it, $Lk$ is constant for all time of existence. For $\alpha_{\mathrm{ex}} = 0$ the curve may also cross itself at finite energy, which changes $Lk$, so the statement holds only up to the first self-contact (near the circles there is none, by the embeddedness margin of Section 2 of the paper).

## 6. With the Möbius term ($\alpha_{\mathrm{ex}} > 0$)

- **Equations.** $A^\perp$ gains $\alpha_{\mathrm{ex}}$ times the $L^2$ gradient of $E_M$, a non-local normal vector field; $B$ is unchanged because $E_M$ does not involve $v$. That gradient is not derived or checked here **[not shown]**.
- **Proposition 6** holds as stated for every $\alpha_{\mathrm{ex}}\ge0$ [conditional on (ii) only], because Proposition 4.5 does.
- **Linearisation.** *If* $E_M$ is twice differentiable at the circle on $X$ **[conditional; not checked]**, its second variation is non-negative there (the circle minimises $E_M$, as cited in the paper), acts only on $(u, w)$, and commutes with rotations about the axis, so $H_n$ is replaced by $H_n + \alpha_{\mathrm{ex}}H_n^M$ with $H_n^M\ge0$. By the min–max principle every $\sigma_{n,k}$ can only increase, the six zero modes remain (they are symmetries of $F_C$), and so $\sigma_*(\alpha_{\mathrm{ex}})\ge\min$ over the positive $\sigma_{n,k}$ at $\alpha_{\mathrm{ex}} = 0$ block by block: the rates and frequencies of Sections 4.2 and 5 are lower bounds. The values of $H_n^M$ are not computed here.
- **Theorem 5** extends to $F_C$ with the same proof *if* $E_M\circ\Xi$ is $C^2$ on a neighbourhood of $0$ in $X$ **[conditional; not checked]**.
- **Linking number.** The Möbius term is what makes Proposition 10 hold for all time below the energy threshold.

## 7. Summary of status, with the verifier's verdicts

The third column is the verdict of the verification pass of 14 December 2026 (a second Claude session; no person). “Re-derived” means checked with fresh code in `verify/`, independent of `dynamics.py` and `geometry.py`.

| Claim | Status | Verifier's verdict |
| --- | --- | --- |
| $F_C$ alone determines no time-evolution law within the gradient and natural-Lagrangian families: a metric or kinetic term is extra data; rest points and the count of stable, neutral and unstable modes at the circles do not depend on it, rates and frequencies do (Prop. 2) | proved; the example for (c) is exact at $Lk = 0$ from the computer-assisted blocks | holds, with the scope note after Prop. 2 |
| First variation of $G$ (Lemma 1) | proved; checked numerically | holds; re-derived in arbitrary parametrisation with tangential variations, five-point difference, to $10^{-9}$ |
| Invariant $L^2$ form; $\int\lvert D_tv\rvert^2ds$ alone is not reparametrisation-invariant (Lemma 0) | proved; the form itself is a modelling choice | holds; the two forms differ by 0.52 on a test field off the normal gauge |
| $L^2$ gradient flow: equations and dissipation identity (Prop. 3) | proved for smooth solutions, given the modelling choice; existence of such solutions not shown | holds; identity re-derived to $10^{-13}$ |
| Order and type of the $L^2$ flow; principal part at the circles | exact symbolic at the circles ($S(0) = \mathrm{diag}(2\alpha_K, 2\alpha_K, 2\alpha_\theta, 2\alpha_\theta r_0^2)/R_*$); parabolicity of the nonlinear system not shown | holds; $S(0)$ re-derived symbolically |
| Mass matrix at the circles (Lemma 4a) | proved; checked numerically | holds after the sign correction $n_2 = -T\times n_1$, which does not change $M$ |
| Linearised $L^2$ flow at $Lk = 0, \pm1$, $\alpha_{\mathrm{ex}} = 0$: $M\dot h_n = -H_nh_n$; all modes decay except six symmetry modes; analytic semigroup; spectral gap $\sigma_* > 0$ (Prop. 4) | computer-assisted (rests on PM Lemmas 3, 4) | holds; the Jacobian of the geometric flow's right-hand side equals $-M^{-1}H_n$ for $n\le6$ to $5\times10^{-7}$; the six kernel vectors re-derived from moved circles |
| Values of $\sigma_{n,k}$ in the tables; dependence on $(\mu, \nu)$; size of the large-$n$ correction | computed | holds; all table entries reproduce |
| $\sigma_* = 0.4996381349$ at $n = 0$ for $Lk = \pm1$, $\mu = \nu = 1$, over **all** $n$ | computer-assisted (`verify/verify_gap.py`); was “computed, $n\le3000$” | strengthened by the verifier |
| Closed form of the spectrum at $Lk = 0$; $\sigma_* = 1$ at $\mu = \nu = 1$ | computer-assisted blocks, then exact algebra | holds; $\det(H_n - sM)$ factorised symbolically in $n, \mu, \nu$ |
| Energy-space gradient flow near the circles, $\alpha_{\mathrm{ex}} = 0$: global existence, uniqueness, exponential convergence to a displaced circle (Theorem 5) | proved, resting on computer-assisted Prop. 4.5 and PM Lemma 2; no person has checked it | holds; the proof was read step by step and no gap found; Step 1 checked numerically (`verify/verify_orbit.py`). The law is non-local and bound to one chart |
| The energy-space gradient flow, the $L^2$ form, the constants $\mu, \nu$, the kinetic energy, first or second order in time | modelling choices | holds; labelled as such throughout |
| Local or global existence for the nonlinear $L^2$ gradient flow; nonlinear asymptotic stability under it | not shown | agreed |
| Orbital stability for any energy-non-increasing law (Prop. 6) | conditional on existence and on the continuity hypothesis (ii), neither verified | holds as a conditional statement |
| Conservative law: equations of motion (Lemma 7); balance laws and conserved $\mathsf T + G$, $\mathbf P$, $\mathbf J$, $Q$ (Lemma 8) | proved for smooth solutions, given the modelling choice; existence of such solutions not shown | holds; re-derived off the normal gauge to $10^{-11}$ (kinetic and potential parts separately) and $10^{-13}$ |
| Small oscillations: $\omega^2 = \sigma\ge0$, six zero modes with drift solutions (Prop. 9) | computer-assisted (from Prop. 4); numbers computed, least $\omega$ computer-assisted | holds; this is spectral stability of the linearisation only |
| Existence for the nonlinear conservative equations | not shown | agreed |
| Linking number constant while embedded and $v\ne0$ (Prop. 10) | local constancy proved; the energy threshold conditional on the bound in the paper's proof of Theorem 4.4 (not rechecked; $3.4932 - 2.5744 = 0.9188$ is arithmetic on `results/barrier.json`), on a law for $\alpha_{\mathrm{ex}} > 0$ (not written down) and on existence of solutions continuous in $\mathcal D_F$ | holds as a conditional statement |
| Effect of the Möbius term on the linearisation and on Theorem 5 | conditional on differentiability of $E_M$ on $X$, not checked; its gradient and Hessian not derived | agreed |
| Galerkin runs: monotone decay, rate $2\sigma_*$, displaced end state | computed (truncation $n\le5$); not evidence of well-posedness | holds; rerun reproduces `run.txt` exactly |
| A principle inside $F_C$ that singles out one law, its constants $\mu, \nu$, or first versus second order in time | impossible in this sense only: $F_C$ is a function of configurations, with no time variable and no form on velocities, and Prop. 2 shows that it leaves the law undetermined; this is a statement of what data $F_C$ contains, not a no-go theorem | holds with that correction of wording |
| Any dynamics far from the circles (large data, phase slips in time, knotted states) | not shown | agreed |
| Any statement about a physical system | not claimed | agreed |

## 8. In what sense the obstruction is removed, and in what sense it remains

*Removed:* a time-evolution law can be **defined** on top of $F_C$, dissipative or conservative, with explicit equations, a proved dissipation identity or proved conservation laws, a complete linear theory at the three circles, and, for the energy-space gradient flow, a complete nonlinear stability theorem near them.

*Remains:* (1) $F_C$ does not select the law. The metric, its constants and the order in time are added by hand, and different choices give different rates, frequencies and trajectories; this is a fact about $F_C$, not a gap that more work on $F_C$ could close. (2) For the two laws that are local along the curve, the $L^2$ gradient flow and the Lagrangian law, there is no existence theorem here, so every statement about their nonlinear solutions is conditional. (3) Nothing is known away from the circles. (4) The conservative model is not relativistic.

**Proposed wording for item 1 of Section 6** (for James to accept, change or decline):

> **Dynamics.** $F_C$ scores static shapes and does not itself select a time-evolution law: a dissipative law needs a metric on the space of filaments and a conservative law a kinetic energy, and either is added structure that is not unique. With such a choice a law can be written down. At $\alpha_{\mathrm{ex}} = 0$ and for one such choice, a reparametrisation-invariant $L^2$ form with two added constants, $F_C$ decreases along any smooth solution of the gradient flow; energy, momentum, angular momentum and a $U(1)$ charge are constant along any smooth solution of the Lagrangian law; and the linearisation of each law at the circles $X_*^{(0)}$, $X_*^{(\pm 1)}$ of Theorem~\ref{thm:barrier} has no growing mode: apart from the six symmetry modes, every mode decays under the first and oscillates under the second (computer-assisted, as Proposition~\ref{prop:localmin}). For a gradient flow in a non-local energy-space metric tied to the chart of Proposition~\ref{prop:localmin}, shapes near these circles converge exponentially to a displaced circle (a computer-assisted proof is recorded with the paper's code). Existence of solutions of the $L^2$ gradient flow and of the Lagrangian equations, the case $\alpha_{\mathrm{ex}} > 0$, any dynamics away from the circles, and a principle that would single out one law remain open.

The verification pass narrowed this wording in four places: “dissipates” and “conserves” now say “along any smooth solution”, because no solution has been constructed; “is stable” became “has no growing mode”, because the zero modes of the Lagrangian law drift linearly in time and only spectral stability of the linearisation is shown; the energy-space law is called non-local and chart-bound, and its proof computer-assisted; and $\alpha_{\mathrm{ex}} = 0$ now governs every clause, with $\alpha_{\mathrm{ex}} > 0$ listed as open. The earlier draft read: “for the reparametrisation-invariant $L^2$ form the gradient flow dissipates $F_C$, the Lagrangian law conserves energy, momentum, angular momentum and a $U(1)$ charge, and at $\alpha_{\mathrm{ex}} = 0$ the linearisation of each at the circles … is stable apart from the six symmetry modes. For a gradient flow in the energy-space metric, shapes near these circles converge exponentially to a displaced circle (a proof is recorded with the paper's code).” Whether any of it enters the paper, and that no person has checked the proofs, are for James to weigh.

## 9. Reproducing

```
python proofs/obstructions/1-dynamics/dynamics.py     # about one minute; numpy, scipy, sympy, python-flint
```

It reads `filament/` and `proofs/local-minimality/local_minimality.py`, writes `run.txt` beside it, and stops without writing if any guard fails. `geometry.py` holds the shared routines. The run recorded in `run.txt` was made on 14 December 2026. The working copy is a git checkout (an earlier version of this line said it was not): branch `claude/project-thread-wjwjke` at commit `3cb0464629d0`, with `proofs/obstructions/` untracked and nothing else changed (`git status`, read by the verification pass, which reran the script there and obtained the same `run.txt` byte for byte).

The verification pass added four scripts, which import nothing from `dynamics.py` or `geometry.py`; their log is `verify/run_verify.txt`:

```
python proofs/obstructions/1-dynamics/verify/verify_static.py        # Lemma 1, frame orientation, linearised flow against -M^-1 H_n, tables, symbolic closed form
python proofs/obstructions/1-dynamics/verify/verify_conservative.py  # Lemma 7, Lemma 8, Proposition 3, off the normal gauge
python proofs/obstructions/1-dynamics/verify/verify_orbit.py         # Step 1 of Theorem 5: the six orbit directions, kernel of H_0 and H_1
python proofs/obstructions/1-dynamics/verify/verify_gap.py           # interval arithmetic: sigma_* is attained at n = 0, for every n
```
