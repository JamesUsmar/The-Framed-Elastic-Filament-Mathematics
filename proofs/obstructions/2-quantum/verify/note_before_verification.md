# Obstruction 2, quantum probability: what can and cannot be shown

This note is a research attempt on item 2 of Section 6 of the paper, “Quantum probability”. It is Claude's work of 14 December 2026, no person has checked it, and nothing in it changes the paper: the wording at the end is a proposal for James. It does not derive quantum mechanics from $F_C$, and it shows that no such derivation is available along the routes the item names.

**Outcome in one paragraph.** The obstruction is a theorem and not a gap in the paper's work. Any completion of the model in which a measurement outcome is a function of a classical configuration and of the local setting obeys the CHSH bound $|S| \le 2$ (Theorem A1), and the bound degrades only in proportion to how much one side's outcome depends on the far setting (Theorem A2). $F_C$ itself supplies none of the things that would be needed to escape: it defines no time evolution, no probability measure, no measurement and no settings. The Möbius term is non-local as an energy, but it is static and that is a different kind of non-locality from the one Bell's theorem is about (Section A5). The other branch, “quantise the filament”, can be written down, and Part B does so in harmonic order about the circles. It rests on three added postulates (a kinetic term, a Lagrangian, and a constant $\hbar$), so quantum mechanics is put in by hand and nothing is derived. Its numbers (frequencies, collective spectra, a divergent zero-point sum, one computed tunnelling action) are conditional on those postulates.

**Status words.** Each claim is marked: **[proved]** argument written out here in full; **[computer-assisted]** exact symbolic or exact rational computation, script given; **[computed]** floating point, script given; **[conditional]** with the condition stated; **[modelling choice]** an assumption that $F_C$ does not supply; **[not shown]**; **[impossible]** with the reason. Statements about published work that are given from memory are marked **[from memory, unverified]**; no source was opened in this session and none is cited as support.

**What was run.** `sh proofs/obstructions/2-quantum/run_all.sh` runs `bell_ks.py` and `quantise.py` and writes `run.txt`. The working directory was not a git checkout in this session, so no commit can be named; the scripts read `params/model.json`, `results/barrier.json` and the modules `filament/circle.py`, `filament/minimality.py` and `filament/barrier.py` as they stood on 14 December 2026, with python 3.13.18, numpy 2.5.3, scipy 1.18.1, sympy 1.14.0 and mpmath 1.3.0. The optimiser of Q6 may differ in the third figure from run to run on another machine.

---

## Part A. The no-go statements

### A1. The CHSH bound for a classical configuration

**Setting.** Two separated stations, 1 and 2. Station 1 chooses a setting $x \in \{a, a'\}$ and records an outcome in $[-1, 1]$; station 2 chooses $y \in \{b, b'\}$ and does the same. A *classical-configuration model* consists of

- a measurable space $\Lambda$ of complete states. For the filament, $\Lambda$ may be $\mathcal{D}_F$, a product of copies of it, or the space of whole histories of any number of filaments together with any further classical variables, including noise sources;
- a probability measure $\rho$ on $\Lambda$;
- response functions $A(x, y, \lambda)$ and $B(x, y, \lambda)$ with values in $[-1, 1]$: the outcome at each station, or its mean over any local randomness, given the state and the two settings.

The correlations are $E(x, y) = \int_\Lambda A(x, y, \lambda)\,B(x, y, \lambda)\,d\rho(\lambda)$ and $S := E(a,b) + E(a,b') + E(a',b) - E(a',b')$. Three hypotheses:

- **(L) locality** (parameter independence): $A(x, y, \lambda) = A(x, \lambda)$ and $B(x, y, \lambda) = B(y, \lambda)$;
- **(MI) measurement independence**: $\rho$ does not depend on $(x, y)$;
- **(F) factorisation**: given $\lambda$, the local randomness at the two stations is independent, so that the mean of the product of outcomes given $\lambda$ is $A\,B$. For a deterministic model, where outcomes are $\pm 1$-valued functions of $(\lambda, \text{settings})$, (F) holds trivially.

**Theorem A1 [proved].** Under (L), (MI) and (F), $|S| \le 2$.

*Proof.* For every $\lambda$, with $A = A(a,\lambda)$, $A' = A(a',\lambda)$, $B = B(b,\lambda)$, $B' = B(b',\lambda)$ in $[-1,1]$,
$$|A(B + B') + A'(B - B')| \le |B + B'| + |B - B'| = 2\max(|B|, |B'|) \le 2 .$$
By (MI) the four correlations are integrals against the same $\rho$, so $|S| = |\int [A(B+B') + A'(B-B')]\,d\rho| \le 2$. $\square$

The proof uses nothing about $\Lambda$: not its dimension, not its topology, not whether the state is a point, a field or an extended curve, and not how the state evolved before the measurement. In particular:

**Corollary A1′ [proved].** Add to the filament model any dynamics whatever (deterministic or stochastic, conservative or dissipative, with any kinetic term, with or without the Möbius term) and any rule that reads an outcome off the configuration. If the outcome at each station is then a function of the initial state $\lambda$, the local setting and local independent noise, and the settings are chosen independently of $\lambda$, then $|S| \le 2$. *Proof.* Put the noise into $\lambda$; the hypotheses of Theorem A1 hold. $\square$

`bell_ks.py` check A1 enumerates the 16 deterministic local strategies and finds $\max |S| = 2$ **[computer-assisted]**. Check A2 confirms, in exact arithmetic on the singlet state, that quantum mechanics gives $E(a,b) = -\cos(a - b)$ and $|S| = 2\sqrt{2}$ at the standard settings **[computer-assisted]**. That quantum mechanics is the *target* here is the paper's own framing; that experiments agree with it is **[from memory, unverified]** and is not used.

### A2. How much dependence on the far setting is needed

Drop (L) but measure its failure. Let
$$\varepsilon_A := \sup_{x}\int |A(x, b, \lambda) - A(x, b', \lambda)|\,d\rho, \qquad \varepsilon_B := \sup_{y}\int |B(a, y, \lambda) - B(a', y, \lambda)|\,d\rho ,$$
the mean change of one station's outcome when the *other* station's setting is changed. (Each lies in $[0, 2]$.)

**Theorem A2 [proved].** Under (MI) and with the correlations defined as in A1, $|S| \le 2 + 2(\varepsilon_A + \varepsilon_B)$. In particular the quantum value $2\sqrt{2}$ requires $\varepsilon_A + \varepsilon_B \ge \sqrt{2} - 1 \approx 0.414$.

*Proof.* Put $\tilde{A}(x, \lambda) := A(x, b, \lambda)$ and $\tilde{B}(y, \lambda) := B(a, y, \lambda)$, and $\tilde{E}(x,y) := \int \tilde{A}\tilde{B}\,d\rho$. These are local, so $|\tilde{S}| \le 2$ by Theorem A1. For each pair $(x,y)$, since all values lie in $[-1,1]$,
$$|E(x,y) - \tilde{E}(x,y)| \le \int |A(x,y,\lambda) - \tilde{A}(x,\lambda)|\,d\rho + \int |B(x,y,\lambda) - \tilde{B}(y,\lambda)|\,d\rho .$$
The first integral is $0$ when $y = b$ and at most $\varepsilon_A$ when $y = b'$; the second is $0$ when $x = a$ and at most $\varepsilon_B$ when $x = a'$. Summing over the four pairs gives $|S - \tilde{S}| \le 2\varepsilon_A + 2\varepsilon_B$. $\square$

Check A3 of `bell_ks.py` tests the inequality in exact rational arithmetic on 20000 seeded random finite models, a quarter of them local; it holds in all, with least slack $0$ **[computer-assisted, a test and not part of the proof]**.

The consequence for a filament model is quantitative. In the target theory the singlet correlations do not weaken with the distance between the stations **[from memory, unverified; a statement about the target]**. A classical completion that reproduced them would therefore need the far setting to change the near outcome by at least $0.414$ in mean *at every separation*. Any influence that decays with distance fails beyond some separation.

### A3. Determinism, preparability and signalling

**Proposition A3 [proved].** Let a deterministic model have outcomes $A(x,y,\lambda), B(x,y,\lambda) \in \{\pm 1\}$, and suppose every state can be prepared exactly, that is, every point mass $\delta_\lambda$ is an allowed $\rho$. If no preparation lets station 2 signal to station 1 by its choice of setting (the distribution of station 1's outcome never depends on $y$), and likewise in the other direction, then (L) holds, and so $|S| \le 2$ for every preparation.

*Proof.* For $\rho = \delta_\lambda$ the outcome at station 1 is $A(x,y,\lambda)$ with certainty, so no-signalling says $A(x,b,\lambda) = A(x,b',\lambda)$. This holds for every $\lambda$; likewise for $B$. Apply Theorem A1. $\square$

So a deterministic model of definite configurations that is to exceed $|S| = 2$ must do at least one of the following.

| Route | What it means for a filament model | Supplied by $F_C$? |
| --- | --- | --- |
| Violate (L) with exactly preparable states | The far setting changes the near outcome, and the change can be used to signal without delay at any distance | No: $F_C$ has no dynamics and no settings |
| Violate (L) with states that cannot be prepared more sharply than some fixed distribution | A postulated limit on preparing configurations, which hides the influence on average | No: $F_C$ has no probability measure |
| Violate (MI) | The settings are correlated with the filament's state | No: $F_C$ has no settings |
| Drop single definite outcomes | Outcomes are not functions of one configuration | No: this abandons the premise of item 2 |
| Quantise | Replace the configuration by a wave functional (Part B) | No: three added postulates |

The last column is **[proved]** in the trivial sense that $F_C$ is a real-valued function on $\mathcal{D}_F$ and nothing else: equation (4) of the paper defines no map in time, no measure, and no notion of setting or outcome. Whether some *added* dynamics of one of the first three kinds could reproduce the quantum statistics is **[not shown]** either way, and this note does not attempt it; pilot-wave theories are examples of the second kind for particles **[from memory, unverified]**, and they take the wave function as given.

### A4. Non-contextuality (Kochen–Specker, in the Peres–Mermin form)

**Theorem A4 [proved; the operator identities computer-assisted].** There are nine observables on $\mathbb{C}^2 \otimes \mathbb{C}^2$, each with eigenvalues $\pm 1$, arranged in a $3 \times 3$ square
$$\begin{array}{ccc} X \otimes 1 & 1 \otimes X & X \otimes X \\ 1 \otimes Y & Y \otimes 1 & Y \otimes Y \\ X \otimes Y & Y \otimes X & Z \otimes Z \end{array}$$
such that the three in each row and in each column commute, the product of each row and of the first two columns is $+1$, and the product of the third column is $-1$. Consequently no assignment of a value $\nu \in \{\pm 1\}$ to each of the nine observables, independent of which row or column it is measured with, can satisfy $\nu(P)\nu(Q)\nu(R) = \pm 1$ as the operator products require.

*Proof.* The operator identities are checked exactly by `bell_ks.py` (check A4). For the assignment: multiply the six product rules together. The right-hand sides give $(+1)^5(-1) = -1$. On the left every $\nu$ appears twice, once in its row and once in its column, so the product is $+1$. Contradiction. $\square$ (The script also confirms by exhaustion that none of the $512$ assignments works.)

What this blocks is a reading in which a configuration $(\gamma, v)$ carries a pre-existing value for every observable of a four-level quantum system, revealed unchanged by whichever compatible set is measured. What it does *not* block is a classical model in which the outcome depends on the whole measuring arrangement. Contextuality of that kind is cheap for a classical object that the apparatus disturbs, so Theorem A4 is the weaker of the two constraints. The binding one is Theorem A1, because there the “context” is a choice made far away.

### A5. Is the Möbius term a relevant non-locality?

$E_M[\gamma]$ is a double integral over pairs of points of the curve, so the energy density at one point depends on the whole curve. Three remarks, in decreasing order of rigour.

1. **[proved]** It is static. $E_M$ is a function of one curve at one instant; like the rest of $F_C$ it defines no response of one place to a choice made at another. Bell's hypothesis (L) is about such responses. A non-local *energy* and a non-local *dependence of outcomes on settings* are different things, and the first does not imply the second.
2. **[proved, for an extension that is a modelling choice]** $F_C$ is defined for one closed curve. If one extends it to two filaments $\gamma_1, \gamma_2$ by a Möbius-type cross term $c\iint |\gamma_1(s) - \gamma_2(t)|^{-2}\,ds\,dt$, then that term is at most $c\,L_1 L_2 / d^2$ when the curves are a distance $d$ apart, since the integrand is at most $d^{-2}$. It decays with separation. By Theorem A2, an influence carried by a coupling that decays cannot sustain $|S| > 2$ at all separations, unless the dynamics amplifies it without bound; whether some dynamics could is **[not shown]**.
3. **[conditional on an added Newtonian dynamics]** If one adds a dynamics in which forces are gradients of such an energy, the influence of one filament on another is instantaneous. That violates (L) in principle, but for preparable configurations it is exactly the signalling route of Proposition A3, the first row of the table. It would also be in direct tension with item 3 of Section 6, where the target is a relativistic causal structure. Nothing indicates that it would reproduce the specific quantum correlations, and no claim is made.

So the Möbius term does not help. It is worth one sentence in the paper only to prevent the misreading that “non-local term” means “Bell non-local”.

### A6. What classical models *can* do: one spin-1/2

To locate the obstruction exactly, note what is not blocked.

**Proposition A6 [proved].** Fix a unit vector $\psi \in S^2$. Let $\lambda \in S^2$ have probability density $p_\psi(\lambda) = \frac{1}{\pi}\max(\psi\cdot\lambda, 0)$ with respect to area, and let the outcome of a measurement along the unit vector $a$ be $\mathrm{sign}(a\cdot\lambda)$. Then $p_\psi$ is normalised and $P(+1 \mid a) = \tfrac12(1 + \psi\cdot a)$, the quantum probability for a spin-1/2 prepared along $\psi$ and measured along $a$.

*Proof.* Write $H_a = \{\lambda : a\cdot\lambda > 0\}$ and $\max(t, 0) = \tfrac12(t + |t|)$. First, $\int_{H_a} \lambda\,dA = \pi a$ (by symmetry the integral is along $a$, and $\int_{H_a} a\cdot\lambda\,dA = 2\pi\int_0^1 t\,dt = \pi$), so $\int_{H_a} \psi\cdot\lambda\,dA = \pi\,\psi\cdot a$. Second, $|\psi\cdot\lambda|$ is even under $\lambda \to -\lambda$, so its integral over $H_a$ is half its integral over $S^2$, which is $\tfrac12 \cdot 2\pi\int_{-1}^{1}|t|\,dt = \pi$. Hence $P(+1\mid a) = \frac{1}{\pi}\cdot\tfrac12(\pi\,\psi\cdot a + \pi)$. Taking the whole sphere in place of $H_a$ gives $\frac{1}{\pi}\cdot\tfrac12(0 + 2\pi) = 1$. $\square$

Check A5 of `bell_ks.py` confirms this by quadrature on 12 seeded pairs, to $1.4 \times 10^{-4}$ **[computed]**. The model is a known one **[from memory, unverified]**; the proof above is self-contained.

This is a statement about classical models in general. It is *not* a statement that the filament realises this model: no map from $(\gamma, v)$ to $\lambda$, no preparation rule and no measurement rule are given by $F_C$ or proposed here. Its use is to make the paper's item precise: single two-level statistics are not where the obstruction lies. It lies in correlations between separated systems (A1 to A3) and in systems of dimension three or more read non-contextually (A4).

---

## Part B. Quantising the filament, as an added postulate

Everything in this part is **[conditional]** on three modelling choices that $F_C$ does not supply:

- **(M1) a kinetic term [modelling choice].** $T = \tfrac12\int_\gamma \big(\mu\,|\gamma_t^\perp|^2 + \nu\,|\nabla_t^\perp v|^2\big)\,ds$, where $\gamma_t^\perp$ is the velocity of the curve normal to itself and $\nabla_t^\perp v = v_t - (v_t\cdot T)T$ is the normal-bundle covariant time derivative, with constants $\mu, \nu > 0$. Numbers below take $\mu = \nu = 1$.
- **(M2) a second-order conservative dynamics [modelling choice].** The Lagrangian is $T - F_C$, at $\alpha_{\mathrm{ex}} = 0$. (For $\alpha_{\mathrm{ex}} > 0$ the Möbius term adds a non-negative, non-local contribution to each block of the second variation that the repository does not compute; the ordered frequencies below are then lower bounds on the true ones, mode by mode, and are not the frequencies themselves.)
- **(M3) canonical quantisation with a constant $\hbar$ supplied from outside [modelling choice].**

Why this $T$ and not the plain $\tfrac12\int(\mu|\gamma_t|^2 + \nu|v_t|^2)\,ds$ suggested first: the normal velocity is the only part of $\gamma_t$ that survives the quotient by $\mathrm{Diff}^+(S^1)$ that the paper takes, and the covariant derivative $\nabla_t^\perp$ is the time counterpart of the $\nabla_s^\perp$ of equation (2), so that $T$ has the same symmetries as $F_C$, including the global $U(1)$. The plain $|v_t|^2$ adds the square of the tangential part of $v_t$, which at a circle is $\nu r_0^2(\cos(Lk\,\varphi)\,u_t' + \sin(Lk\,\varphi)\,w_t')^2$ (check Q1). For $Lk \neq 0$ this depends on $\varphi$ and on the constant phase of $v$: it breaks the $U(1)$ symmetry and couples Fourier modes $n$ and $n \pm 2Lk$. The choice (M1) is better motivated in that sense only. It is still a choice, and a first-order (gradient-flow or precession) dynamics would be another, with a different quantisation or none.

**Units.** $F_C$ is dimensionless as the paper writes it. Rescaling time by $t \to \kappa t$ changes $(\mu, \nu, \hbar)$ to $(\mu/\kappa^2, \nu/\kappa^2, \hbar/\kappa)$, so the quantised model has exactly two new dimensionless parameters beyond those of $F_C$: $\hbar/\sqrt{\mu}$ and $\nu/\mu$. Neither is fixed by anything in the paper.

### B0. Before quantising: the classical model conserves $Lk$ below the barrier

**Proposition B0 [proved, conditional on Theorem 4.4 of the paper as stated and on (M2) in a weak form].** Let $\alpha_{\mathrm{ex}} > 0$, as in Theorem 4.4, and let $t \mapsto X_t$ be any path, continuous in $\mathcal{D}_F$, along which $F_C[X_t] < E_0 + 3.4932$ (with $E_0 = 2\pi + 4\alpha_{\mathrm{ex}}$; the number is `case3` of `results/barrier.json`). Then $Lk$ is constant along it. In particular, for any added dynamics with $T \ge 0$ that conserves $T + F_C$ (or dissipates it) and has continuous trajectories in $\mathcal{D}_F$, a state started with total energy below $E_0 + 3.4932$ keeps its linking number for all time.

*Proof.* The proof of Theorem 4.4 shows that every configuration in $S_{\mathrm{phase}}$ with $L > 2$ has $F_C \ge E_0 + 3.4932$, and every one with $L \le 2$ has more; and that $Lk$ cannot change along a continuous path in $\mathcal{D}_F$ without meeting $S_{\mathrm{phase}}$. Since $F_C \le T + F_C$, the path never meets $S_{\mathrm{phase}}$. $\square$

So in the classical model, however it is made to move, the three sectors are strictly separated below the threshold. Transitions between them at low energy are a purely quantum question, which is B5. (At $\alpha_{\mathrm{ex}} = 0$ the curve may pass through itself, which changes $Lk$ by two without a phase slip, and the statement fails. The frequencies of B2 to B4 are computed at $\alpha_{\mathrm{ex}} = 0$ and the barrier statements need $\alpha_{\mathrm{ex}} > 0$; this mismatch is a limitation of Part B. The path of B5 lies among circles, where $E_M \equiv 4$, so its action is the same for every $\alpha_{\mathrm{ex}}$.)

### B1. The kinetic form at a circle

In the chart of Proposition 4.5, $\gamma = R_*((1+u)\cos\varphi, (1+u)\sin\varphi, w)$ and $v = (r_0 + \rho)(\cos(Lk\,\varphi + \theta)e_1 + \sin(Lk\,\varphi + \theta)e_2)$.

**Lemma B1 [computer-assisted, exact].** At the circle ($x = 0$), for any velocities $(u_t, w_t, \rho_t, \theta_t)$: the chart velocity $\gamma_t = R_*(u_t e_r + w_t e_z)$ is normal to the curve; $|\gamma_t|^2 = R_*^2(u_t^2 + w_t^2)$; and $v_t = \rho_t\,n_1 + r_0\theta_t\,n_2 - r_0(\cos(Lk\,\varphi)u_t' + \sin(Lk\,\varphi)w_t')\,T$, where $n_1, n_2$ are the unit normal vectors along and across $v$. Hence, under (M1),
$$T_2 = \tfrac12\int_0^{2\pi}\big[\mu R_*^2(u_t^2 + w_t^2) + \nu(\rho_t^2 + r_0^2\theta_t^2)\big]R_*\,d\varphi ,$$
that is, the mass matrix per unit $\varphi$ in the amplitudes $(u, w, \rho, \theta)$ is $m = R_*\,\mathrm{diag}(\mu R_*^2, \mu R_*^2, \nu, \nu r_0^2)$, the same for every Fourier mode.

*Proof.* `quantise.py` check Q1 differentiates the chart symbolically along an arbitrary one-parameter family through the circle and verifies the five identities with zero residual. Because the kinetic energy at a configuration is a quadratic form in the velocities, its value at the circle is exactly this form; no expansion is involved. Because the chart velocity is normal at the circle, the chart's time derivative is there the normal-gauge one. $\square$

### B2. Normal-mode frequencies

With $D^2G(0)[h,h] = 2\pi\,\hat h_0^{\top}H_0\hat h_0 + \pi\sum_{n\ge1}\hat h_n^*H_n\hat h_n$ (Lemma 3 of `proofs/local-minimality/proof.md`) and the same decomposition of $T_2$, the linearised equations of (M2) are $m\,\ddot{\hat h}_n = -H_n\hat h_n$, so the squared frequencies of mode $n$ are the generalised eigenvalues of $(H_n, m)$. Each is real and non-negative because $H_n \ge 0$ (Lemma 4 of that proof) **[conditional on (M1), (M2); computer-assisted through the closed-form $H_n$]**. For $n \ge 1$ each frequency belongs to two real modes (the two travelling directions).

**Closed forms for $Lk = 0$ [computer-assisted through $H_n$; checked numerically for $n = 0..6$ by Q2].** At $\alpha_T = \alpha_K = \alpha_\theta = \tfrac12$, $R_* = r_0 = 1$, the blocks decouple into $u$, $\rho$ and $(w, \theta)$, and with $\mu = \nu = 1$
$$\omega^{(u)}_n = |n^2 - 1|, \qquad \omega^{(\rho)}_n = \sqrt{n^2 + 2\lambda}, \qquad \omega^{(\pm)}_n = n\sqrt{\tfrac12\big(n^2 + 1 \pm \sqrt{n^4 - 2n^2 + 5}\big)} .$$
The zeros are $\omega^{(u)}_1$ (in-plane translation) and $\omega^{(-)}_1$ (tilt), and at $n = 0$ the vertical translation and the phase.

**Table [computed, Q2; $\mu = \nu = 1$, $\lambda = 20$, $\alpha_{\mathrm{ex}} = 0$].**

| $n$ | $Lk = 0$ | $Lk = \pm 1$ |
| --- | --- | --- |
| 0 | 0, 0, 1.000000, 6.324555 | 0, 0, 0.706851, 6.244512 |
| 1 | 0, 0, 1.414214, 6.403124 | 0, 0, 0.981019, 6.288405 |
| 2 | 1.669999, 3.000000, 4.148627, 6.633250 | 0.806222, 1.731889, 2.220597, 6.418776 |
| 3 | 2.809279, 7.000000, 8.000000, 9.061344 | 1.866179, 3.712530, 4.969832, 6.637878 |
| 4 | 3.864975, 7.483315, 15.000000, 16.033152 | 2.662413, 6.715391, 7.115896, 8.809154 |

The lowest non-zero frequency is $1$ for $Lk = 0$ (the breathing mode, $n = 0$) and $0.706851$ for $Lk = \pm1$. The harmonic spectrum of excitations is $\hbar\sum_k \omega_k N_k$ with occupation numbers $N_k \in \{0, 1, 2, \dots\}$, above a ground-state constant that B3 shows is not defined without further input.

For large $n$ two branches are of bending type, $\omega \approx \sqrt{2\alpha_K/\mu}\,n^2/R_*^2$, and two are of wave type, $\omega \approx \sqrt{2\alpha_\theta/\nu}\,n/R_*$ **[computed; the leading coefficients follow from the leading entries of $H_n$]**. The bending branches have unbounded group velocity, so the model of (M1), (M2) has no finite signal speed; this bears on A5 and on item 3 of Section 6.

### B3. The zero-point sum diverges

Let $s_n$ be the sum of the four frequencies of mode $n$. The harmonic ground-state energy with modes up to $N$ is $\hbar\big[\tfrac12\sum\omega_0 + \sum_{n=1}^{N}s_n\big]$.

**Proposition B3 [proved for $Lk = 0$ from the closed forms; conditional on (M1) to (M3)].** For $Lk = 0$ the sum diverges as $N \to \infty$: the $u$ branch alone contributes $\sum_{n=1}^{N}(n^2 - 1) = N(N+1)(2N+1)/6 - N$.

**Asymptotics [computed, Q5, 50-digit arithmetic with a 13-term fit in $1/n$, checked against the closed-form values $a_0 = -1$, $a_{-1} = \lambda - \tfrac12$ for $Lk = 0$ and against direct summation to $N = 300$].** $s_n = a_2n^2 + a_1n + a_0 + a_{-1}/n + a_{-2}/n^2 + \dots$ with

| | $a_2 = 2\sqrt{2\alpha_K/\mu}/R_*^2$ | $a_1 = 2\sqrt{2\alpha_\theta/\nu}/R_*$ | $a_0$ | $a_{-1}$ |
| --- | --- | --- | --- | --- |
| $Lk = 0$ | 2.000000 | 2.000000 | $-1.000000$ | 19.500000 |
| $Lk = \pm1$ | 1.019488 | 1.427927 | $-0.637263$ | 26.236824 |

and so, in units of $\hbar$,
$$\tfrac12\textstyle\sum\omega_0 + \sum_{n=1}^{N}s_n = \tfrac{a_2}{3}N^3 + \tfrac{a_2 + a_1}{2}N^2 + \big(\tfrac{a_2}{6} + \tfrac{a_1}{2} + a_0\big)N + a_{-1}\ln N + c + o(1),$$
with $c = -12.590856$ for $Lk = 0$ and $c = -24.373290$ for $Lk = \pm1$.

Three things follow, all **[computed, conditional on (M1) to (M3)]**.

- The divergence is cubic, with quadratic, linear and logarithmic terms beneath it. Four subtractions are needed before a finite number remains.
- Because $a_{-1} \neq 0$, there is a logarithm. The finite remainder $c$ then depends on the cut-off scheme: replacing $N$ by $\kappa N$ shifts it by $a_{-1}\ln\kappa$. The constants $c$ above belong to the sharp mode-number cut-off only and have no meaning beyond it. Zeta-function regularisation does not remove this, since $\sum 1/n$ sits at its pole. A finite zero-point energy therefore needs at least one renormalisation condition, that is, one more number from outside.
- The difference between the sectors also diverges at equal $N$. At equal *wavenumber* cut-off $\Lambda = N/R_*$ the two leading terms are $\big[\sqrt{2\alpha_K/\mu}/(3\pi)\big]\Lambda^3 L$ and $\big[\sqrt{2\alpha_\theta/\nu}/(2\pi)\big]\Lambda^2 L$ with $L = 2\pi R_*$, with the same coefficients ($0.106103$ and $0.159155$) in both sectors, so on the circles they have the form of a shift of the tension $\alpha_T$. Whether *all* the divergences have the form of the terms of $F_C$, so that the quantised model could be renormalised within its own family, is **[not shown]**: two circles cannot decide it, and no attempt was made beyond them.

So even granted (M1) to (M3), the statement “the ground-state energy of sector $Lk$ is $E_{Lk} + \tfrac{\hbar}{2}\sum\omega$” has no content yet, and neither has any comparison of the sectors' quantum ground-state energies.

### B4. Collective coordinates for the six zero modes

The six zero modes are the tangent space to the orbit of the circle under $SE(3) \times U(1)$ (dimension seven, less the one-dimensional isotropy: a rotation about the ring's axis through $\beta$ equals a phase rotation through $-Lk\,\beta$, and is trivial for $Lk = 0$).

**Lemma B4 [computer-assisted: kernels and Gram matrix checked by Q3 against the closed forms].** The kernel of $H_0$ is spanned by $w_0$ (translation along the axis) and $\theta_0$ (phase). The kernel of $H_1$ is spanned by $k_T = (1, 0, 0, -i\,Lk)$ (in-plane translation: $u = a\cos\varphi/R_*$ carries the phase shift $\theta = Lk\,a\sin\varphi/R_*$ with it) and $k_R = (0, 1, 0, 1)$ (tilt). The kinetic form (M1) restricted to them, in body-frame components of the velocity $V$, the angular velocity $\Omega$ and the phase rate $\dot\theta$, is
$$T_{\mathrm{coll}} = \tfrac12M_z V_3^2 + \tfrac12M_\parallel(V_1^2 + V_2^2) + g\,(V_1\Omega_1 + V_2\Omega_2) + \tfrac12I_\perp(\Omega_1^2 + \Omega_2^2) + \tfrac12I_\theta(\dot\theta - Lk\,\Omega_3)^2,$$
$$M_z = 2\pi\mu R_*, \quad M_\parallel = \pi\Big(\mu R_* + \frac{\nu r_0^2Lk^2}{R_*}\Big), \quad I_\perp = \pi(\mu R_*^3 + \nu r_0^2R_*), \quad g = \pi\nu r_0^2\,Lk, \quad I_\theta = 2\pi\nu r_0^2R_* .$$

| | $M_z$ | $M_\parallel$ | $I_\perp$ | $g$ | $I_\theta$ | $I_{\mathrm{eff}} = I_\perp - g^2/M_\parallel$ |
| --- | --- | --- | --- | --- | --- | --- |
| $Lk = 0$ | 6.283185 | 3.141593 | 6.283185 | 0 | 6.283185 | 6.283185 |
| $Lk = \pm1$ | 8.800429 | 6.586030 | 12.920270 | $\pm3.061522$ | 8.576130 | 11.497119 |

**The answer to “translation gives a free particle with mass = ?”** Under (M1) there is not one mass. Along the axis it is $M_z = \mu L$ (mass per length times length). In the plane of the ring it is $M_\parallel = \tfrac12\mu L + \pi\nu r_0^2Lk^2/R_*$: half of $\mu L$, because only the normal part of the velocity counts, plus a part carried by the winding of $v$. For $Lk = \pm1$ translation in the plane is also coupled to tilting about the same axis, with a sign set by the sign of $Lk$. The inertia is anisotropic because (M1) is reparametrisation-invariant and not Galilean-invariant; with the plain material term $\tfrac12\mu\int|\gamma_t|^2ds$ the rigid-translation mass would be $\mu L$ in every direction **[proved: $\tfrac12\mu\int|V|^2ds = \tfrac12\mu LV^2$]**, at the price of the tangential sliding modes, which this note does not analyse. In every case the mass is the coefficient of a term that was added by hand, times a length that $F_C$ does fix. $F_C$ supplies no inertial mass.

**Collective spectrum [conditional on (M1) to (M3), on quantising the orbit by its Laplace–Beltrami operator, and on the adiabatic separation of the zero modes from the oscillators; derivation in outline, not a theorem].** The canonical momenta are $P_3 = M_zV_3$, $P_a = M_\parallel V_a + g\,\Omega_a$, $J_a = I_\perp\Omega_a + g\,V_a$ ($a = 1, 2$), $p_\theta = I_\theta(\dot\theta - Lk\,\Omega_3)$ and $J_3 = -Lk\,p_\theta$; the last is a constraint, the expression of the isotropy. Since $v$ returns to itself when $\theta \to \theta + 2\pi$, wave functions are $2\pi$-periodic in $\theta$, and so

- **the momentum conjugate to the $U(1)$ phase is quantised in integers: $p_\theta = \hbar m$, $m \in \mathbb{Z}$ [proved, given (M1) to (M3): the spectrum of $-i\hbar\,\partial_\theta$ on $L^2(S^1)$]**;
- inverting the quadratic form, at total momentum zero the energy is
$$E(J, m) = \frac{\hbar^2m^2}{2I_\theta} + \frac{\hbar^2\big[J(J+1) - Lk^2m^2\big]}{2I_{\mathrm{eff}}}, \qquad J \in \{|Lk\,m|, |Lk\,m| + 1, \dots\},$$
each level $(2J+1)$-fold degenerate. For $Lk = 0$ this is a linear rotor with $I_\perp = 2\pi$ and an independent phase rotor: $E/\hbar^2 = 0.079577\,m^2 + 0.079577\,J(J+1)$. For $Lk = \pm1$ the phase quantum number is locked to the body-axis projection of the angular momentum, $K = -Lk\,m$, as for a symmetric top: $E/\hbar^2 = 0.058301\,m^2 + 0.043489\,[J(J+1) - m^2]$ **[computed, Q4]**. An additive constant of order $\hbar^2$ from operator ordering is undetermined, and is in any case swamped by the undefined constant of B3.

Two cautions. First, $m$ is the quantum number of the $U(1)$ symmetry of $F_C$; calling it a charge would be target language, and nothing couples it to an electromagnetic field (item 4 of Section 6). Second, $J$ is an integer here because wave functions were taken single-valued on the orbit. For $Lk = \pm1$ the orbit's rotational part is a copy of $SO(3)$, which is not simply connected, and a double-valued quantisation with half-integer $J$ and $m$ would be a further, separate postulate. Whether the full configuration space allows it is **[not shown]**. One fact is **[proved]**: scaling $v \to (1-t)v$ is a continuous deformation of $\mathcal{D}_F$ onto the set $v \equiv 0$ that keeps $F_C$ finite (finite energy at $v = 0$ is exactly the paper's finite-barrier property), so $\mathcal{D}_F$ has the homotopy type of the space of admissible curves alone, and the sectors of different $Lk$ are not separate components. If that space of unknotted curves modulo reparametrisation is simply connected, as I recall from the literature on spaces of unknots **[from memory, unverified]**, then no double-valued quantisation exists on $\mathcal{D}_F/\mathrm{Diff}^+(S^1)$ and the model has integer angular momentum only.

### B5. Tunnelling between $Lk = \pm1$ and $Lk = 0$

By B0 the classical model has no transition below the threshold. Under (M1) to (M3) the standard semiclassical estimate **[conditional; the WKB form is a heuristic in infinitely many dimensions, not a theorem, and the prefactor is not computed]** for the decay of the $Lk = \pm1$ state, which lies above the $Lk = 0$ state by $E_{\pm1} - E_0 = 2.5744$, is
$$\text{amplitude} \sim e^{-S/\hbar}, \qquad \text{rate} \sim e^{-2S/\hbar}, \qquad S = \inf_{\text{paths}}\int\sqrt{2\,(F_C - E_{\pm1})}\;d\ell ,$$
where $d\ell$ is arc length in the kinetic metric of (M1) and the path runs from $X_*^{(\pm1)}$ to the first point beyond the barrier where $F_C = E_{\pm1}$.

What Theorem 4.4 gives and does not give:

- It brackets the *height* of the barrier: along every path $\sup(F_C - E_{\pm1}) \ge 0.9188$ (proved in the paper), $\ge 1.4067$ after its numerical minimisation, and $\le 2.4476$ along the computed circular path.
- **It does not bound $S$ [not shown].** $S$ needs the *width* of the barrier in the kinetic metric as well as its height, and $F_C$ is not continuous in that metric (an $L^2$-small, high-frequency change of the configuration changes the energy by a large amount), so a lower bound on the height does not give one on the action. I found no rigorous lower bound on $S$, and I have not even shown $S > 0$. I expect $S > 0$, on the scaling argument that pinching $|v|$ to zero over a width $\delta$ costs energy of order $\alpha_\theta/\delta$ over a kinetic length of order $\sqrt{\nu R\,\delta}$, whose product in the action is independent of $\delta$; that is a heuristic.
- **One computed path [computed, Q6].** Inside the planar circular family of `filament/barrier.py` (radius $R$ and a complex normal field $\psi(\varphi)$ on $N = 128$ points), where $d\ell^2 = R\,[2\pi\mu\,dR^2 + \nu\int|d\psi|^2d\varphi]$, a polygonal path of 60 vertices optimised by L-BFGS has $S \approx 3.75$ at $\mu = \nu = 1$, reaches $F_C - E_{+1} = 2.53$ at its highest point (the family's saddle is at $2.448$), and has kinetic length $3.04$ under the barrier. The straight path has $S = 12.39$. So within this family $\inf S \lesssim 3.75$; the value is the action of one discretised path, it is not converged to more than about two figures (exploratory runs with 64 or 128 points and 60 or 120 vertices, not kept in `run.txt`, gave $3.74$ to $3.82$), and paths outside the family could be shorter. $S$ scales as $\sqrt{\kappa}$ under $(\mu, \nu) \to \kappa(\mu, \nu)$.

In order-of-magnitude form, then: the suppression is $\exp(-2S/\hbar)$ with $S$ unknown, of order a few in the paper's units if $\mu = \nu = 1$, and at most about $3.75$ within the circular family. The semiclassical picture is self-consistent only for $\hbar \ll S$ and $\hbar\,\omega_{\min} \ll$ the barrier, with $\omega_{\min} = 0.707$; for $\hbar$ of order one in these units the harmonic and WKB results above mean nothing. $\hbar$ is not fixed by anything in the paper.

---

## Part C. Conclusion

**What is established.**

1. The obstruction is a theorem, not a gap. No completion of the model by dynamics, by noise or by a probability measure on configurations can exceed $|S| = 2$ while outcomes are functions of the configuration and the local setting and settings are free (Theorem A1, Corollary A1′). A static functional cannot remove it, because it supplies none of the objects the theorem is about.
2. Escaping it classically has a quantified price: the far setting must change the near outcome by at least $\sqrt2 - 1$ in mean at every distance (Theorem A2), and if configurations can be prepared exactly this is signalling without delay (Proposition A3). The Möbius term is not such a mechanism (A5).
3. The obstruction is specific. Single spin-1/2 statistics have a classical model (Proposition A6); contextuality alone is a weak constraint on a disturbed classical object (A4). The binding constraint is on correlations between separated systems.
4. A quantised version can be written down, as three added postulates. In harmonic order it has a definite excitation spectrum (B2), an integer-quantised $U(1)$ momentum and a rotor band locked to it (B4), a zero-point energy that is cubically divergent with a logarithm, hence undefined without at least one further input (B3), and a tunnelling suppression $e^{-2S/\hbar}$ with $S$ not bounded here (B5). Classically, $Lk$ is exactly conserved below the barrier (B0).

**What is not shown or is impossible.**

- **[impossible]** Reproducing the CHSH violation with any local, measurement-independent, single-outcome completion of the classical model: Theorem A1.
- **[not shown]** That any non-local or setting-correlated classical dynamics for the filament reproduces quantum statistics. None is proposed.
- **[not shown]** Anything about two entangled quantised filaments. Quantising gives a Hilbert space, in which entanglement is available by assumption; no state, measurement or correlation was computed, and to say the quantised model “violates Bell inequalities” would only restate that quantum mechanics was assumed.
- **[not shown]** A lower bound on, or the positivity of, the tunnelling action $S$; the WKB prefactor; convergence of the computed path beyond two figures.
- **[not shown]** Renormalisability of the zero-point divergences; any finite ground-state energy; any quantity at $\alpha_{\mathrm{ex}} > 0$; anything beyond harmonic order; anything at other parameter values.
- **[not shown]** Half-integer angular momentum. The orbit quantisation gives integers; the remark on the topology of the configuration space rests on a recalled result.
- **[modelling choice]** The kinetic term (M1), including the values $\mu = \nu = 1$; the second-order Lagrangian (M2); $\hbar$ (M3). Every number in Part B changes with them.

**Weak points of this note.** The proofs of Part A are short and standard, and I am confident of them. Part B leans on the closed-form $H_n$ of the repository (cross-checked there against finite differences) and on my derivation of the collective Hamiltonian, which is the usual rigid-body one and is given in outline only; the sign conventions of $g$ and of $K = -Lk\,m$ do not affect the spectrum at zero momentum. The numbers of Q6 come from an optimiser and are an upper estimate only.

## Proposed wording for item 2 of Section 6

For James to decide; it claims no more than Part A proves and Part B computes.

> **Quantum probability.** A classical configuration $(\gamma, v)$ in $\mathbb{R}^3$ carries definite local values, and this is an obstruction by theorem and not a gap in the present analysis: whatever dynamics and whatever probability measure on configurations are added to $F_C$, if each outcome is a function of the configuration and of the local setting, and the settings are chosen independently of the configuration, then the CHSH combination of correlations satisfies $|S| \le 2$, whereas the quantum target is $2\sqrt{2}$; exceeding $2$ requires the far setting to change the near outcome by at least $\sqrt{2} - 1$ in mean at every separation. $F_C$ supplies no dynamics, no measure and no settings, and its Möbius term is non-local as a static energy only, which is not the non-locality at issue. The filament can instead be quantised, but only by adding a kinetic term, a Lagrangian and a constant $\hbar$, none of which $F_C$ provides; that postulates quantum probability and does not derive it, and even then the zero-point energy of the circular states diverges and the tunnelling rate between linking numbers is fixed only up to an action that this paper does not bound.

A shorter alternative keeps the present item and changes only its last clause: “… locality and non-contextuality; static energy basins supply neither, and by the CHSH bound no local classical completion of them can.”

If the first wording is adopted, the paper's rule that numbers come from `results/` means that $2$, $2\sqrt2$ and $\sqrt2 - 1$ stay as exact symbols, as above, and no computed number of Part B is quoted.

## Files

- `note.md`: this note.
- `bell_ks.py`: checks A1 to A5 of Part A.
- `quantise.py`: checks and numbers Q1 to Q6 of Part B.
- `run_all.sh`: runs both and writes `run.txt`.
- `run.txt`: the log of the run recorded here.
