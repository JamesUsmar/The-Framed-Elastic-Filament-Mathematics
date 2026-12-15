# Obstruction 2, quantum probability: what can and cannot be shown

This note is a research attempt on item 2 of Section 6 of the paper, “Quantum probability”. It is Claude's work of 14 December 2026, no person has checked it, and nothing in it changes the paper: the wording at the end is a proposal for James. A second, adversarial pass by Claude on the same day re-derived its steps with fresh code (`verify/`); what that pass changed is listed under “Verification” near the end, and the status table there is the one to read. It does not derive quantum mechanics from $F_C$, and it shows that no such derivation is available along the routes the item names.

**Outcome in one paragraph.** The first route the item names is closed by a theorem, under stated hypotheses, and is not a gap in the paper's work. Any completion of the model in which a measurement outcome is a function of a classical configuration, of the local setting and of local independent noise, with the settings chosen independently of the configuration, obeys the CHSH bound $|S| \le 2$ (Theorem A1), and the bound degrades only in proportion to how much the outcomes depend in mean on the far settings (Theorem A2). Completions outside those hypotheses are not excluded and none is analysed. $F_C$ itself supplies none of the things that would be needed to escape: it defines no time evolution, no probability measure, no measurement and no settings. The Möbius term is non-local as an energy, but it is static, and a non-local energy is a different thing from the dependence of outcomes on far settings that Bell's theorem is about (Section A5); what a dynamics built on it could do is not shown. The other branch, “quantise the filament”, can be written down, and Part B does so in harmonic order about the circles. It rests on three added postulates (a kinetic term, a Lagrangian, and a constant $\hbar$), so quantum mechanics is put in by hand and nothing is derived. Its numbers (frequencies, collective spectra, a divergent zero-point sum, one computed tunnelling action) are conditional on those postulates.

**Status words.** Each claim is marked: **[proved]** argument written out here in full; **[computer-assisted]** exact symbolic or exact rational computation, script given; **[computed]** floating point, script given; **[conditional]** with the condition stated; **[modelling choice]** an assumption that $F_C$ does not supply; **[not shown]**; **[impossible]** with the reason. Statements about published work that are given from memory are marked **[from memory, unverified]**; no source was opened in this session and none is cited as support.

**What was run.** `sh proofs/obstructions/2-quantum/run_all.sh` runs `bell_ks.py` and `quantise.py` and writes `run.txt`. The run was made at commit `3cb0464` of `main`, with this directory not yet committed; the scripts read `params/model.json`, `results/barrier.json` and the modules `filament/circle.py`, `filament/minimality.py` and `filament/barrier.py` as they stood on 14 December 2026, with python 3.13.18, numpy 2.5.3, scipy 1.18.1, sympy 1.14.0 and mpmath 1.3.0. The optimiser of Q6 may differ in the third figure from run to run on another machine. The verification scripts are run one by one from `verify/` (`python verify_a.py` and so on); their log is `verify/run_verify.txt`.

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

**Theorem A2 [proved].** Under (MI) and with the correlations defined as in A1, that is, $E(x,y) = \int A(x,y,\lambda)B(x,y,\lambda)\,d\rho$ (factorisation given $\lambda$ and both settings), $|S| \le 2 + 2(\varepsilon_A + \varepsilon_B)$. In particular the quantum value $2\sqrt{2}$ requires $\varepsilon_A + \varepsilon_B \ge \sqrt{2} - 1 \approx 0.414$. The threshold is on the sum over the two stations and belongs to the value $2\sqrt2$; any $|S| > 2$ needs only $\varepsilon_A + \varepsilon_B \ge (|S| - 2)/2 > 0$.

*Proof.* Put $\tilde{A}(x, \lambda) := A(x, b, \lambda)$ and $\tilde{B}(y, \lambda) := B(a, y, \lambda)$, and $\tilde{E}(x,y) := \int \tilde{A}\tilde{B}\,d\rho$. These are local, so $|\tilde{S}| \le 2$ by Theorem A1. For each pair $(x,y)$, since all values lie in $[-1,1]$,
$$|E(x,y) - \tilde{E}(x,y)| \le \int |A(x,y,\lambda) - \tilde{A}(x,\lambda)|\,d\rho + \int |B(x,y,\lambda) - \tilde{B}(y,\lambda)|\,d\rho .$$
The first integral is $0$ when $y = b$ and at most $\varepsilon_A$ when $y = b'$; the second is $0$ when $x = a$ and at most $\varepsilon_B$ when $x = a'$. Summing over the four pairs gives $|S - \tilde{S}| \le 2\varepsilon_A + 2\varepsilon_B$. $\square$

Check A3 of `bell_ks.py` tests the inequality in exact rational arithmetic on 20000 seeded random finite models, a quarter of them local; it holds in all, with least slack $0$ **[computer-assisted, a test and not part of the proof]**.

**Remark (the bound is attained) [proved, by example; added at verification].** Take two states of weight $\tfrac12$. In the first, $B \equiv 1$ and $A = 1$ except $A(a', b') = -1$; in the second, $B(b) = 1$, $B(b') = -1$ and $A = 1$ except $A(a, b') = -1$. Each state has all four products equal to $(1, 1, 1, -1)$, so $S = 4$, while $\varepsilon_B = 0$ and $\varepsilon_A = \max(\tfrac12\cdot 2, \tfrac12\cdot 2) = 1$: the bound $2 + 2\cdot 1$ is met. Mixing this model with weight $p$ and the local model $A \equiv B \equiv 1$ ($S = 2$) with weight $1 - p$ gives $S = 2 + 2p$ and $\varepsilon_A + \varepsilon_B = p$ for every $p \in [0,1]$ (`verify/verify_a.py`, check VA3, exact). So the constant of Theorem A2 cannot be improved, and one station may have $\varepsilon = 0$. The example matches the number $S$ only; it does not reproduce the four singlet correlations, and whether $\sqrt2 - 1$ suffices for those is **[not shown]**.

The consequence for a filament model is quantitative. In the target theory the singlet correlations do not weaken with the distance between the stations **[from memory, unverified; a statement about the target]**. A classical completion that reproduced them would therefore need $\varepsilon_A + \varepsilon_B \ge 0.414$ *at every separation*: the mean changes of the two near outcomes under a change of the far setting, added over the two stations, must not fall below that. A model in which $\varepsilon_A + \varepsilon_B$ decays with distance fails beyond some separation. (Here $\varepsilon$ measures the response of *outcomes*; it is not an energy or a force, and a bound on a coupling energy does not by itself bound it. See A5.)

### A3. Determinism, preparability and signalling

**Proposition A3 [proved].** Let a deterministic model have outcomes $A(x,y,\lambda), B(x,y,\lambda) \in \{\pm 1\}$, and suppose every state can be prepared exactly, that is, every point mass $\delta_\lambda$ is an allowed $\rho$. If no preparation lets station 2 signal to station 1 by its choice of setting (the distribution of station 1's outcome never depends on $y$), and likewise in the other direction, then (L) holds, and so $|S| \le 2$ for every preparation.

*Proof.* For $\rho = \delta_\lambda$ the outcome at station 1 is $A(x,y,\lambda)$ with certainty, so no-signalling says $A(x,b,\lambda) = A(x,b',\lambda)$. This holds for every $\lambda$; likewise for $B$. Apply Theorem A1. $\square$

So a deterministic model of definite configurations that is to exceed $|S| = 2$ must do at least one of the following.

| Route | What it means for a filament model | Supplied by $F_C$? |
| --- | --- | --- |
| Violate (L) with exactly preparable states | The far setting changes the near outcome, and the change can be used to signal; without delay and at any distance if the model is to match the target at space-like separation | No: $F_C$ has no dynamics and no settings |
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

$E_M[\gamma]$ is a double integral over pairs of points of the curve, so the energy density at one point depends on the whole curve. Three remarks, in decreasing order of rigour. Only the first is a statement about $F_C$ itself.

1. **[proved]** It is static. $E_M$ is a function of one curve at one instant; like the rest of $F_C$ it defines no response of one place to a choice made at another. Bell's hypothesis (L) is about such responses. A non-local *energy* and a non-local *dependence of outcomes on settings* are different things, and the first does not imply the second.
2. **[the energy bound proved, for an extension that is a modelling choice; its bearing on Bell's theorem not shown]** $F_C$ is defined for one closed curve. If one extends it to two filaments $\gamma_1, \gamma_2$ by a Möbius-type cross term $c\iint |\gamma_1(s) - \gamma_2(t)|^{-2}\,ds\,dt$, then that term is at most $c\,L_1 L_2 / d^2$ when the curves are a distance $d$ apart, since the integrand is at most $d^{-2}$. The coupling *energy* decays with separation. That does not show that the *response* $\varepsilon_A + \varepsilon_B$ of Theorem A2 decays: an outcome is $\pm1$, and a dynamics can turn an arbitrarily small force into a changed outcome (sensitive dependence, or a long time). So the step from “the energy decays” to “cannot sustain $|S| > 2$ at all separations” is **[not shown]**; it would hold for a dynamics in which $\varepsilon$ is bounded by a function of the coupling energy that tends to zero, which is a further assumption. (The first version of this note marked the whole item as proved; the verification downgraded it.)
3. **[conditional on an added Newtonian dynamics]** If one adds a dynamics in which forces are gradients of such an energy, the influence of one filament on another is instantaneous. That violates (L) in principle, but for preparable configurations it is exactly the signalling route of Proposition A3, the first row of the table. It would also be in direct tension with item 3 of Section 6, where the target is a relativistic causal structure. Nothing indicates that it would reproduce the specific quantum correlations, and no claim is made.

So the Möbius term, as it stands in $F_C$, supplies no mechanism: it is a static energy of one curve (remark 1). What a dynamics built on a two-curve version of it could do is open (remarks 2 and 3); if it violated (L) with preparable states it would signal. It is worth one sentence in the paper only to prevent the misreading that “non-local term” means “Bell non-local”.

### A6. What classical models *can* do: one spin-1/2

To locate the obstruction exactly, note what is not blocked.

**Proposition A6 [proved].** Fix a unit vector $\psi \in S^2$. Let $\lambda \in S^2$ have probability density $p_\psi(\lambda) = \frac{1}{\pi}\max(\psi\cdot\lambda, 0)$ with respect to area, and let the outcome of a measurement along the unit vector $a$ be $\mathrm{sign}(a\cdot\lambda)$. Then $p_\psi$ is normalised and $P(+1 \mid a) = \tfrac12(1 + \psi\cdot a)$, the quantum probability for a spin-1/2 prepared along $\psi$ and measured along $a$.

*Proof.* Write $H_a = \{\lambda : a\cdot\lambda > 0\}$ and $\max(t, 0) = \tfrac12(t + |t|)$. First, $\int_{H_a} \lambda\,dA = \pi a$ (by symmetry the integral is along $a$, and $\int_{H_a} a\cdot\lambda\,dA = 2\pi\int_0^1 t\,dt = \pi$), so $\int_{H_a} \psi\cdot\lambda\,dA = \pi\,\psi\cdot a$. Second, $|\psi\cdot\lambda|$ is even under $\lambda \to -\lambda$, so its integral over $H_a$ is half its integral over $S^2$, which is $\tfrac12 \cdot 2\pi\int_{-1}^{1}|t|\,dt = \pi$. Hence $P(+1\mid a) = \frac{1}{\pi}\cdot\tfrac12(\pi\,\psi\cdot a + \pi)$. Taking the whole sphere in place of $H_a$ gives $\frac{1}{\pi}\cdot\tfrac12(0 + 2\pi) = 1$. $\square$

Check A5 of `bell_ks.py` confirms this by quadrature on 12 seeded pairs, to $1.4 \times 10^{-4}$ **[computed]**. The model is a known one **[from memory, unverified]**; the proof above is self-contained.

This is a statement about classical models in general. It is *not* a statement that the filament realises this model: no map from $(\gamma, v)$ to $\lambda$, no preparation rule and no measurement rule are given by $F_C$ or proposed here. Its use is to make the paper's item precise: single two-level statistics are not where the obstruction lies. It lies in correlations between separated systems (A1 to A3) and in non-contextual readings of larger systems: A4 shows this for dimension four; that it already holds in dimension three is the Kochen–Specker theorem itself **[from memory, unverified; not proved here]**. Proposition A6 covers projective measurements of one spin-1/2 in a pure state (and mixtures of such states, by mixing the densities); it says nothing about generalised measurements or about sequences of measurements.

---

## Part B. Quantising the filament, as an added postulate

Everything in this part is **[conditional]** on three modelling choices that $F_C$ does not supply:

- **(M1) a kinetic term [modelling choice].** $T = \tfrac12\int_\gamma \big(\mu\,|\gamma_t^\perp|^2 + \nu\,|\nabla_t^\perp v|^2\big)\,ds$, where $\gamma_t^\perp$ is the velocity of the curve normal to itself and $\nabla_t^\perp v = v_t - (v_t\cdot T)T$ is the normal-bundle covariant time derivative, with constants $\mu, \nu > 0$. Numbers below take $\mu = \nu = 1$.
- **(M2) a second-order conservative dynamics [modelling choice].** The Lagrangian is $T - F_C$, at $\alpha_{\mathrm{ex}} = 0$. (For $\alpha_{\mathrm{ex}} > 0$ the Möbius term adds a non-negative, non-local contribution to each block of the second variation that the repository does not compute; the ordered frequencies below are then lower bounds on the true ones, mode by mode, and are not the frequencies themselves. This is inferred from $E_M \ge 4$ with equality at circles, as the paper uses it, and from the invariance of $E_M$ under rotation about the ring's axis; the second variation of $E_M$ was not computed.)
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

With $D^2G(0)[h,h] = 2\pi\,\hat h_0^{\top}H_0\hat h_0 + \pi\sum_{n\ge1}\hat h_n^*H_n\hat h_n$ (Lemma 3 of `proofs/local-minimality/proof.md`) and the same decomposition of $T_2$, the linearised equations of (M2) are $m\,\ddot{\hat h}_n = -H_n\hat h_n$, so the squared frequencies of mode $n$ are the generalised eigenvalues of $(H_n, m)$. Each is real and non-negative because $H_n \ge 0$: Lemma 4 of that proof gives positivity for $n \ge 2$ and on the slice for $n = 0, 1$, and the two-dimensional kernels of Lemma B4 are complementary to the slice **[conditional on (M1), (M2); computer-assisted through the closed-form $H_n$]**. The frequencies of the table below were also recomputed at the verification without the closed-form $H_n$, from $F_C$ and (M1) written directly in $\mathbb{R}^3$ on a spectral grid (`verify/verify_b_modes.py`), and agree to $3 \times 10^{-6}$ **[computed]**. For $n \ge 1$ each frequency belongs to two real modes (the two travelling directions).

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

**Proposition B3 [proved for $Lk = 0$ from the closed forms; conditional on (M1) to (M3)].** For $Lk = 0$ the sum diverges as $N \to \infty$: the $u$ branch alone contributes $\sum_{n=1}^{N}(n^2 - 1) = N(N+1)(2N+1)/6 - N$. For $Lk = \pm1$ it diverges too **[proved from the closed-form $H_n$; added at verification]**: the largest generalised eigenvalue of $(H_n, m)$ is at least the Rayleigh quotient $(H_n)_{uu}/m_{uu}$, whose leading term is $2\alpha_K n^4/(\mu R_*^4)$, so $s_n \ge c\,n^2$ for large $n$ with $c > 0$.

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
- The difference between the sectors also diverges at equal $N$. At equal *wavenumber* cut-off $\Lambda = N/R_*$ the terms of order $\Lambda^3$ and $\Lambda^2$ are $\big[\sqrt{2\alpha_K/\mu}/(3\pi)\big]\Lambda^3 L$, $\big[\sqrt{2\alpha_\theta/\nu}/(2\pi)\big]\Lambda^2 L$ and $\sqrt{2\alpha_K/\mu}\,\Lambda^2$, with $L = 2\pi R_*$ and with the same coefficients ($0.106103$, $0.159155$ and $1$) in both sectors. The first two are proportional to the length, so on the circles they have the form of a shift of the tension $\alpha_T$; the third does not scale with the length (it is $\tfrac12 a_2N^2$, the end-point term of the sharp cut-off; the first version of this note left it out) and has the form of an additive constant, which is not a term of $F_C$ but cancels between sectors. Whether *all* the divergences have the form of the terms of $F_C$, so that the quantised model could be renormalised within its own family, is **[not shown]**: two circles cannot decide it, and no attempt was made beyond them.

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

- **the momentum conjugate to the $U(1)$ phase is quantised in integers: $p_\theta = \hbar m$, $m \in \mathbb{Z}$ [conditional on (M1) to (M3) and on single-valued wave functions; given those it is the spectrum of $-i\hbar\,\partial_\theta$ on $L^2(S^1)$]**;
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

1. The first route of the item is closed by a theorem, not left as a gap. No completion of the model by dynamics, by noise or by a probability measure on configurations can exceed $|S| = 2$ while outcomes are functions of the configuration, the local setting and local independent noise, and settings are free (Theorem A1, Corollary A1′). A static functional cannot remove it, because it supplies none of the objects the theorem is about.
2. Escaping it classically has a quantified price: to reach $2\sqrt2$ the far settings must change the near outcomes by at least $\sqrt2 - 1$ in mean, added over the two stations, at every distance at which the target value is to be reached (Theorem A2, which is sharp for the number $S$), and in a deterministic model whose configurations can be prepared exactly any such dependence can be used to signal (Proposition A3). The Möbius term as it stands in $F_C$ is a static energy and supplies no such dependence; what a dynamics built on it could do is not shown (A5).
3. The obstruction is specific. Projective statistics of a single spin-1/2 have a classical model (Proposition A6); non-contextual value assignments fail for a four-level system (Theorem A4), which a classical object disturbed by its apparatus need not respect. The constraint that no local classical completion escapes is the one on correlations between separated systems.
4. A quantised version can be written down, as three added postulates. In harmonic order it has a definite excitation spectrum (B2), an integer-quantised $U(1)$ momentum and a rotor band locked to it (B4), a zero-point energy that is cubically divergent with a logarithm, hence undefined without at least one further input (B3), and a tunnelling suppression $e^{-2S/\hbar}$ with $S$ not bounded here (B5). Classically, $Lk$ is exactly conserved below the barrier (B0).

**What is not shown or is impossible.**

- **[impossible]** Reproducing the CHSH violation with any local, measurement-independent, single-outcome completion of the classical model: Theorem A1.
- **[not shown]** That any non-local or setting-correlated classical dynamics for the filament reproduces quantum statistics. None is proposed.
- **[not shown]** Anything about two entangled quantised filaments. Quantising gives a Hilbert space, in which entanglement is available by assumption; no state, measurement or correlation was computed, and to say the quantised model “violates Bell inequalities” would only restate that quantum mechanics was assumed.
- **[not shown]** A lower bound on, or the positivity of, the tunnelling action $S$; the WKB prefactor; convergence of the computed path beyond two figures.
- **[not shown]** Renormalisability of the zero-point divergences; any finite ground-state energy; any quantity at $\alpha_{\mathrm{ex}} > 0$; anything beyond harmonic order; anything at other parameter values.
- **[not shown]** That a decaying two-filament coupling energy implies a decaying response $\varepsilon$ (A5, remark 2); that $\sqrt2 - 1$ suffices to reproduce the singlet correlations and not only the number $S$.
- **[not shown]** Half-integer angular momentum. The orbit quantisation gives integers; the remark on the topology of the configuration space rests on a recalled result.
- **[modelling choice]** The kinetic term (M1), including the values $\mu = \nu = 1$; the second-order Lagrangian (M2); $\hbar$ (M3). Every number in Part B changes with them.

**Weak points of this note.** The proofs of Part A are short and standard, and I am confident of them. Part B leans on the closed-form $H_n$ of the repository (cross-checked there against finite differences) and on my derivation of the collective Hamiltonian, which is the usual rigid-body one and is given in outline only; the sign conventions of $g$ and of $K = -Lk\,m$ do not affect the spectrum at zero momentum. The numbers of Q6 come from an optimiser and are an upper estimate only.

## Verification (adversarial pass, 14 December 2026)

A second pass by Claude, set to refute the note, read it line by line, reran `bell_ks.py` and `quantise.py` (the log reproduced `run.txt` character for character before any change), and re-derived the main steps with fresh code in `verify/`. No person has checked either pass. What the pass rests on: run in that session, as logged in `verify/run_verify.txt`.

**Reproduced independently.**

- Part A: the pointwise CHSH inequality; Theorem A2 and the pair-by-pair accounting of its proof on 20000 seeded models with rational responses in $[-1,1]$ (the first script tested $\pm1$ only); the Peres–Mermin square; Proposition A6 by exact integration; the cross-term bound (`verify/verify_a.py`).
- Lemma B1, the table of B2 and the inertias of B4, from $F_C$ and (M1) written frame-free in $\mathbb{R}^3$ on a spectral grid, without `filament/minimality.py`: frequencies to $3\times10^{-6}$, inertias (on true rigid motions) to $10^{-9}$ (`verify/verify_b_modes.py`).
- B3: $a_0 = -1$, $a_{-1} = \lambda - \tfrac12$ for $Lk = 0$ symbolically; $c = -12.590856$ by extrapolation in $N$ with no fit; the $Lk = \pm1$ coefficients and constant to the accuracy of double precision ($a_{-1}$ to $2\times10^{-3}$, $c$ to $10^{-3}$) (`verify/verify_b_sums.py`).
- B5: the path of Q6 re-integrated with separately written energy and metric, 8-point Gauss–Legendre on 400 sub-intervals per edge, on the 128-point grid and on the continuum energy of the same band-limited fields: $S = 3.7521$, highest excess $2.5310$, length $3.0427$; the path joins winding $1$ to winding $0$ and passes $|\psi| = 0.007$ (`verify/verify_b_wkb.py`).

**Errors found and corrected in this note.**

1. *A2 and the proposed wording.* “Exceeding 2 requires the far setting to change the near outcome by at least $\sqrt2 - 1$” was wrong twice: the threshold $\sqrt2 - 1$ belongs to the value $2\sqrt2$ (any $|S| > 2$ needs only $\varepsilon_A + \varepsilon_B > 0$), and it is a bound on the sum over the two stations (one station may have $\varepsilon = 0$). Corrected in A2, Part C and the wording. A sharpness example was added.
2. *A5, remark 2.* The step from “the two-filament coupling energy decays as $d^{-2}$” to “cannot sustain $|S| > 2$” was marked proved. Only the energy bound is proved; $\varepsilon$ is a response of outcomes, and a small energy does not bound it. Downgraded to not shown, and “the Möbius term is not such a mechanism” replaced by a statement about $F_C$ as it stands.
3. *A6.* “Dimension three or more (A4)” claimed more than A4 proves; A4 is a four-level result.
4. *B3.* The wavenumber form omitted the term $\sqrt{2\alpha_K/\mu}\,\Lambda^2$, which does not scale with length; “the two leading divergences are proportional to length” is true of the $\Lambda^3$ term and of one of the two $\Lambda^2$ terms only. `quantise.py` now prints it.
5. *B2.* $H_n \ge 0$ was attributed to Lemma 4 alone; that lemma is positivity on the slice, and the kernels supply the rest.
6. *B4.* Integer $p_\theta$ was labelled proved; it is conditional on (M1) to (M3) and on single-valued wave functions.
7. *Outcome paragraph and Part C.* The hypotheses of independent settings and local noise are now stated wherever the bound is, and “the obstruction is a theorem” now says which route is closed.
8. *Scripts.* `quantise.py` Q5 silently set a negative eigenvalue to zero in the 50-digit sum; it now stops. `run.txt` was regenerated; it differs from the first log only in the two lines of item 4.

**Status table after verification.**

| Claim | Status | Basis and limit |
| --- | --- | --- |
| CHSH bound $\lvert S\rvert \le 2$ under (L), (MI), (F) for any state space (Theorem A1, Corollary A1′) | proved | A1; checked `bell_ks.py` A1, `verify_a.py` VA1 |
| $\lvert S\rvert \le 2 + 2(\varepsilon_A + \varepsilon_B)$; $2\sqrt2$ needs $\varepsilon_A + \varepsilon_B \ge \sqrt2 - 1$ (sum over stations) | proved | A2; sharp for the number $S$ by example |
| The same threshold “at every separation” | conditional | on the target's correlations not weakening with distance, which is from memory, unverified |
| Deterministic model, exact preparation, no signalling imply (L) (Proposition A3) | proved | A3 |
| $F_C$ defines no dynamics, measure, settings or outcomes | proved | by inspection of equation (4); a definitional remark |
| $E_M$ in $F_C$ is a static energy of one curve and defines no response to a far setting | proved | A5, remark 1; definitional |
| Two-filament Möbius-type cross term $\le c L_1L_2/d^2$ | proved | A5, remark 2; the two-filament term is a modelling choice |
| A decaying coupling energy cannot sustain $\lvert S\rvert > 2$; “the Möbius term is not a relevant non-locality” for any dynamics | not shown | downgraded; needs a bound of $\varepsilon$ by the energy |
| Peres–Mermin: no non-contextual $\pm1$ assignment (four-level system) | proved | parity argument in A4; operator identities computer-assisted (exact) |
| Kochen–Specker in dimension three | not shown | from memory, unverified; not used |
| One spin-1/2, projective measurements: classical model (Proposition A6) | proved | A6; not a statement about the filament |
| A local, measurement-independent, single-outcome classical completion reaching $\lvert S\rvert > 2$ | impossible | Theorem A1 |
| A non-local, unpreparable-state or setting-correlated classical dynamics of the filament reproducing quantum statistics | not shown | none proposed |
| Kinetic term (M1) with $\mu = \nu = 1$, Lagrangian (M2) at $\alpha_{\mathrm{ex}} = 0$, $\hbar$ (M3) | modelling choice | not supplied by $F_C$; two free parameters $\hbar/\sqrt\mu$, $\nu/\mu$ |
| Mass matrix at a circle (Lemma B1) | computer-assisted | exact in sympy, given (M1); reproduced numerically from first principles |
| $Lk$ constant below $E_0 + 3.4932$ for $\alpha_{\mathrm{ex}} > 0$ (Proposition B0) | conditional | on Theorem 4.4 of the paper as stated and on trajectories continuous in $\mathcal{D}_F$ |
| Frequencies of B2, closed forms for $Lk = 0$ | conditional | on (M1), (M2), $\alpha_{\mathrm{ex}} = 0$; numbers computed, reproduced independently for $n \le 4$ |
| Frequencies at $\alpha_{\mathrm{ex}} > 0$ are bounded below by those of B2 | conditional | inferred from $E_M \ge 4$; $D^2E_M$ not computed |
| Zero-point sum diverges, all three sectors | conditional | on (M1) to (M3); proved from the closed-form $H_n$ |
| Expansion coefficients and constants $c$ of B3; logarithm, hence scheme dependence | conditional | computed; $Lk = 0$ coefficients exact |
| Leading divergences: $\Lambda^3L$, $\Lambda^2L$ and a length-independent $\Lambda^2$ term, sector-independent | conditional | computed; corrected at verification |
| Inertias of B4 | computer-assisted | closed forms, given (M1); reproduced on rigid motions |
| Collective spectrum, integer $p_\theta$, $J \ge \lvert Lk\,m\rvert$ | conditional | on (M1) to (M3), single-valued wave functions, Laplace–Beltrami ordering, adiabatic separation; derived in outline only, not re-derived at verification beyond its coefficients |
| WKB form $e^{-2S/\hbar}$ | conditional | heuristic in infinitely many dimensions; not a theorem |
| $S \approx 3.75$ for one path of the circular family, $\mu = \nu = 1$ | computed | an upper estimate of that family's least action only; reproduced to four figures for the same path |
| Lower bound on $S$, or $S > 0$ | not shown | |
| Renormalisability; finite ground-state energy; anything beyond harmonic order or at other parameters; two entangled quantised filaments | not shown | |
| Half-integer angular momentum excluded | not shown | rests on a recalled result, unverified |
| $\mathcal{D}_F$ deformation-retracts onto $v \equiv 0$ | proved | B4; scaling $v \to (1-t)v$ |

**What the verification did not check.** Theorem 4.4 of the paper and the closed-form $H_n$ beyond $n = 4$ were taken as the repository gives them. The outline derivation of the collective Hamiltonian was checked only in its coefficients and in the Schur complement that gives $I_{\mathrm{eff}}$. Statements marked from memory remain unverified; no source was opened.

## Proposed wording for item 2 of Section 6

For James to decide; it claims no more than Part A proves. It was corrected at the verification (see item 1 above).

> **Quantum probability.** A classical configuration $(\gamma, v)$ in $\mathbb{R}^3$ carries definite local values, and $F_C$ supplies no dynamics, no probability measure on configurations and no notion of a measurement setting or outcome, so by itself it yields no statistics at all. A local classical completion cannot yield the quantum ones: whatever dynamics and whatever probability measure on configurations are added to $F_C$, if each outcome is a function of the configuration, of the local setting and of local independent noise, and the settings are chosen independently of the configuration, then the CHSH combination of correlations satisfies $|S| \le 2$, whereas the quantum target is $2\sqrt{2}$; reaching that value requires the far settings to change the near outcomes by at least $\sqrt{2} - 1$ in mean, added over the two stations. The Möbius term of $F_C$ is non-local only as a static energy of one curve and by itself supplies no such dependence. The filament can instead be quantised, but only by adding a kinetic term, a Lagrangian and a constant $\hbar$, none of which $F_C$ provides; that postulates quantum probability and does not derive it.

The first version of this wording ended with a clause on the divergent zero-point energy and the tunnelling action. It is left out here: those statements hold for one chosen kinetic term, in harmonic order and at $\alpha_{\mathrm{ex}} = 0$, and the paper would have to carry Part B to support them. If James wants them, they belong in a remark that states those conditions.

A shorter alternative keeps the present item and changes only its last clause: “… locality and non-contextuality; static energy basins supply neither, and by the CHSH bound no local classical completion of them with freely chosen settings reaches the quantum value.”

Two points for James. The paper's rule that numbers come from `results/` means that $2$, $2\sqrt2$ and $\sqrt2 - 1$ stay as exact symbols, as above, and no computed number of Part B is quoted. And the bound is proved in this note, not in the paper: the wording needs either the short proofs of Theorems A1 and A2 in the paper or references for them, and a reference enters the bibliography only by his decision and once its DOI is resolved; none was looked up here.

## Files

- `note.md`: this note.
- `bell_ks.py`: checks A1 to A5 of Part A.
- `quantise.py`: checks and numbers Q1 to Q6 of Part B.
- `run_all.sh`: runs both and writes `run.txt`.
- `run.txt`: the log of the run recorded here.
- `verify/`: the adversarial verification of 14 December 2026: `verify_a.py`, `verify_b_modes.py`, `verify_b_sums.py`, `verify_b_wkb.py` (each documented at its head and stopping on a failed check), their log `run_verify.txt`, the path of Q6 as `wkb_path.npy`, the first log as `run_original.txt` and this note as it stood before the verification, `note_before_verification.md`.
