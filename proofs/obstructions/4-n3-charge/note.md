# Obstruction 4 (N = 3 selection and charge normalisation): what is proved, what was computed, and what stays open

Section 6, item 4 of the paper says: “Even if a multi-component $F_C$ packing gap selected $N = 3$, dimensionless exposure ratios cannot fix the elementary charge unit $e_0$ or supply electromagnetic coupling.” Section 5 leaves open “a genuine multi-component variational comparison of $F_C$ across $N = 2, 3, 4$ under one fixed parameter set and confinement rule”. This note is an attempt to settle as much of both as can honestly be settled. It is Claude's work of 14 December 2026; no person has checked it. A second, adversarial pass by another Claude session the same day re-derived the arguments, reran the scripts and corrected the note where marked “verification”; its findings are listed at the end. Nothing in the paper is changed by it. Whether any of it enters the paper is James's decision.

**Outcome in one paragraph.** The second half of the sentence is turned into proved statements: $F_C$ fixes pure numbers only, two scales (a length and an energy) are free in every physical reading of it, and it has no gauge field, no field strength and no interaction that depends on the phase, so there is no charge unit and no coupling constant in it to compute (Part A). The first half comes out *against* the hope, and more strongly than the paper says. With one extension of $F_C$ to several separate closed strands that adds no coefficient (the Möbius energy of the union; a modelling choice, and not the only one), the mutual term is a pure repulsion, so the energy per strand is strictly least at $N = 1$ under every confinement rule that admits the free circle (Proposition B1, proved), and never decreases with $N$ under any rule that still holds when a strand is removed (Proposition B1′, proved): for that extension no “packing gap” selects $N = 3$, or any $N \ge 2$, by least energy per strand. A single strand that passes several times through a chamber is a different reading of “multi-branch”, and is not settled here. The numerical comparisons for $N = 1,\dots,6$ under five concrete rules agree with this, and show that $N = 3$ comes out only where the rule puts it in: a stipulated length-to-container ratio between about 2 and 2.5 to 2.75, a stipulated reward per strand in a window, or the stipulation that all strands touch pairwise in a plane together with “take the most strands” (Part B). Nothing here derives, recovers or predicts any charge, coupling or particle content.

Statuses used: **[proved]** an argument written out in full here (standard results it uses are named); **[computer-assisted]** an exact computation by a script given here; **[computed]** floating-point numbers from a script given here, log in `run.txt`; **[conditional]** with the condition stated; **[modelling choice]** an assumption $F_C$ does not supply; **[not shown]**; **[impossible]** with the reason. The physics words used (charge, coupling, gauge field, fine-structure constant) are target language only.

Files: `braid_check.py` (exact), `scaling_check.py` and `strands.py` (floating point), `curves.py` (shared geometry), `run.txt` (their output, 145 checks passed, at commit 3cb0464 with this directory added), and `verify/` (three scripts of the verification pass, which share no code with the others, and their log `verify/run.txt`). Coefficients are the paper's, $\alpha_T = \alpha_K = \alpha_\theta = 1/2$, $\lambda = 20$. The paper declares no value of $\alpha_{\mathrm{ex}}$ (`params/model.json` has none), so $\alpha_{\mathrm{ex}} \in \{0.1, 1, 10\}$ is this note's choice, as are the cage sizes below.

---

## Part A. Charge normalisation

Write $F_C^\alpha$ for the functional of equation (4) with coefficients $\alpha = (\alpha_T, \alpha_K, \alpha_\theta, \lambda, \alpha_{\mathrm{ex}}) \in \mathbb{R}_{>0}^5$.

### A1. Scaling

**Lemma A1 [proved].** For $\mu > 0$ let $S_\mu(\gamma, v) = (\mu\gamma, v)$. Then
$$L \mapsto \mu L,\qquad \int|K|^2ds \mapsto \mu^{-1}\!\int|K|^2ds,\qquad \int|\nabla_s^\perp v|^2ds \mapsto \mu^{-1}\!\int|\nabla_s^\perp v|^2ds,\qquad \int(|v|^2-1)^2ds \mapsto \mu\!\int(|v|^2-1)^2ds,\qquad E_M \mapsto E_M .$$
Hence, with $\mu\cdot\alpha := (\mu\alpha_T,\ \alpha_K/\mu,\ \alpha_\theta/\mu,\ \mu\lambda,\ \alpha_{\mathrm{ex}})$,
$$F_C^{\alpha}\circ S_\mu = F_C^{\mu\cdot\alpha}, \qquad c\,F_C^{\alpha} = F_C^{c\alpha}\quad(c > 0).$$
$S_\mu$ is a bijection of $\mathcal{D}_F$ that commutes with $SE(3)\times\mathrm{Diff}^+(S^1)\times U(1)$ up to conjugating translations, and preserves the knot class, the stratum $S_{\mathrm{phase}}$ and $Lk$. So critical points, their Morse indices and their labels for $\alpha$ and for $c(\mu\cdot\alpha)$ correspond one to one, with lengths divided by $\mu$ and energies multiplied by $c$.

*Proof.* Under $\gamma \mapsto \mu\gamma$: $ds \mapsto \mu\,ds$, $\partial_s \mapsto \mu^{-1}\partial_s$, $T$ is unchanged, $K = \partial_sT \mapsto \mu^{-1}K$, and $\nabla_s^\perp v = \partial_s v + (v\cdot K)T \mapsto \mu^{-1}\nabla_s^\perp v$; the constraint $v\cdot T = 0$ is kept. The four local integrals follow. In $E_M = \iint(|x-y|^{-2} - d(x,y)^{-2})\,ds\,dt$ the integrand is homogeneous of degree $-2$ and the measure of degree $2$. The second identity is linearity in the coefficients. A homothety is a diffeomorphism of $\mathbb{R}^3$, so it preserves isotopy classes and linking numbers, and it does not touch $v$. $\square$

`scaling_check.py`, steps 2 to 4 **[computed]**, confirms each exponent on a (2,3) torus knot with a generic normal field to relative error below $10^{-9}$, and that along the orbit the circles of Theorem 4.1 obey $R_* \mapsto R_*/\mu$, $r_0 \mapsto r_0$, $E \mapsto cE$.

**Corollary A2 [proved].** The two-parameter group $(\mu, c)$ acts freely on the coefficient space, and
$$\pi_1 = \frac{\alpha_\theta}{\alpha_K},\qquad \pi_2 = \frac{\lambda}{\alpha_T},\qquad \pi_3 = \frac{\alpha_{\mathrm{ex}}}{\sqrt{\alpha_T\alpha_K}}$$
are invariant and separate its orbits. With $\ell_0 = \sqrt{\alpha_K/\alpha_T}$ and $\varepsilon_0 = \sqrt{\alpha_T\alpha_K}$,
$$F_C^{\alpha}[\gamma, v] = \varepsilon_0\,F_C^{(1,\,1,\,\pi_1,\,\pi_2,\,\pi_3)}[\gamma/\ell_0,\ v].$$
So $F_C$ has three essential parameters, not five. Call a quantity assigned to $F_C^\alpha$ a *pure number* when it is unchanged by the action $\alpha \mapsto c(\mu\cdot\alpha)$ (with configurations carried along by $S_\mu$); this definition is what the last statement rests on. Every pure number in that sense (a ratio of energies of two critical points, $r_0$, $R_*/\ell_0$, a Morse index, a count of critical points, an energy barrier divided by $\varepsilon_0$) is a function of $(\pi_1, \pi_2, \pi_3)$ and the topological labels alone, because the $\pi$'s separate the orbits. (A number such as $R_*$ itself, read in the units in which the coefficients are written, is not a pure number in this sense: $R_* = \ell_0\cdot(R_*/\ell_0)$.)

*Proof.* Invariance is immediate from the definition of $\mu\cdot\alpha$ and $c\alpha$. If $\alpha, \alpha'$ have the same $\pi$'s, put $c^2 = \alpha_T'\alpha_K'/(\alpha_T\alpha_K)$ and $\mu^2 = (\alpha_T'/\alpha_T)/(\alpha_K'/\alpha_K)$; then $c\mu\alpha_T = \alpha_T'$, $c\alpha_K/\mu = \alpha_K'$, and the three invariants give the other three coefficients. The action is free: $c(\mu\cdot\alpha) = \alpha$ gives $c\mu = 1 = c/\mu$, so $c = \mu = 1$. For the normal form, with $\beta = (1,1,\pi_1,\pi_2,\pi_3)$ and $\mu = 1/\ell_0$ one checks coefficient by coefficient that $\alpha = \varepsilon_0\,(\mu\cdot\beta)$, so by Lemma A1 $F_C^\alpha[\gamma, v] = \varepsilon_0F_C^{\mu\cdot\beta}[\gamma, v] = \varepsilon_0F_C^{\beta}[\gamma/\ell_0, v]$. $\square$

The modulus has no such freedom: under $v \mapsto \nu v$ the potential $(|v|^2-1)^2$ does not scale by any power of $\nu$ (checked, step 2), so the normalisation “vacuum modulus one” already fixes the unit of $v$.

### A2. What “dimensionless” means once units are attached

**Definition (physical reading) [modelling choice].** A physical reading of the model is a triple $(\ell, \varepsilon, \alpha)$ with $\ell$ a length and $\varepsilon$ an energy: a physical curve $\Gamma$ (in metres, say) with normal field $V$ is given the energy
$$F_{\mathrm{phys}}[\Gamma, V] = \varepsilon\,F_C^\alpha[\Gamma/\ell,\ V].$$
(A unit $v_0$ for the modulus could be attached as $V/v_0$; it enters nothing else and is left out.) Equivalently the reading is the five dimensionful constants $A_T = \varepsilon\alpha_T/\ell$ (energy per length), $A_K = \varepsilon\alpha_K\ell$ and $A_\theta = \varepsilon\alpha_\theta\ell$ (energy times length), $\Lambda = \varepsilon\lambda/\ell$ (energy per length) and $A_{\mathrm{ex}} = \varepsilon\alpha_{\mathrm{ex}}$ (energy). $F_C$ itself carries no reading: the paper's statement that its coefficients are dimensionless means exactly that $\ell$ and $\varepsilon$ are not part of it.

**Proposition A3 (no dimensionful output) [proved].** Let $X$ be a quantity assigned to every physical reading, of dimension $\mathrm{length}^a\,\mathrm{energy}^b$, that is, one that obeys $X(\ell/s, \varepsilon/t, \alpha) = s^{-a}t^{-b}X(\ell, \varepsilon, \alpha)$ when the unit of length is multiplied by $s$ and the unit of energy by $t$. Then

1. $X(\ell, \varepsilon, \alpha) = x(\alpha)\,\ell^a\varepsilon^b$ with $x(\alpha) = X(1,1,\alpha)$ a pure number;
2. the readings compatible with a given $F_C^\alpha$ are all $(\ell, \varepsilon) \in \mathbb{R}_{>0}^2$, so unless $a = b = 0$ or $x(\alpha) = 0$ the value of $X$ ranges over all of $\mathbb{R}_{>0}$ (or $\mathbb{R}_{<0}$) while $F_C^\alpha$, its critical points and their labels stay the same. $F_C$ therefore determines $X$ if and only if $X$ is a pure number;
3. a quantity whose dimension contains a base dimension independent of length and energy (a time; a charge in the SI) is not of the form $x\,\ell^a\varepsilon^b$ for any $a, b$, so it is not determined even after $\ell$ and $\varepsilon$ are given.

*Proof.* (1) Put $s = \ell$, $t = \varepsilon$ in the covariance rule. (2) By definition a reading is any pair $(\ell, \varepsilon)$ with the given $\alpha$, and $\ell^a\varepsilon^b$ is onto $\mathbb{R}_{>0}$ unless $a = b = 0$. (3) Dimensions form a free abelian group on the base dimensions; a monomial in $\ell, \varepsilon$ has exponent zero on every other base dimension. $\square$

**Consequences [proved, as instances of A3].**

- Neither $\ell$ nor $\varepsilon$, nor the size $\ell\ell_0R_*$ or the energy $\varepsilon E_{Lk}$ of any state, is an output of $F_C$. Two measured numbers must be supplied. Corollary A2 shows that they can be absorbed into the coefficients, which is why they are invisible in the paper.
- $c$ (length per time) and $\hbar$ (energy times time) contain a time. $F_C$ has no time, so by item 3 they are not outputs even given $\ell$ and $\varepsilon$. The product $\hbar c$ is an energy times a length, so $\hbar c = \kappa_1\,\varepsilon\ell$ for a pure number $\kappa_1$ that $F_C$ would have to supply; it does not, since it contains neither constant (this is obstructions 1 and 2).
- $e_0$: in the SI, charge is a base dimension and item 3 applies. In Gaussian or Heaviside–Lorentz units $e_0^2$ is an energy times a length, so dimensional analysis alone allows $e_0^2 = \kappa_2\,\varepsilon\ell$ with $\kappa_2$ a pure number. Dimensional analysis therefore does **not** by itself forbid a pure number such as $\kappa_2$, or the fine-structure constant $e_0^2/(4\pi\hbar c) = \kappa_2/(4\pi\kappa_1)$ in Heaviside–Lorentz units, from being an output. What forbids it is that $F_C$ contains nothing that defines $e_0$: that is Section A3.
- “Exposure fractions” $m/N$ are pure numbers. If charges were assigned as $q = e_0\,m/N$ the ratios $q/q'$ would be fixed and $e_0$ would be a free factor; this is the paper's sentence, and it is A3 with $a = b = 0$ for the ratio and item 3 (or $\kappa_2$) for $e_0$.

### A3. There is no gauge field and no coupling in $F_C$

**Proposition A4 (the $U(1)$ is global) [proved].** Let $R_\beta v = \cos\beta\,v + \sin\beta\,T\times v$ be the rotation of $v$ about the tangent by an angle $\beta \in W^{1,2}(S^1)$, and $j := \langle T,\ v\times\nabla_s^\perp v\rangle$ (in a frame, $j = r^2D_s\theta$). Then
$$|\nabla_s^\perp(R_\beta v)|^2 = |\nabla_s^\perp v|^2 + 2\beta' j + \beta'^2|v|^2,\qquad
F_C[\gamma, R_\beta v] - F_C[\gamma, v] = \alpha_\theta\int\big(2\beta' j + \beta'^2|v|^2\big)\,ds ,$$
with $\beta' = \partial_s\beta$. Consequently:

1. $F_C$ is invariant under constant $\beta$ and not under variable $\beta$: for instance at any $v$ with $j \equiv 0$ and $v \ne 0$ where $\beta' \ne 0$, the change is $\alpha_\theta\int\beta'^2|v|^2ds > 0$. The symmetry group of the phase is $U(1)$, not the group of maps $S^1 \to U(1)$.
2. At every critical point of $F_C$, $j$ is constant along the strand ($\partial_s j = 0$ weakly). On the circles of Theorem 4.1, $j = r_0^2\,Lk/R_*$.

*Proof.* First, $\nabla_s^\perp(T\times v) = T\times\nabla_s^\perp v$: $\partial_s(T\times v) = K\times v + T\times\partial_sv$; $K$ and $v$ are both normal to $T$, so $K\times v$ is parallel to $T$ and is removed by the projection; and $T\times\partial_sv = T\times\nabla_s^\perp v$ because $\partial_sv - \nabla_s^\perp v$ is parallel to $T$; the result is already normal. Hence $\nabla_s^\perp(R_\beta v) = R_\beta\nabla_s^\perp v + \beta'\,T\times R_\beta v$. The two terms have inner product $\beta'\langle R_\beta\nabla_s^\perp v,\ T\times R_\beta v\rangle = \beta'\langle\nabla_s^\perp v,\ T\times v\rangle = \beta' j$, since $R_\beta$ is a rotation of the normal plane that commutes with $T\times$; and $|T\times R_\beta v| = |v|$. The other terms of $F_C$ depend on $v$ only through $|v|$. For (2), $R_{\epsilon\eta}v$ is an admissible variation for every smooth $\eta$, and $\frac{d}{d\epsilon}F_C = 2\alpha_\theta\int\eta' j\,ds$ at $\epsilon = 0$, which vanishes for all $\eta$ exactly when $j$ is weakly constant. On a planar circle the vertical unit vector is a parallel normal field, so in that frame $\omega_\perp = 0$ and $D_s\theta = Lk/R_*$. $\square$

`scaling_check.py`, step 5 **[computed]**, confirms the formula for two choices of $\beta$ on the test knot.

**Proposition A5 (no connection of its own, no field strength) [proved; the last clause of item 3 is conditional on Definition B].**

1. The variables of $F_C$ are $(\gamma, v)$ and nothing else. The connection form $\omega_\perp$ is a function of $\gamma$ and of a choice of frame; under a change of frame by an angle $\chi(s)$, $\omega_\perp \mapsto \omega_\perp + \chi'$ and $\theta \mapsto \theta - \chi$, and $\nabla_s^\perp v$, defined in equation (3) without a frame, does not change. This “gauge freedom” is a freedom of description. $\omega_\perp$ is never varied independently of $\gamma$, and has no term of its own in $F_C$.
2. On a one-dimensional base every two-form vanishes, so any connection on a bundle over the strand, the normal connection or an added one, has curvature identically zero. Its only invariant is its holonomy round the loop, and for the normal connection that is a functional of $\gamma$ alone. No term of the type $\int f^2$ (a field strength squared) exists on the strand.
3. The only term of $F_C$ that couples distant points is $\alpha_{\mathrm{ex}}E_M$. Its kernel is $|x-y|^{-2}\,ds\,dt$, which is scale invariant (Lemma A1), not $|x-y|^{-1}$; it does not depend on $v$, hence not on $\theta$, $Lk$ or $j$; and, once the functional is extended to two strands by Definition B below (a modelling choice; $F_C$ as the paper defines it has one strand and so no interaction between states at all), the term between two different strands is positive for every configuration, so it has no sign that could distinguish like from unlike.

*Proof.* (1) is the paragraph after equation (3) of the paper read as a statement about variables; (2) is $\Omega^2(S^1) = 0$, and holonomy of $\nabla^\perp$ is defined by $\gamma$; (3) is inspection of the definition of $E_M$ together with Lemma A1. $\square$

**What follows, and with what status.**

- **[impossible, by A3 to A5, relative to the stated meaning of the target words]** $F_C$ cannot output the elementary charge or an electromagnetic coupling constant. Take “charge” to mean, minimally, a signed additive quantity $q$ carried by a state, with an interaction between two separated states proportional to $q_1q_2$ and mediated by a field that has its own field strength. $F_C$ has no field besides $(\gamma, v)$ (A5.1), cannot have a field strength on the strand (A5.2), defines no interaction between two states at all as written, and in the extension of Definition B its one long-range interaction is blind to every candidate for $q$ and has one sign (A5.3). The statement is one of absence in $F_C$ as written, relative to this definition of the target word; it is not a no-go theorem. So there is no quantity in $F_C$ of which $e_0$ would be the unit and no interaction whose strength $\kappa_2$ would be. The global $U(1)$ gives a conserved-current candidate $j$ (A4.2), but $j$ is a real number that varies continuously with $(\pi_1,\pi_2,\pi_3)$, has the dimension of an inverse length in any reading, and couples to nothing. The integer $Lk$ is a candidate for a quantised label; it is a pure number and nothing in $F_C$ multiplies it by a unit.
- **[not shown]** that no *extension* of $F_C$ could produce $\kappa_2$ from fewer inputs than listed below. This note proves an absence in $F_C$, not a no-go for all extensions.

**Minimal extra inputs [modelling choices; none is supplied by $F_C$, and no consistency of any such extension is shown here].**

| Target | What would have to be added | New free numbers |
|---|---|---|
| Any dimensionful prediction | A physical reading: one length $\ell$ and one energy $\varepsilon$ | 2 measured scales |
| A charge unit $e_0$ | A gauge field in the ambient space with its own action (a field strength needs at least two dimensions, A5.2), a rule coupling the strand to it (for instance the compensating field of `scaling_check.py` step 6 pulled back to the strand), and a definition of which states are charged | At least 1 pure number, $\kappa_2 = e_0^2/(\varepsilon\ell)$, unless a further principle computes it |
| $c$ | A law of motion with a time scale (obstruction 1) | 1 scale |
| $\hbar$ | A quantisation (obstruction 2) | 1 scale; with $c$, the pure number $\kappa_1 = \hbar c/(\varepsilon\ell)$ |
| A fine-structure-like number | All of the above; it is then $\kappa_2/(4\pi\kappa_1)$ | Input, not output, unless both $\kappa$'s are computed |

Step 6 of `scaling_check.py` **[computed]** shows only that with an added field $a(s)$ the expression $\int|\nabla_s^\perp v - a\,T\times v|^2ds$ is invariant under $(\beta,\ a \mapsto a + \beta')$: local invariance is available at the price of a new field.

---

## Part B. Does a multi-strand comparison of $F_C$ select $N = 3$?

### B1. The N-strand functional

**Definition B [modelling choice; the paper defines $F_C$ for one strand].** For $N$ pairwise disjoint admissible strands $X_k = (\gamma_k, v_k)$,
$$F_C^{(N)}[X_1,\dots,X_N] := \sum_{k=1}^N F_C[X_k] + \alpha_{\mathrm{ex}}\sum_{i\ne j}M(\gamma_i,\gamma_j),\qquad M(\gamma_i,\gamma_j) := \iint\frac{ds\,dt}{|\gamma_i(s)-\gamma_j(t)|^2}.$$
This is $F_C$ evaluated on the union, with the Möbius energy of the union taken with infinite intrinsic distance between different components (the usual Möbius energy of a link, from memory of Freedman, He and Wang, not re-verified). It uses only terms of $F_C$ and adds no coefficient; this is why it is taken here as the comparison “under one fixed parameter set”. It is not the only extension with that property (verification): the plain sum $\sum_kF_C[X_k]$ with no mutual term also adds no coefficient, lets strands pass through one another, and gives $\inf = N e_1$ attained for every $N$, so it selects no $N$ either; and a functional with a different weight on the mutual term, or any coupling between the normal fields of different strands, would be a new model with new constants. Everything in Part B is about Definition B. Two features matter: the normal fields of different strands do not interact at all, and $M > 0$.

**Lemma B0 (global minimum of one strand) [proved, given Fenchel's inequality $\int|K|ds \ge 2\pi$ with equality only for planar convex curves, and $E_M \ge 4$, both of which the paper already uses].** For every $\alpha$ and every $X \in \mathcal{D}_F$,
$$F_C[X] \ \ge\ e_1 := 4\pi\sqrt{\alpha_T\alpha_K} + 4\alpha_{\mathrm{ex}},$$
with equality exactly at the circles $X_*^{(0)}$ of radius $\sqrt{\alpha_K/\alpha_T}$ with a parallel unit normal field. At the declared coefficients $e_1 = 2\pi + 4\alpha_{\mathrm{ex}}$.

*Proof.* By Cauchy–Schwarz and Fenchel, $L\int|K|^2ds \ge (\int|K|ds)^2 \ge 4\pi^2$, so $\alpha_TL + \alpha_K\int|K|^2 \ge \alpha_TL + 4\pi^2\alpha_K/L \ge 4\pi\sqrt{\alpha_T\alpha_K}$. The two terms in $v$ are non-negative and $E_M \ge 4$. Equality forces $|K|$ constant, the curve planar and convex, hence a round circle, of the stated radius; and $\nabla_s^\perp v = 0$, $|v| = 1$. $\square$

So the circle $X_*^{(0)}$ is the *global* minimiser of $F_C$ for all coefficients, not only a local one at $\lambda = 20$. (The argument is elementary. The paper states only local minimality of $X_*^{(0)}$ as a result, but the proof of its barrier theorem already uses the same inequality, “the geometric excess above $E_0$ is at least $\Delta_{\mathrm{geom}}(L) \ge 0$”, so the fact is implicit there.)

### B2. The main result: energy per strand never selects $N \ge 2$

**Proposition B1 [proved].** Let $N \ge 2$.

1. For every $N$-strand configuration, $F_C^{(N)} \ge N e_1 + \alpha_{\mathrm{ex}}\sum_{i\ne j}M(\gamma_i,\gamma_j) > N e_1$.
2. Without confinement, $\inf F_C^{(N)} = N e_1$ and the infimum is not attained: the strands unbind. So $\inf F_C^{(N)}/N = e_1$ for every $N$, and no $N$ is distinguished.
3. Let $\mathcal{C}_N$ be any class of $N$-strand configurations contained in a region of diameter $D$, and $E_N := \inf_{\mathcal{C}_N}F_C^{(N)}$. Then
$$E_N - N e_1 \ \ge\ \alpha_{\mathrm{ex}}\,N(N-1)\,\frac{(4\pi^2\alpha_K)^2}{E_N^2\,D^2} \ >\ 0 .$$
4. Hence, under every confinement rule whose one-strand class contains a free circle $X_*^{(0)}$ (so $E_1 = e_1$), $E_N/N > E_1$ for all $N \ge 2$: least energy per strand selects $N = 1$, for every parameter set. The same holds with every strand constrained to a fixed linking number $Lk$, with $e_1$ replaced by $e_1(Lk)$, the infimum of $F_C$ over one strand with that linking number, *provided* the one-strand class reaches that infimum ($E_1 = e_1(Lk)$). For $Lk \ne 0$ the value of $e_1(Lk)$ is **[not shown]**: the circle $X_*^{(Lk)}$ is only known to be a local minimiser, so $E_{Lk}$ is an upper bound for it. Proposition B1′ below does not need this proviso.

*Proof.* (1) Lemma B0 for each strand, and $M > 0$. (2) Place $N$ circles $X_*^{(0)}$ with centres at mutual distance at least $h$; then $M(\gamma_i,\gamma_j) \le L_iL_j/(h - 2R_*)^2 \to 0$, so the infimum is $N e_1$; it is not attained by (1). (3) In a configuration with $F_C^{(N)} \le B$, each strand has $\alpha_K\cdot4\pi^2/L_k \le \alpha_K\int|K|^2 \le B$, so $L_k \ge 4\pi^2\alpha_K/B$; and $|x-y| \le D$ gives $M(\gamma_i,\gamma_j) \ge L_iL_j/D^2$. Apply (1) along a minimising sequence, with $B \downarrow E_N$. (4) follows from (1) and (3). $\square$

**Proposition B1′ (monotone energy per strand for hereditary rules) [proved; added at verification].** Call a confinement rule *hereditary* if, whenever a configuration of $N \ge 2$ strands is admitted, the configuration left by deleting any one strand is admitted for $N - 1$. (Rules U, T and H below are hereditary, for every cage size, also a cage too small to hold the free circle; the budget rules Q and L are not.) Then for every admitted $N$-strand configuration $X$,
$$(N-1)\,F_C^{(N)}[X] = \sum_{k=1}^{N}F_C^{(N-1)}[X\setminus X_k] + \alpha_{\mathrm{ex}}\sum_{i\ne j}M(\gamma_i,\gamma_j),\qquad\text{hence}\qquad \frac{F_C^{(N)}[X]}{N} > \frac{E_{N-1}}{N-1},\qquad \frac{E_N}{N} \ge \frac{E_{N-1}}{N-1},$$
with strict inequality between the infima when the configurations lie in a bounded region (by the bound on $M$ in the proof of B1.3). So under a hereditary rule the least energy per strand is non-decreasing in $N$ and no $N \ge 2$ is a strict minimum of $E_N/N$, with no hypothesis about the free circle and for strands of any fixed linking numbers.

*Proof.* Write $f_k = F_C[X_k]$ and $M_{ij} = M(\gamma_i,\gamma_j)$. Deleting strand $k$ removes $f_k$ and every $M_{ij}$ with $k \in \{i,j\}$. Summing over $k$, each $f_i$ survives $N-1$ times and each ordered pair $(i,j)$ survives $N-2$ times, so $\sum_kF_C^{(N-1)}[X\setminus X_k] = (N-1)\sum_if_i + (N-2)\alpha_{\mathrm{ex}}\sum_{i\ne j}M_{ij} = (N-1)F_C^{(N)}[X] - \alpha_{\mathrm{ex}}\sum_{i\ne j}M_{ij}$. Each term on the left is at least $E_{N-1}$ by heredity, and $M_{ij} > 0$. Divide by $N(N-1)$ and take the infimum. $\square$ (`verify/verify_part_b.py`, step 5, checks the identity in floating point on 200 random coaxial configurations.)

**Scope [not shown; added at verification].** Propositions B1 and B1′ concern $N$ *separate closed strands* (a link of $N$ components), which is how this note reads the paper's “multi-component comparison”. Section 5 of the paper also speaks of $N$ strands meeting each slice of a “braid-readable confinement chamber”, which a *single* closed strand passing $N$ times through the chamber would also do. For that reading no extension of $F_C$ is needed, and the only results here are Lemma B0 (without confinement the unknotted round circle, one pass, is the global minimiser) and the twelve computed $(p,1)$ coils of rule L. Whether single-strand $F_C$ under a chamber rule, or within a knot class, prefers three passes is not examined.

**What this means.** In $F_C$ (extended by Definition B) a second strand is never rewarded: there is no attraction, so there are no bound multi-strand states, and bringing strands into one chamber only costs energy. A “packing gap” in the sense of a number of strands at which the energy per strand has a minimum does not exist for $N \ge 2$. A rule can make $N = 3$ come out only by (i) forbidding or penalising smaller $N$, (ii) rewarding strands by something outside $F_C$, or (iii) fixing a budget (of length, of linking) that must be spent. The computations below try each.

### B3. Computed comparisons, $N = 1,\dots,6$

All numbers are **[computed]** by `strands.py`, within stated ansatz families; each energy is therefore an upper bound for the true constrained minimum, which is **[not shown]**. In rules U, T, Q and L the strands are coaxial round circles with constant modulus, for which the mutual energy has the closed form $M = 4\pi^2R_1R_2/\sqrt{((R_1-R_2)^2+h^2)((R_1+R_2)^2+h^2)}$ **[proved]** (from $\int_0^{2\pi}d\varphi/(A - B\cos\varphi) = 2\pi/\sqrt{A^2-B^2}$; checked against quadrature to $10^{-12}$).

**Rule U (no confinement).** A stack of $N$ free circles with spacing $h$: $E_N/N - e_1$ is positive and falls like $h^{-2}$ (for $N = 2$, $\alpha_{\mathrm{ex}} = 1$: $0.387$ at $h = 10$, $3.9\times10^{-5}$ at $h = 1000$), as Proposition B1.2 says.

**Rule T (tube cage).** The chamber is the solid torus of core radius $R_*(Lk)$ and tube radius $a$; $N$ coaxial circles pass through its cross-section, positions free in the disc, all with $Lk = 0$ or all with $Lk = 1$ (moduli free). Energy per strand $E_N/N$:

| $Lk$ | $a$ | $\alpha_{\mathrm{ex}}$ | $N=1$ | $N=2$ | $N=3$ | $N=4$ | $N=5$ | $N=6$ |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.25 | 0.1 | 6.683 | 10.396 | 15.395 | 21.128 | 27.458 | 34.273 |
| 0 | 0.25 | 1 | 10.283 | 47.307 | 96.529 | 153.760 | 217.049 | 285.194 |
| 0 | 0.75 | 0.1 | 6.683 | 7.630 | 9.610 | 11.130 | 12.689 | 14.280 |
| 0 | 0.75 | 1 | 10.283 | 17.525 | 27.197 | 37.999 | 50.229 | 63.577 |
| 1 | 0.25 | 1 | 12.858 | 66.395 | 137.048 | 219.098 | 309.759 | 407.325 |
| 1 | 0.75 | 1 | 12.858 | 26.431 | 45.224 | 67.157 | 91.538 | 117.898 |

In all twelve cases run (the table shows six; the rest are in `run.txt`) $E_N/N$ is strictly increasing in $N$ and the marginal cost $E_N - E_{N-1}$ is increasing. The least-energy arrangement found has all strands on the wall of the cage, except at $Lk = 0$, $a = 0.75$, $\alpha_{\mathrm{ex}} = 0.1$, where one strand sits inside for $N = 3, 5, 6$.

**Rule H (confinement by linking, which $F_C$ itself supplies).** $N$ congruent $(1,1)$ torus curves on one torus, both radii free, every pair linked once (Gauss linking number $-1$, checked); they cannot be separated at finite energy because $M$ diverges at a crossing. $Lk = 0$, $|v| = 1$ on each strand.

| $\alpha_{\mathrm{ex}}$ | $N=1$ | $N=2$ | $N=3$ | $N=4$ | $N=5$ | $N=6$ |
|---|---|---|---|---|---|---|
| 0.1 | 6.683 | 9.763 | 13.143 | 16.897 | 20.966 | 25.303 |
| 1 | 10.283 | 35.821 | 66.992 | 103.052 | 142.844 | 185.635 |
| 10 | 46.283 | 292.110 | 602.169 | 962.168 | 1359.784 | 1787.511 |

Again strictly increasing and convex. Here no cage size is stipulated at all, and the answer is the same.

**A reward per strand [modelling choice, not in $F_C$].** Because the computed $E_N$ are convex in $N$, adding a reward $-\mu N$ makes $N$ the minimiser exactly for $E_N - E_{N-1} < \mu < E_{N+1} - E_N$. So, among $N = 1,\dots,6$, every $N$ from 2 to 5 is “selected” on an interval of $\mu$: for rule H at $\alpha_{\mathrm{ex}} = 1$, $N = 2$ for $61.36 < \mu < 129.33$, $N = 3$ for $129.33 < \mu < 211.23$, $N = 4$ for $211.23 < \mu < 302.01$; for rule T ($Lk = 0$, $a = 0.75$, $\alpha_{\mathrm{ex}} = 1$), $N = 3$ for $46.54 < \mu < 70.41$. The windows widen steadily with $N$ and the one for 3 is in no way special. This is selection by tuning.

**Rule Q (a budget of linking).** If a total linking $Q = \sum_k Lk_k$ must be carried by unconfined circles of Theorem 4.1, the circle energies without the Möbius term are $E_1 = 8.8576$, $E_2 = 13.9329$, $E_3 = 19.6579$, so $E_3 < E_1 + E_2 = 22.7905 < 3E_1 = 26.5728$ and $E_2 < 2E_1 = 17.7152$: within the circle family one strand carrying all the linking costs least, and each extra strand costs a further $4\alpha_{\mathrm{ex}}$ and a positive mutual term. A budget of three units of linking does not select three strands. Caveats: the paper reports no stable circular window for $Lk = 3$, the true infimum at fixed $Lk \ge 2$ is **[not shown]**, and so this comparison is of upper bounds only.

**Rule L (a budget of length in a ball).** A total length $2\pi\rho\Lambda$ must be stored inside a ball of radius $\rho = 1$, as $N$ coaxial circles ($Lk = 0$, $|v| = 1$, positions free), which requires $N \ge \Lambda$ (and $N > \Lambda$ for $N \ge 2$). The $N \le 6$ of least energy found, on a grid of $\Lambda$:

| $\alpha_{\mathrm{ex}}$ | $N = 1$ | $N = 2$ | $N = 3$ | $N = 4$ | $N = 5$ | $N = 6$ |
|---|---|---|---|---|---|---|
| 0.1 | $\Lambda \le 1$ | 1.25 to 1.75 | 2 to 2.75 | 3 to 3.5 | 3.75 to 4.25 | 4.5, 4.75 |
| 1 | $\Lambda \le 1$ | 1.25 to 1.75 | 2 to 2.5 | 2.75 to 3.25 | 3.5 to 4 | 4.25 to 4.75 |
| 10 | $\Lambda \le 1$ | 1.25 to 1.75 | 2 to 2.5 | 2.75, 3 | 3.25 to 3.75 | 4 to 4.75 |

So the selected $N$ is the smallest feasible one, $\lceil\Lambda\rceil$ (or the next integer above an integer $\Lambda$), or one more when the circles would otherwise be squeezed against the equator: it simply follows the stipulated ratio $\Lambda$. $N = 3$ appears for $\Lambda$ between 2 and about 2.5 to 2.75, and for no other reason. Only $N \le 6$ was run, so the entries for $N = 6$ are capped. This problem has several local minima; the values are the best of 30 starts (reached by at least 5 of them), and at one grid point ($\alpha_{\mathrm{ex}} = 10$, $\Lambda = 3.25$) $N = 4$ and $N = 5$ tie to three digits, so the boundary between windows is not resolved there. A single strand wound $p$ times round a torus inside the same ball, with the same length, was also computed for four values of $\Lambda$: in all twelve cases its energy lies above that of the best set of separate circles (for example $243.6$ against $137.7$ at $\Lambda = 2.5$, $\alpha_{\mathrm{ex}} = 1$), within these two ansatz families.

**Summary of Part B3 [computed].**

| Rule | What is stipulated | Criterion | $N$ selected | Is 3 selected? |
|---|---|---|---|---|
| U | nothing | energy per strand | none (infimum $e_1$ for every $N$) | no |
| T | cage radius $a$ | energy per strand | 1 | no |
| H | link type, every pair linked once | energy per strand | 1 | no |
| T or H with reward | $\mu$ per strand, added | $E_N - \mu N$ | any $N$, by the value of $\mu$ | only for $\mu$ in a window |
| Q | total linking $Q \le 3$ | total energy, circle family | 1 | no |
| L | ratio $\Lambda$ of length to container | total energy | $\lceil\Lambda\rceil$ or one more | only for $2 \le \Lambda \lesssim 2.5$ to $2.75$ |

In no case computed does $F_C$, with a rule that does not already contain a number equivalent to three, select $N = 3$. Where 3 comes out, it is the stipulated $\Lambda$ or $\mu$ read back.

### B4. The stipulated-tangency rule is circular

**Lemma C2 [proved].** At most three points of a plane are pairwise at one distance $d > 0$. *Proof.* If $A, B$ are at distance $d$, a third point at distance $d$ from both lies on both circles of radius $d$ about $A$ and $B$, which meet in exactly two points $P_\pm = \tfrac12(A+B) \pm \tfrac{\sqrt3}{2}d\,n$, $n$ a unit normal to $AB$. A fourth point would also be one of $P_\pm$, so the third and fourth would be $P_+$ and $P_-$, at distance $\sqrt3\,d \ne d$. $\square$

So the rule “a common normal cross-section meets all $N$ strands in pairwise tangent equal discs” allows $N \in \{1, 2, 3\}$ and no more. Three things should be said about it. First, $F_C$ has no thickness and no tangency: the rule is external, as the paper says. Second, by Proposition B1 the energy per strand under it is still least at $N = 1$; $N = 3$ is obtained only by the further rule “take the largest $N$ allowed”. Third, the 3 is the dimension of the cross-section plus one (in space four points can be pairwise equidistant, the vertices of a regular tetrahedron), so the rule “all pairwise tangent in a planar cross-section” builds in the threeness it is meant to explain. It is circular in exactly that sense.

### B5. The braid facts of Section 5

**Lemma C1 [proved].** In $B_3 = \langle\sigma_1,\sigma_2 \mid \sigma_1\sigma_2\sigma_1 = \sigma_2\sigma_1\sigma_2\rangle$, with $\delta_3 = \sigma_2\sigma_1$ and $\eta_3 = \Delta = \sigma_1\sigma_2\sigma_1$: $\delta_3^3 = \Delta^2 = \eta_3^2$. *Proof.* $\delta_3^3 = (\sigma_2\sigma_1\sigma_2)(\sigma_1\sigma_2\sigma_1) = (\sigma_1\sigma_2\sigma_1)(\sigma_1\sigma_2\sigma_1) = \Delta^2$, using the braid relation on the first bracket. $\square$

`braid_check.py` **[computer-assisted, exact]** checks this in Artin's action of $B_N$ on the free group $F_N$ ($\sigma_i$: $x_i \mapsto x_ix_{i+1}x_i^{-1}$, $x_{i+1} \mapsto x_i$), comparing reduced words: the action respects the braid relations for $N = 3,\dots,6$; $\delta_3^3$ and $\Delta^2$ have the same images; $\Delta^2$ acts as conjugation by $x_1x_2x_3$ or its inverse, commutes with $\sigma_1, \sigma_2$ and is not the identity; and the controls $\delta_3 \ne \eta_3$, $\delta_3^3 \ne \delta_3^2$, $\delta_3^2 \ne \Delta$ come out unequal. Equal images follow from equality in $B_N$ without any further theorem; that the check could have detected a false identity rests on the faithfulness of Artin's action (Artin's theorem, from memory, not verified here), which the proof above does not use.

**Lemma C3 (the central element $\delta_N^N$ has an $(N-1)$-th root) [proved, for every $N \ge 2$; proof added at verification].** In $B_N$ let $\delta_N = \sigma_{N-1}\cdots\sigma_1$ and $\epsilon_N = \delta_N\sigma_1$. Then $\epsilon_N^{N-1} = \delta_N^N$, and no other positive power of $\epsilon_N$ equals $\delta_N^N$.

*Proof.* Write $d = \delta_N$. (i) $\sigma_id = d\sigma_{i+1}$ for $1 \le i \le N-2$: $\sigma_i$ commutes with $\sigma_{N-1},\dots,\sigma_{i+2}$, so $\sigma_id = \sigma_{N-1}\cdots\sigma_{i+2}(\sigma_i\sigma_{i+1}\sigma_i)\sigma_{i-1}\cdots\sigma_1 = \sigma_{N-1}\cdots\sigma_{i+2}(\sigma_{i+1}\sigma_i\sigma_{i+1})\sigma_{i-1}\cdots\sigma_1 = d\sigma_{i+1}$, since $\sigma_{i+1}$ commutes with $\sigma_{i-1},\dots,\sigma_1$. (ii) $d^2\sigma_1 = \sigma_{N-1}d^2$: by (i) applied $N-2$ times, $(\sigma_{N-2}\cdots\sigma_1)d = d(\sigma_{N-1}\cdots\sigma_2)$, so $d^2 = \sigma_{N-1}(\sigma_{N-2}\cdots\sigma_1)d = \sigma_{N-1}d\,\sigma_{N-1}\cdots\sigma_2$ and $d^2\sigma_1 = \sigma_{N-1}d\cdot d$. (iii) $d^N$ commutes with $\sigma_1$: (i) reads $d^{-1}\sigma_id = \sigma_{i+1}$, so $d^{-m}\sigma_1d^{m} = \sigma_{m+1}$ for $0 \le m \le N-2$; in particular $\sigma_1 = d^{N-2}\sigma_{N-1}d^{-(N-2)}$, and (ii) reads $\sigma_{N-1} = d^2\sigma_1d^{-2}$, so $\sigma_1 = d^N\sigma_1d^{-N}$. Hence for $2 \le k \le N-1$, with $m = N-k$, $d^k\sigma_1d^{-k} = d^{-m}\sigma_1d^{m} = \sigma_{N-k+1}$. (iv) Then
$$\epsilon_N^{N-1} = (d\sigma_1)^{N-1} = \Big[\prod_{k=1}^{N-1}d^k\sigma_1d^{-k}\Big]d^{N-1} = (d\sigma_1d^{-1})(\sigma_{N-1}\cdots\sigma_2)\,d^{N-1} = (d\sigma_1d^{-1})(d\sigma_1^{-1})\,d^{N-1} = d^N .$$
For the last clause, the exponent sum (the homomorphism $B_N \to \mathbb{Z}$, $\sigma_i \mapsto 1$) of $\epsilon_N^k$ is $kN$ and that of $\delta_N^N$ is $N(N-1)$. $\square$

That $\delta_N^N$ equals the square $\Delta^2$ of Garside's half twist and generates the centre is the standard fact the paper cites; here it is **[proved]** for $N = 3$ (Lemma C1) and, for $N = 4, 5, 6$, **[computer-assisted, conditional on the faithfulness of Artin's action]** (`braid_check.py`, step 3, equal images; `verify/verify_braids.py` finds the same equalities, and each step (i) to (iv), in the Burau representation over $\mathbb{Z}[t^{\pm1}]$, a second necessary condition). Lemma C3 does not depend on it. Consequence: in every $B_N$ the central element $\delta_N^N$ has both an $N$-th and an $(N-1)$-th root; in particular it has a cube root in $B_4$ as well as in $B_3$. Thirds of a full twist do not single out three strands, just as rigid twisting gives $N$-ths of a full twist for every $N$ (the paper's Remark 5.2, as corrected on 17 December 2026; its earlier words, that $B_3$ supplies halves as readily as thirds, did not separate a rigid twist from $\sigma_1\sigma_2\sigma_1$, which is not one). This strengthens the remark after Proposition 5.1.

---

## Part C. What the paper could truthfully say

1. **Charge normalisation.** The sentence of item 4 can be stated as a proposition with a proof (A1 to A5): $F_C$ determines only functions of three pure numbers $(\alpha_\theta/\alpha_K,\ \lambda/\alpha_T,\ \alpha_{\mathrm{ex}}/\sqrt{\alpha_T\alpha_K})$ and of the topological labels; a length and an energy scale are free; its $U(1)$ symmetry is global, it has no gauge field, a one-dimensional strand admits no field strength, and its only long-range term is independent of the phase and purely repulsive. So no charge unit and no coupling constant is defined, let alone computed.
2. **$N = 3$.** The comparison that Section 5 calls open can be closed in one direction, *for the extension of Definition B*: by Proposition B1 the energy per strand is least at $N = 1$ under any confinement that admits the free circle, and by Proposition B1′ it never decreases with $N$ under any hereditary rule, so for this extension a packing gap does not select $N = 3$ by least energy per strand. The antecedent of item 4 (“even if a multi-component $F_C$ packing gap selected $N = 3$”) is therefore false for this extension and this criterion, and the paper could say so instead of leaving it hypothetical. It is not shown false for other criteria, for other extensions, or for one strand passing several times through a chamber. What stays open is whether a *different* multi-strand functional (with an attraction, or a coupling between the normal fields of different strands) would behave otherwise; that would be a new model, not $F_C$.
3. **Not to be claimed.** That the numerical tables are minima (they are upper bounds within ansatz families); that no extension could select 3; the unqualified sentence “$F_C$ does not select $N = 3$”; that a gauge sector is the *only* way to add a charge unit; anything about real charges. The by-product that $X_*^{(0)}$ is the global minimiser of $F_C$ (Lemma B0) is elementary but is a statement the paper does not currently make, and is James's to adopt or not.

**Proposed wording for item 4 of Section 6 (a proposal; the decision is James's).**

> \textbf{$N = 3$ selection and charge normalisation.} If $F_C$ is extended to several separate closed strands by its own terms alone (the M\"obius energy of their union, a modelling choice that adds no coefficient), the interaction between strands is purely repulsive. The energy per strand is then least for a single strand under every confinement that admits the free circle, and never decreases with $N$ under any confinement rule that still holds when a strand is removed; so for this extension no packing gap selects $N = 3$ by least energy per strand. Numerical comparisons of $N = 1,\dots,6$ strands within restricted families of shapes returned $N = 3$ only where the rule stipulates it. Whether another extension, another criterion, or a single strand passing several times through a chamber behaves differently is open. Independently, $F_C$ fixes only quantities unchanged by a change of the units of length and energy: in any physical reading one length and one energy scale are free, its $U(1)$ symmetry is global, and it contains no gauge field and, in the extension above, no interaction between strands that depends on the phase. It therefore defines neither an elementary charge unit $e_0$ nor an electromagnetic coupling constant; either would have to be supplied by added structure, beyond the dynamics and quantisation of items 1 and 2.

(Verification changed this wording: the earlier draft said without qualification that “$F_C$ does not select $N = 3$” and that a charge unit “would need an added gauge sector with at least one further constant”; the first is proved only for Definition B and one criterion, the second is a necessity claim that this note lists as not shown.)

## Status of every claim

| Claim | Status | Where |
|---|---|---|
| Scaling of the five terms; $F_C^\alpha\circ S_\mu = F_C^{\mu\cdot\alpha}$ | proved; exponents also computed | Lemma A1; `scaling_check.py` 2, 3 |
| Three invariant combinations classify the coefficients up to scale; every pure number (defined as a scale-invariant quantity) is a function of them and the labels | proved, the second half by definition of “pure number” | Corollary A2 |
| A quantity is fixed by $F_C$ iff it is a pure number; $\ell$, $\varepsilon$ free; $c$, $\hbar$, $e_0$ not outputs | proved, relative to the definition of a physical reading (itself a modelling choice); for $e_0$ in Gaussian units the exclusion comes from A4 and A5, not from A3 | Proposition A3 |
| $U(1)$ is global, not local; change under $\beta(s)$; $j$ constant at critical points | proved; formula also computed | Proposition A4; `scaling_check.py` 5 |
| No independent connection, no field strength on the strand, long-range term blind to phase | proved | Proposition A5 |
| The term between two different strands has one sign | conditional on Definition B (single-strand $F_C$ has no such term) | Proposition A5.3 |
| $F_C$ cannot output $e_0$ or a coupling constant | impossible in the sense of a proved absence in $F_C$ as written, relative to the stated minimal meaning of “charge”; not a no-go theorem | Section A3 |
| No extension of $F_C$ could do so with fewer inputs | not shown | Section A3 |
| List of minimal extra inputs | modelling choices; consistency not shown | table in A3 |
| The $N$-strand functional $F_C^{(N)}$ | modelling choice (no new coefficient; not the only such extension) | Definition B |
| $X_*^{(0)}$ is the global minimiser, $F_C \ge 4\pi\sqrt{\alpha_T\alpha_K} + 4\alpha_{\mathrm{ex}}$ | proved, given Fenchel and $E_M \ge 4$ | Lemma B0 |
| $E_N/N > e_1$; strands unbind; $N = 1$ has least energy per strand under any confinement admitting the free circle | proved, for Definition B | Proposition B1 |
| The same at a fixed linking number $Lk \ne 0$ | conditional on the one-strand class reaching the infimum $e_1(Lk)$, whose value is not shown | Proposition B1.4 |
| $E_N/N \ge E_{N-1}/(N-1)$ under every hereditary rule | proved, for Definition B (added at verification) | Proposition B1′ |
| A single strand passing $N$ times through a chamber | not shown (only Lemma B0 and twelve computed coils) | Scope, B2 |
| Closed form of the mutual energy of coaxial circles | proved; checked numerically | B3; `strands.py` 0 |
| Tables for rules U, T, H, Q, L; convexity of $E_N$; reward windows | computed, within ansatz families (upper bounds); reproduced, and a sample recomputed with separate code | `strands.py`, `run.txt`; `verify/verify_part_b.py` |
| The reward per strand $\mu$ | modelling choice, not in $F_C$ | B3 |
| True constrained minimisers of $F_C^{(N)}$ under any rule | not shown | — |
| $N = 3$ selected non-circularly by $F_C$ | not shown either way in general; not found under any rule tried; excluded for Definition B and the criterion “energy per strand” by B1 and B1′ | B2, B3 |
| At most three pairwise equidistant points in a plane | proved | Lemma C2 |
| $\delta_3^3 = \Delta^2 = \eta_3^2$ in $B_3$ | proved; checked exactly on $F_3$ | Lemma C1; `braid_check.py` |
| $\epsilon_N^{N-1} = \delta_N^N$ for every $N \ge 2$ | proved (added at verification) | Lemma C3 |
| $\delta_N^N = \Delta^2$ (Garside) for $N = 4, 5, 6$ | computer-assisted, conditional on faithfulness of Artin's action; $N = 3$ proved | `braid_check.py` 3; Lemma C1 |

## What was not done

No minimisation over general curves was attempted: all multi-strand energies are for round coaxial circles, $(1,1)$ torus curves or $(p,1)$ torus coils. Stability of these configurations was not examined. Only the declared $(\alpha_T, \alpha_K, \alpha_\theta, \lambda)$ and three chosen values of $\alpha_{\mathrm{ex}}$ were run; Proposition B1 holds for all values, the tables do not. Knotted strands, strands with different linking numbers in one cage, and $N > 6$ were not computed. Standard results used without re-proof: Fenchel's inequality with its equality case, $E_M \ge 4$ with equality for circles, the definition of the Möbius energy of a link, and Artin's faithfulness theorem (the last two from memory). The statement in rule H that linked strands cannot be separated at finite energy (the mutual term diverges logarithmically where two strands cross) is asserted, not proved here. A single strand passing several times through a chamber was not treated beyond Lemma B0 and the coils of rule L. No source was opened or verified in this session, and no reference is proposed for the bibliography.

## Verification pass (14 December 2026, a second Claude session; no person has checked this either)

What was done: the note was read line by line and each argument re-derived; the three scripts were rerun (`python proofs/obstructions/4-n3-charge/braid_check.py`, `scaling_check.py`, `strands.py`, from the root, at commit 3cb0464 with this directory uncommitted) and their output is identical, line for line, to `run.txt` (145 checks); and three new scripts in `verify/`, which import nothing from the others, recomputed a sample by different methods (log in `verify/run.txt`): exact symbolic derivatives on a different test curve for Part A; a staggered-grid Möbius energy with Richardson extrapolation and a global optimiser (differential evolution) for Part B; the Burau representation for the braids.

| Item | Verdict | What was found |
|---|---|---|
| Lemma A1, Corollary A2 | holds | Algebra re-derived; exponents and the normal form reproduced to $10^{-10}$. “Pure number” had no definition; one was added |
| Proposition A3 | holds, as a statement about the defined “physical reading” | It is close to a tautology once the reading is defined; the note already says dimensional analysis alone does not exclude $e_0^2 = \kappa\varepsilon\ell$ |
| Proposition A4 | holds | Formula re-derived and reproduced to $10^{-12}$ for two other $\beta$; $j = r_0^2Lk/R_*$ checked symbolically |
| Proposition A5 | holds with correction | The “one sign between two strands” clause presupposes Definition B; marked conditional |
| “Impossible” for $e_0$ and a coupling | holds with correction | It is a proved absence in $F_C$ as written, relative to a chosen meaning of “charge”; said so |
| Definition B as “the only extension” | overclaimed | Uniqueness was asserted in the outcome paragraph and not shown; the plain sum is another extension with no new coefficient. Reworded |
| Lemma B0 | holds | Also implicit in the paper's barrier proof; said so |
| Proposition B1 | holds with correction | Items 1 to 3 re-derived. The fixed-linking sentence of item 4 needed the proviso that the one-strand class reaches the infimum, which is not known for $Lk \ne 0$; added. Proposition B1′, which needs neither that nor the free circle, was added with its proof |
| “$F_C$ does not select $N = 3$” (proposed wording) | overclaimed | Proved only for Definition B and the criterion of least energy per strand; the single-strand, several-pass reading is untouched. Wording and table changed |
| “would need an added gauge sector with at least one further constant” (proposed wording) | overclaimed | A necessity claim the note itself lists as not shown. Reworded |
| Closed form for coaxial circles | holds | Agrees with adaptive quadrature to $10^{-10}$ at three geometries |
| Rule Q numbers | holds | $E_1, E_2, E_3$ reproduced to six digits by a global search in $(R, r)$ |
| Rule T, H, L tables | holds, as computed upper bounds | 6 entries of rule T (to $10^{-4}$), 4 of rule H (to $5\times10^{-4}$, with an independent $E_M$) and the rule-L energies at $\Lambda = 2.5, 2.75$, $\alpha_{\mathrm{ex}} = 1$ were recomputed and agree; the other entries were reproduced by rerunning `strands.py` only |
| Lemma C1, Lemma C2 | holds | — |
| $\epsilon_N^{N-1} = \delta_N^N$ | status raised | Was computer-assisted and conditional for $N = 3..6$; a proof for all $N$ from the braid relations is now written out (Lemma C3). $\delta_N^N = \Delta^2$ for $N = 4, 5, 6$ stays conditional on Artin's faithfulness |

Not checked by the verification: every entry of the tables with independent code (a sample only); the tie at $\alpha_{\mathrm{ex}} = 10$, $\Lambda = 3.25$; the coil energies of rule L; the description of which strands sit on the wall in rule T; any cited theorem against its source.
