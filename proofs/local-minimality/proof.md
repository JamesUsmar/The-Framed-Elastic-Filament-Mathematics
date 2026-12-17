# The circles at λ = 20 are strict local minimisers (Proposition 4.5)

Open decision F19 asks whether Theorem 4.4 may call the circular equilibria $X_*^{(0)}$, $X_*^{(+1)}$ and $X_*^{(-1)}$ at $\alpha_T = \alpha_K = \alpha_\theta = 1/2$, $\lambda = 20$ “local minimisers” of $F_C$ in $\mathcal{D}_F$. The review of 10 December 2026 (point 2.4) found that the paper proves this only in the fixed-modulus limit, and there only on the unproved bound $M(\rho_c)$ of Proposition 4.3. On 14 December 2026 James chose to try to prove it, and the same evening, having read this note, chose to put the result into the paper as Proposition 4.5, with a paragraph in plain words and diagrams (decision F19). This note is the full argument behind Proposition 4.5; the paper gives it in brief. It is Claude's work, and no person has yet checked the proof.

**Outcome.** The attempt succeeds, as a computer-assisted proof, in the energy-space topology. Each of the three circles is a strict local minimiser of $F_C$ for every $\alpha_{\mathrm{ex}} \ge 0$, modulo rigid motions, reparametrisations and constant rotations of the normal field, with quadratic growth of the energy away from its orbit in $W^{2,2} \times W^{1,2}$. Three things are not shown: an explicit radius of the neighbourhood, minimality in any weaker topology, and anything at other parameter values.

What each part rests on is marked: **[proved]** for an argument written out here; **[computer-assisted]** for a step carried out by `local_minimality.py` in exact symbolic and rigorous ball arithmetic; **[cited]** for a result of the literature used as given; **[computed]** for a floating-point number that is reported but is not part of the proof.

## 1. Statement

Write $G$ for $F_C$ with $\alpha_{\mathrm{ex}} = 0$ (length, bending, the phase–modulus term and the potential), so that $F_C = G + \alpha_{\mathrm{ex}} E_M$.

**Chart.** Near the circle of radius $R_*$ in the plane $z = 0$, parametrise the curve by its polar angle $\varphi$ about the $z$-axis and write the normal field in the frame of Theorem 4.1 ($e_2$ the vertical projected onto the normal plane, $e_1 = e_2 \times T$, which points to the centre of the circle):
$$\gamma(\varphi) = R_*\big((1+u)\cos\varphi,\ (1+u)\sin\varphi,\ w\big), \qquad v = (r_0 + \rho)\big(\cos(Lk\,\varphi + \theta)\,e_1 + \sin(Lk\,\varphi + \theta)\,e_2\big).$$
The coordinates are $x = (u, w, \rho, \theta)$ in $X := H^2 \times H^2 \times H^1 \times H^1$ of $S^1$, with $\|f\|_{H^k}^2 = \int_0^{2\pi} (f^2 + (f^{(k)})^2)\,d\varphi$; the circle is $x_* = 0$. $X$ is the energy space: $F_C < \infty$ asks exactly for $\gamma \in W^{2,2}$ and $v \in W^{1,2}$.

**Slice.** $\Sigma := \{x \in X : \int u\cos\varphi = \int u\sin\varphi = \int w\cos\varphi = \int w\sin\varphi = \int w = \int \theta = 0\}$, the conditions of the space $\mathcal{H}_\perp$ of Section 4 together with $\int\theta = 0$ for the constant rotation of $v$.

**Proposition (Proposition 4.5 of the paper).** Let $\alpha_T = \alpha_K = \alpha_\theta = 1/2$, $\lambda = 20$, $\alpha_{\mathrm{ex}} \ge 0$ and $Lk \in \{0, +1, -1\}$. There are $\varepsilon > 0$ and $c > 0$ such that every $(\gamma, v) \in \mathcal{D}_F$ whose chart coordinates satisfy $\|x\|_X < \varepsilon$ has a rigid motion $g$ and a constant rotation $e^{i\beta}$ of the normal field for which the coordinates $\hat{x}$ of $g\cdot e^{i\beta}(\gamma, v)$ lie in $\Sigma$, $\|\hat{x}\|_X \to 0$ as $\|x\|_X \to 0$, and
$$F_C[\gamma, v] - F_C[X_*^{(Lk)}] \;\ge\; c\,\|\hat{x}\|_X^2 .$$
In particular $F_C[\gamma, v] > F_C[X_*^{(Lk)}]$ unless $(\gamma, v)$ is $X_*^{(Lk)}$ moved by a rigid motion, reparametrised, and its normal field turned by a constant angle.

A pair given in any parametrisation that is $W^{2,2} \times W^{1,2}$-close to the standard one has small chart coordinates, by Lemma 4 below, so the neighbourhood is a neighbourhood in $\mathcal{D}_F / \mathrm{Diff}^+(S^1)$ with the energy-space topology.

## 2. Proof

**Lemma 1 (the integrand) [computer-assisted].** $G(x) = \int_0^{2\pi} L(u, u', u'', w', w'', r, r', Lk + \theta')\,d\varphi$ with $r = r_0 + \rho$, where $L$ does not depend on $\varphi$ or on $w$ itself, is real-analytic in its arguments near the circle's values (where $|\gamma'| > 0$ and $T$ is not vertical), and is a polynomial of degree at most two in the top-order variables $(u'', w'', r', \theta')$. The script builds $L$ symbolically from equation (4) and the chart, and checks all three facts (independence of $\varphi$ at four angles to $10^{-12}$; no occurrence of $w$; every third derivative in the top-order variables identically zero).

**Lemma 2 ($G$ is $C^2$) [proved].** On a neighbourhood of $0$ in $X$, $G$ is $C^\infty$ in the Fréchet sense. *Proof.* Write $L = \sum_{|\alpha| \le 2} c_\alpha(y)\,z^\alpha$ with $y = (u, u', w', r)$ and $z = (u'', w'', r', \theta')$. On $S^1$, $H^1 \hookrightarrow C^0$, so $x \mapsto y$ is bounded linear into $C^0$ and $x \mapsto z$ into $L^2$. Composition with the analytic $c_\alpha$ is $C^\infty$ from a $C^0$-neighbourhood into $C^0$, and $(c, z_1, z_2) \mapsto \int c\,z_1 z_2$ is continuous multilinear on $C^0 \times L^2 \times L^2$. $\square$

**Lemma 3 (the second variation) [computer-assisted, cross-checked].** Each circle is a critical point of $G$: the coefficients of $u$ and $r$ in the gradient of $L$ vanish exactly on the closed form (16), and the other first-order terms multiply derivatives of periodic functions. The Hessian of $L$ at the circle is a constant $8 \times 8$ matrix $M$, so for $h = \hat h_0 + \sum_{n \ge 1} \mathrm{Re}(\hat h_n e^{in\varphi})$, $\hat h_n = (\hat u_n, \hat w_n, \hat\rho_n, \hat\theta_n)$,
$$D^2G(0)[h,h] = 2\pi\,\hat h_0^{\top} H_0 \hat h_0 + \pi \sum_{n \ge 1} \hat h_n^{*} H_n \hat h_n, \qquad H_n = V_n^* M V_n ,$$
with $H_n$ Hermitian $4 \times 4$ and polynomial in $n$. The script gives $M$ and $H_n$ in closed form. Their eigenvalues agree with the independent finite-difference Hessian of `filament/hessian.py` (spectral grid $N = 64$, the code behind Table 1) to within $4.2 \times 10^{-5}$ over $n = 0, 1, 2, 3, 5$ for all three circles. They also reproduce equation (17): for $Lk = \pm 1$, $4\pi^2 \det$ of the $(u, \rho)$ block of $H_0$ is $2960.112$, and $16\pi^2\lambda r_0^2\sqrt{\mathrm{disc}} = 2960.112$.

**Lemma 4 (positivity on the slice) [computer-assisted, rigorous].** At $\lambda = 20$ and for $Lk = 0, \pm 1$, with $R_*$ and $r_0$ entered as exact algebraic numbers ($R_* = 1$, $r_0 = 1$ for $Lk = 0$; $R_* = \sqrt{1 + \sqrt{370}/20}$, $r_0 = \sqrt{1 - 1/(20 + \sqrt{370})}$ for $Lk = \pm 1$):

(a) for $t \in [0, 1/2]$ the matrix $S(t) = D H_{1/t} D$, $D = \mathrm{diag}(t^2, t^2, t, t)$, has all four leading principal minors positive. Each minor is a polynomial in $t$ of degree at most 8. Its coefficients are enclosed in arb balls at 200 bits, and positivity on $[0, 1/2]$ is shown by interval Horner evaluation with bisection;

(b) the $(\rho, \theta)$ block of $H_1$ and the $(u, \rho)$ block of $H_0$ are positive definite (leading minors 41, 41 and 1, 40 for $Lk = 0$; 55.31, 36.50 and 1.410, 74.98 for $Lk = \pm 1$, as balls of radius below $10^{-8}$).

**Coercivity on the slice [proved from Lemma 4].** By (a) and continuity, $\lambda_{\min}(S(t)) \ge c_\infty > 0$ on the compact interval $[0, 1/2]$. For $n \ge 2$, writing $\hat h_n = D(1/n)\,y$, we get $\hat h_n^* H_n \hat h_n \ge c_\infty (n^4|\hat u_n|^2 + n^4|\hat w_n|^2 + n^2|\hat\rho_n|^2 + n^2|\hat\theta_n|^2) \ge \tfrac12 c_\infty |\hat h_n|^2_{W_n}$, with $W_n = \mathrm{diag}(1+n^4, 1+n^4, 1+n^2, 1+n^2)$. On $\Sigma$, $\hat h_0 = (\hat u_0, 0, \hat\rho_0, 0)$ and $\hat h_1 = (0, 0, \hat\rho_1, \hat\theta_1)$, so (b) bounds modes 0 and 1. Summing the modes gives $D^2G(0)[h,h] \ge c_\Sigma \|h\|_X^2$ for $h \in \Sigma$, with $c_\Sigma > 0$. [computed] The least ratio over $n \le 3000$ is 0.4310 for $Lk = 0$ and 0.1331 for $Lk = \pm 1$, both at $n = 2$.

The zero modes are exactly where they should be. $H_0$ vanishes on $\hat w_0$ (vertical translation) and $\hat\theta_0$ (constant rotation of $v$). $H_1$ has a two-dimensional complex kernel: the four rigid motions that move the circle sideways or tilt it. Every other eigenvalue is positive. The slice removes exactly these six directions.

**Lemma 5 (reaching the slice) [proved].** There is a neighbourhood $U$ of $0$ in $X$ and a continuous map $x \mapsto (g(x), \beta(x))$ into $SE(3) \times U(1)$, with $g(0) = e$ and $\beta(0) = 0$, such that the coordinates $\hat x$ of $g(x)\cdot e^{i\beta(x)}x$ lie in $\Sigma$ and $\hat x \to 0$ as $x \to 0$. *Proof.* A vertical translation adds a constant to $w$, and a rotation of $v$ adds a constant to $\theta$; neither changes the four Fourier conditions. It remains to reach those conditions with translations along $x$ and $y$ and rotations about the $x$- and $y$-axes, $g = g(a) \in SE(3)$, $a \in \mathbb{R}^4$. For a curve $\Gamma \in C^1$ near the circle, let $\Phi_a(\psi)$ be the polar angle of the projection $P g(a)\Gamma(\psi)$ to the plane. Changing variables to $\psi$ gives
$$\int u_a \cos\varphi\,d\varphi = \int_0^{2\pi} \Big(\tfrac{|P g(a)\Gamma|}{R_*} - 1\Big) \frac{(P g(a)\Gamma)_x}{|P g(a)\Gamma|}\,\Phi_a'\,d\psi, \qquad \Phi_a' = \frac{(P g(a)\Gamma \times P g(a)\Gamma')_z}{|P g(a)\Gamma|^2},$$
and likewise for the other three conditions. The integrand is a smooth function of $(a, \Gamma(\psi), \Gamma'(\psi))$, so the map $F(a, x)$ into $\mathbb{R}^4$ is $C^1$ in $a$, with $D_aF$ continuous in $(a, x)$ for the $C^1$ topology of the curve. At $(0, 0)$, $D_aF$ is, up to the order of its columns, diagonal with entries $\pm\pi/R_*$ and $\pm\pi$, so it is invertible. The implicit function theorem with continuous dependence on a parameter gives $a(x)$. Continuity of $x \mapsto \hat x$ in $X$ follows from the continuity of composition $(f, \psi) \mapsto f \circ \psi^{-1}$ on $H^k \times \{H^k \text{ diffeomorphisms of } S^1\}$ for $k = 1, 2$. In one dimension this is elementary from $(f\circ\psi)'' = f''\circ\psi\,\psi'^2 + f'\circ\psi\,\psi''$, a change of variables with $\psi' \ge 1/2$, and density of continuous functions in $L^2$. The same composition argument shows that a pair close in $W^{2,2} \times W^{1,2}$ in any parametrisation has small chart coordinates. $\square$

**Proof of the Proposition [proved from the lemmas].** $G$ is invariant under rigid motions, reparametrisations and constant rotations of $v$, so $G(x) = G(\hat x)$. By Lemma 2, $G(\hat x) - G(0) = DG(0)\hat x + \tfrac12 D^2G(0)[\hat x, \hat x] + o(\|\hat x\|_X^2)$. The first term is zero by Lemma 3 and the second is at least $\tfrac12 c_\Sigma\|\hat x\|_X^2$ on $\Sigma$. So for $\|x\|_X < \varepsilon$, with $\varepsilon$ small enough that the remainder is below $\tfrac14 c_\Sigma\|\hat x\|^2$, $G(x) - G(0) \ge \tfrac14 c_\Sigma \|\hat x\|_X^2$. Finally, $E_M[\gamma] \ge 4 = E_M[\text{circle}]$ for every closed curve [cited: Freedman, He and Wang 1994, `Freedman1994` in `registers/references.csv`, used by the paper in the same way, not checked against the source in this session]. Hence
$$F_C[\gamma, v] - F_C[X_*] = G(x) - G(0) + \alpha_{\mathrm{ex}}(E_M[\gamma] - 4) \ge \tfrac14 c_\Sigma \|\hat x\|_X^2 .$$
This takes $c = c_\Sigma/4$. If equality $F_C = F_C[X_*]$ holds, then $\hat x = 0$, so $(\gamma, v)$ lies on the orbit. $\square$

The argument uses no smoothness of $E_M$, no holomorphic extension and no bound like $M(\rho_c)$.

## 3. What is not shown, and the weak points

- **No explicit radius.** $\varepsilon$ comes from the $o(\|\hat x\|^2)$ remainder and is not computed. An explicit radius needs a bound on $D^3G$ on a ball of $X$. That is feasible, because $L$ is explicit and quadratic in the top-order variables, but it is not done here.
- **One topology.** Minimality is in $W^{2,2} \times W^{1,2}$, the energy space. Nothing is claimed for weaker topologies, such as $C^1 \times C^0$ or $W^{1,\infty} \times L^\infty$.
- **Only these parameters.** The positivity is proved for $\alpha_T = \alpha_K = \alpha_\theta = 1/2$, $\lambda = 20$ and $Lk = 0, \pm 1$. The same script would test other values.
- **Trust in the tools.** The exact steps rely on sympy's symbolic differentiation and simplification. The rigorous steps rely on the outward rounding of arb (python-flint 0.9.0). The independent finite-difference Hessian agrees to $4 \times 10^{-5}$, which guards against an error in building $L$, but it is not itself a proof.
- **Theorem 4.1 itself was not checked.** The paper's statement that the second variation splits into its radial and Michell blocks, with criteria (18) and (19), was not checked here. The proof above does not use it: it works with the full $4 \times 4$ blocks.
- **The Freedman–He–Wang inequality** is used as cited.
- **Not reviewed.** No person has checked this note.

## 4. Wording put to James, and his answer

James chose the first option below on 14 December 2026 (“A, but add a plain English cut-out section and appropriate diagrams to illustrate the mathematics”). The paper's Theorem 4.4 now says strict local minimisers and cites Proposition 4.5, which the paper states with its proof in brief, a paragraph in plain words and Figures 3 and 4.

Theorem 4.4, first sentence:

| Before | Option A, chosen on 14 December 2026 |
| --- | --- |
| … are linearly stable critical points of $F_C$ in $\mathcal{D}_F$ separated by a strictly positive, finite global energy barrier: … | … are strict local minimisers of $F_C$ in $\mathcal{D}_F$, modulo rigid motions, reparametrisations and constant rotations of the normal field, in the $W^{2,2} \times W^{1,2}$ topology (Proposition 4.5), separated by a strictly positive, finite global energy barrier: … |

A new Proposition 4.5 states the Proposition of Section 1. Its proof is Section 2 in brief: Lemmas 2 and 5 in a paragraph each, and Lemmas 3 and 4 marked as computer-assisted, citing the script and its log in the repository. The paper's own rule says a proof object must stand behind theorem language. Here the proof object is computer-assisted, so the paper says so where the proposition is stated.

The alternative put beside it is to keep “linearly stable critical points” (the current default) and add one sentence: “a computer-assisted proof that they are strict local minimisers in $W^{2,2} \times W^{1,2}$ is recorded with the paper's code.”

## 5. Reproducing

```
python proofs/local-minimality/local_minimality.py    # about 1.5 minutes; needs sympy, numpy, scipy, python-flint
```

It writes `run.txt` beside it. The run recorded there was made on this branch, starting from `d33648e` on `main`, with sympy 1.14.0 and python-flint 0.9.0.
