# Uniqueness of the Bound State of the Positronium Negative Ion and of All Symmetric Unit-Charge Coulomb Three-Body Systems with $m_i / m_d \le 1$

**Problem:** PC-90647 (proposal #5053)  
**Result:** Full proof of Milestones 1 and 2 (computer-assisted with exact rational arithmetic and certified Arb ball arithmetic via the standalone script `verify.py`).

---

## 1. Statement of the Main Result and Overview

Consider three nonrelativistic particles in $\mathbb{R}^3$ in atomic units: two identical particles (1 and 2) of mass $m_i > 0$ and charge $q \ne 0$, and a third particle (3) of mass $m_d > 0$ and opposite charge $-q$ (for unit charges, $|q| = 1$; for $\mathrm{Ps}^-$, $m_i = m_d = 1$ and $q = -1$). The laboratory Hamiltonian is
$$
H_{\mathrm{lab}} = -\frac{1}{2m_i}\Delta_{x_1} - \frac{1}{2m_i}\Delta_{x_2} - \frac{1}{2m_d}\Delta_{x_3} + \frac{q^2}{|x_1 - x_2|} - \frac{q^2}{|x_1 - x_3|} - \frac{q^2}{|x_2 - x_3|}.
$$
Let $M_{\mathrm{tot}} = 2m_i + m_d$ and $\mu = \frac{m_i m_d}{m_i + m_d}$, and introduce centre-of-mass and particle-3-centred relative coordinates
$$
X = \frac{m_i x_1 + m_i x_2 + m_d x_3}{M_{\mathrm{tot}}}, \qquad y_1 = x_1 - x_3, \qquad y_2 = x_2 - x_3.
$$
In each Cartesian component, the Jacobian matrix
$$
\begin{pmatrix} m_i/M_{\mathrm{tot}} & m_i/M_{\mathrm{tot}} & m_d/M_{\mathrm{tot}} \\ 1 & 0 & -1 \\ 0 & 1 & -1 \end{pmatrix}
$$
has determinant $(m_i + m_i + m_d)/M_{\mathrm{tot}} = 1$, so the coordinate change is unitary from $L^2(\mathbb{R}^9)$ onto $L^2(\mathbb{R}^3_X) \otimes L^2(\mathbb{R}^6_{y_1, y_2})$. By the chain rule,
$$
\nabla_{x_1} = \frac{m_i}{M_{\mathrm{tot}}}\nabla_X + \nabla_{y_1}, \qquad \nabla_{x_2} = \frac{m_i}{M_{\mathrm{tot}}}\nabla_X + \nabla_{y_2}, \qquad \nabla_{x_3} = \frac{m_d}{M_{\mathrm{tot}}}\nabla_X - \nabla_{y_1} - \nabla_{y_2}.
$$
The cross terms with $\nabla_X$ cancel: $\frac{1}{M_{\mathrm{tot}}}\nabla_X \cdot (\nabla_{y_1} + \nabla_{y_2} - \nabla_{y_1} - \nabla_{y_2}) = 0$. Since $\frac{1}{2m_i} + \frac{1}{2m_d} = \frac{1}{2\mu}$ and $x_1 - x_2 = y_1 - y_2$, removing the centre-of-mass kinetic energy $-\frac{1}{2M_{\mathrm{tot}}}\Delta_X$ yields the internal Hamiltonian on all of $L^2(\mathbb{R}^6)$ (with no exchange-symmetry restriction imposed):
$$
H_{\mathrm{int}}(m_i, m_d, q) = -\frac{1}{2\mu}(\Delta_{y_1} + \Delta_{y_2}) - \frac{1}{m_d}\nabla_{y_1}\cdot\nabla_{y_2} - \frac{q^2}{|y_1|} - \frac{q^2}{|y_2|} + \frac{q^2}{|y_1 - y_2|}.
$$
For $\mathrm{Ps}^-$ ($m_i = m_d = 1$, $q = -1$), $\mu = 1/2$ and
$$
H_{\mathrm{int}}(1, 1, -1) = -\Delta_{y_1} - \Delta_{y_2} - \nabla_{y_1}\cdot\nabla_{y_2} - \frac{1}{|y_1|} - \frac{1}{|y_2|} + \frac{1}{|y_1 - y_2|}.
$$
The two-body dissociation threshold (the ground-state energy of $-\frac{1}{2\mu}\Delta - \frac{q^2}{|y|}$) is $E_{\mathrm{th}} = -\frac{1}{2}\mu q^4$, which equals $-\mu/2$ for unit charges and $-1/4$ for $\mathrm{Ps}^-$. (Any other choice of linear relative coordinates removing $X$, such as Jacobi coordinates, is related to $(y_1, y_2)$ by an invertible linear map and hence gives a unitarily equivalent internal Hamiltonian.) In the infinite-mass limit $m_d = \infty$ ($\sigma = 0$, $\mu = m_i$), the term $-\frac{1}{m_d}\nabla_{y_1}\cdot\nabla_{y_2}$ is absent.

**Theorem 1.** *For every $m_i > 0$, every $m_d \in [m_i, \infty]$ (so that the mass ratio $\sigma = m_i / m_d$ satisfies $0 \le \sigma \le 1$), and every $q \ne 0$, the self-adjoint internal Hamiltonian $H_{\mathrm{int}}(m_i, m_d, q)$ on $L^2(\mathbb{R}^6)$ (domain $H^2(\mathbb{R}^6)$, no exchange symmetry imposed) satisfies*
$$
\dim \operatorname{Ran} \mathbf{1}_{(-\infty, -\mu q^4 / 2)}\!\left(H_{\mathrm{int}}(m_i, m_d, q)\right) = 1.
$$
*Consequently, $H_{\mathrm{int}}(m_i, m_d, q)$ has exactly one eigenvalue $E_0$ strictly below $-\mu q^4 / 2$, and $E_0$ is simple. Moreover, $E_0 \le -\frac{323247}{631072}\,\mu q^4$, and the corresponding eigenfunction is symmetric under exchange of particles $1$ and $2$. In particular, for $\mathrm{Ps}^-$ ($m_i = m_d = 1$, $|q| = 1$), $H_{\mathrm{int}}$ has a unique, simple eigenvalue strictly below $-1/4$, satisfying $E_0 \le -\frac{323247}{1262144} < -\frac{1}{4}$.*

*Remarks.*
1. *Spin and symmetry.* Because $H_{\mathrm{int}}$ acts on all of $L^2(\mathbb{R}^6)$ without exchange restriction, both spatially symmetric (electron-pair spin singlet) and spatially antisymmetric (electron-pair spin triplet) states, all total angular momenta, and both parities are covered. The unique bound state lies in the spatially symmetric subspace (so for two identical spin-$1/2$ electrons it is a spin singlet; tensoring with an uncoupled spin space of particle 3 is outside the spinless $L^2(\mathbb{R}^6)$ Hamiltonian in the problem statement).
2. *Threshold and embedded states.* Theorem 1 characterizes the spectrum strictly below $-\mu q^4 / 2$ (and immediately implies $\inf \sigma_{\mathrm{ess}}(H_{\mathrm{int}}) \ge -\mu q^4 / 2$; combined with a standard Weyl sequence of a ground-state pair plus a distant wave packet, $\inf \sigma_{\mathrm{ess}}(H_{\mathrm{int}}) = -\mu q^4 / 2$, matching the HVZ theorem, though our proof does not invoke HVZ). We make no claim about eigenvalues at or above $-\mu q^4 / 2$ (such as embedded states in unnatural-parity sectors above $-\mu q^4 / 2$).
3. *Context and self-containedness.* Hill [1, 2] proved uniqueness for the fixed-nucleus $\mathrm{H}^-$ ion and for finite nuclear mass with $\sigma < 0.21010636$ (as stated in the abstract of [1]; the problem statement quotes $0.210101636$ via the review [3]). Our proof does not rely on [1], [2], or [3]. The strategy of decomposing relative to a two-body ground state (with an orthogonality constraint to remove a near-null mode in the antisymmetric sector) and completing the square in the remainder to obtain a one-particle quadratic form is inspired by Liang's proof of the absence of binding for the helium anion [4] (in particular Section 4, Proposition 4.1, and Section 6), adapted here to the two-channel Jacobi coordinates of $\mathrm{Ps}^-$ with a shared codimension-1 subspace and a rank-one Sherman–Morrison completion of the square. Every step below is proved from scratch.

**Conventions.** Throughout, inner products $\langle \varphi, \psi \rangle = \int \overline{\varphi}\,\psi$ are conjugate-linear in the first argument and linear in the second. We write $e_0(x) = \pi^{-1/2} e^{-|x|}$ for the normalized hydrogen ground state on $\mathbb{R}^3$, $u_0(r) = \sqrt{4\pi}\, r e_0(r) = 2 r e^{-r}$ for its radial function on $(0, \infty)$, and $G(r_1, r_2) = e_0(r_1) e_0(r_2) = \pi^{-1} e^{-|r_1| - |r_2|}$ on $\mathbb{R}^6$. Note that $\|e_0\|_{L^2(\mathbb{R}^3)} = \|u_0\|_{L^2(0,\infty)} = \|G\|_{L^2(\mathbb{R}^6)} = 1$.

**Proof outline.** Rescaling gives $H_{\mathrm{int}} \cong \mu q^4 H_t$ with $t = \sigma/(1+\sigma) \in [0, 1/2]$, which is affine in $t$: $H_t = (1 - 2t) H_0 + 2t H_{1/2}$. We prove that the quadratic form $q_t$ of $H_t + \frac{1}{2}$ is nonnegative on the **same** codimension-1 subspace $H^1(\mathbb{R}^6) \cap \{G\}^\perp$ at both endpoints $t = 0$ (Section 4) and $t = 1/2$ (Sections 5–6). (Note that a shared subspace is essential: unlike the lowest eigenvalue, the second min-max value need not be concave in $t$.) By convexity of the combination, $q_t \ge 0$ on $H^1(\mathbb{R}^6) \cap \{G\}^\perp$ for all $t \in [0, 1/2]$, giving $\dim \operatorname{Ran}\mathbf{1}_{(-\infty, -1/2)}(H_t) \le 1$. An exact rational Chandrasekhar trial function gives $q_t(\phi, \phi) < 0$ for all $t \in [0, 1)$ (Section 2), yielding $\dim \operatorname{Ran}\mathbf{1}_{(-\infty, -1/2)}(H_t) = 1$.

At $t = 1/2$, an exact Jacobi kinetic identity splits the kinetic energy of the remainder $\eta$ into two copies of $-\frac{1}{3}\Delta$ in the two cluster coordinates plus $\frac{1}{12}|\nabla_1 - \nabla_2|^2$. Lemma 1 (Section 3) establishes two exact-rational one-particle Coulomb bounds for $-\frac{1}{3}\Delta - \frac{1}{|r|}$. Completing the square in $\eta$ against $1/|r_1 - r_2|$ cancels the $1/|r_1 - r_2|$ singularity in the exchange kernel and reduces both exchange sectors to one-dimensional radial variational inequalities for $f \in H^1(\mathbb{R}^3)$. In the symmetric sector, the orthogonality $\psi_+ \perp G$ and the leftover positive weight $D_{\mathrm{free}} = \frac{1}{40} + \frac{1}{12|r_1 - r_2|^2}$ on $\eta$ yield a positive rank-one penalty on the $L = 0$ mode of $f$. In the antisymmetric sector, restricting $f \perp h_0$ for the Gaussian $h_0(\rho) = \pi^{-3/4} e^{-|\rho|^2/2}$ removes the near-null mode of $I - \mathcal{S}$, and a rank-one Sherman–Morrison completion of the square absorbs the resulting one-dimensional overlap of $\eta$ with $e_0$. High angular momenta are closed by Hardy and Schur bounds; low angular momenta are certified via a step-function Green's-matrix inequality (Section 7), the $s = |r_1| + |r_2|$ kernel substitution (Section 6), and a posteriori Cholesky + Gershgorin verification in `verify.py` (Section 8).

---

## 2. Scaling, Self-Adjointness, Existence, and Reduction to the Endpoints

### 2.1. Scaling and quadratic form

For $m_i > 0$, $m_d \in [m_i, \infty]$, and $q \ne 0$, set $\kappa = \mu q^2 > 0$ and define the unitary dilation $(U\psi)(r_1, r_2) = \kappa^{-3} \psi(r_1/\kappa, r_2/\kappa)$ on $L^2(\mathbb{R}^6)$. Since $\nabla_{y_j} = \kappa \nabla_{r_j}$ and $|y_j|^{-1} = \kappa |r_j|^{-1}$, we have $U H_{\mathrm{int}}(m_i, m_d, q) U^{-1} = \mu q^4 H_t$, where
$$
H_t = T_t + V, \qquad T_t = -\frac{1}{2}\Delta_1 - \frac{1}{2}\Delta_2 - t\,\nabla_1 \cdot \nabla_2, \qquad V(r_1, r_2) = -\frac{1}{|r_1|} - \frac{1}{|r_2|} + \frac{1}{|r_1 - r_2|},
$$
and $t = \frac{\mu}{m_d} = \frac{\sigma}{1 + \sigma} \in [0, \frac{1}{2}]$ (with $t = 0$ when $m_d = \infty$, and $t = \frac{1}{2}$ when $m_i = m_d$).

We first record the standard 1D and 3D Hardy inequalities.
- **1D Hardy.** For $u \in C_c^\infty(0, \infty)$, integrating by parts gives
  $$
  0 \le \int_0^\infty \left|u'(r) - \frac{u(r)}{2r}\right|^2 dr = \int_0^\infty |u'|^2\,dr - \int_0^\infty \frac{(|u|^2)'}{2r}\,dr + \frac{1}{4}\int_0^\infty \frac{|u|^2}{r^2}\,dr = \int_0^\infty |u'|^2\,dr - \frac{1}{4}\int_0^\infty \frac{|u|^2}{r^2}\,dr.
  $$
  By density of $C_c^\infty(0, \infty)$ in $H_0^1(0, \infty)$, $\int_0^\infty |u|^2 r^{-2}\,dr \le 4 \int_0^\infty |u'|^2\,dr$ for all $u \in H_0^1(0, \infty)$. Consequently, for every integer $L \ge 0$, setting
  $$
  \mathcal{T}_L[u] := \int_0^\infty \left(|u'(r)|^2 + \frac{L(L+1)}{r^2}|u(r)|^2\right) dr, \qquad C_L := \frac{4}{(2L+1)^2},
  $$
  we have $\int_0^\infty |u(r)|^2 r^{-2}\,dr \le C_L \mathcal{T}_L[u]$, since $\frac{1}{4} + L(L+1) = (L + \frac{1}{2})^2 = C_L^{-1}$.
- **3D Hardy.** For $f \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$, since $\nabla \cdot (x/|x|^2) = 1/|x|^2$ on $\mathbb{R}^3 \setminus \{0\}$,
  $$
  0 \le \int_{\mathbb{R}^3} \left|\nabla f + \frac{x}{2|x|^2} f\right|^2 dx = \int_{\mathbb{R}^3} |\nabla f|^2\,dx - \frac{1}{4}\int_{\mathbb{R}^3} \frac{|f|^2}{|x|^2}\,dx.
  $$
  Because $C_c^\infty(\mathbb{R}^3 \setminus \{0\})$ is dense in $H^1(\mathbb{R}^3)$ (for $f \in C_c^\infty(\mathbb{R}^3)$ and a smooth cutoff $\chi$ with $\chi = 0$ on $[0, 1]$ and $\chi = 1$ on $[2, \infty)$, $\int |\nabla(\chi(|x|/\varepsilon))|^2 |f|^2\,dx = O(\varepsilon) \to 0$), we obtain $\||x|^{-1} f\|_2 \le 2 \|\nabla f\|_2$ for all $f \in H^1(\mathbb{R}^3)$.

For every $t \in [0, 1)$, the Fourier symbol of $T_t$ satisfies
$$
\frac{1 - t}{2}(|k_1|^2 + |k_2|^2) \le \frac{1}{2}(|k_1|^2 + |k_2|^2) + t\, k_1 \cdot k_2 \le \frac{1 + t}{2}(|k_1|^2 + |k_2|^2),
$$
so $T_t$ is self-adjoint and nonnegative on $H^2(\mathbb{R}^6)$ with form domain $H^1(\mathbb{R}^6)$. For $\psi \in H^2(\mathbb{R}^6)$, applying 3D Hardy in $r_1$ (for a.e. $r_2$) gives $\||r_1|^{-1}\psi\|_2 \le 2\|\nabla_1\psi\|_2 \le \varepsilon \|\Delta_1\psi\|_2 + \varepsilon^{-1}\|\psi\|_2$ for every $\varepsilon > 0$ (by Plancherel and $2|k_1| \le \varepsilon |k_1|^2 + \varepsilon^{-1}$); the same holds for $|r_2|^{-1}$ and, after the unimodular change of variables $(u, v) = (r_1 - r_2, r_2)$, for $|r_1 - r_2|^{-1}$. Since $\|\Delta_j \psi\|_2 \le \|(-\Delta_1 - \Delta_2)\psi\|_2 \le \frac{2}{1-t}\|T_t \psi\|_2$, $V$ is $T_t$-bounded with relative bound $0$. By the Kato–Rellich theorem, $H_t$ is self-adjoint on $H^2(\mathbb{R}^6)$ and bounded from below. Likewise, for $\psi \in H^1(\mathbb{R}^6)$, $\int |\psi|^2 |r_1|^{-1} \le 2\|\nabla_1\psi\|_2 \|\psi\|_2 \le \varepsilon \|\nabla_1\psi\|_2^2 + \varepsilon^{-1}\|\psi\|_2^2$ (and similarly for $|r_2|^{-1}$ and $|r_1 - r_2|^{-1}$), so $V$ is infinitesimally form-bounded with respect to $T_t$. The closed symmetric sesquilinear form of $H_t + \frac{1}{2}$ has domain $H^1(\mathbb{R}^6)$ (by KLMN, coinciding with $H_t + \frac{1}{2}$ since $H^2(\mathbb{R}^6)$ is dense in $H^1(\mathbb{R}^6)$ and $H_t$ is self-adjoint) and is given by
$$
q_t(\varphi, \psi) = \int_{\mathbb{R}^6} \left[\frac{1}{2}\overline{\nabla_1\varphi}\cdot\nabla_1\psi + \frac{1}{2}\overline{\nabla_2\varphi}\cdot\nabla_2\psi + \frac{t}{2}\!\left(\overline{\nabla_1\varphi}\cdot\nabla_2\psi + \overline{\nabla_2\varphi}\cdot\nabla_1\psi\right) + \left(\frac{1}{2} + V\right)\overline{\varphi}\psi\right] dr_1\,dr_2.
$$
Indeed, for $\varphi, \psi \in C_c^\infty(\mathbb{R}^6)$, integrating by parts gives $\int \overline{\varphi}(-t\nabla_1\cdot\nabla_2\psi) = t\int \overline{\nabla_1\varphi}\cdot\nabla_2\psi = t\int \overline{\nabla_2\varphi}\cdot\nabla_1\psi$, and $q_t$ is continuous on $H^1(\mathbb{R}^6) \times H^1(\mathbb{R}^6)$. We write $q_t[\psi] := q_t(\psi, \psi)$.

We also note the **weak ground-state identity** for $e_0$: for every $g \in H^1(\mathbb{R}^3)$,
$$
\int_{\mathbb{R}^3} \left[\frac{1}{2}\overline{\nabla g}\cdot\nabla e_0 + \left(\frac{1}{2} - \frac{1}{|x|}\right)\overline{g}\,e_0\right] dx = 0.
\tag{2.1}
$$
To check (2.1), take $g \in C_c^\infty(\mathbb{R}^3)$ and integrate by parts on $\{|x| > \varepsilon\}$: on $\mathbb{R}^3 \setminus \{0\}$, $\nabla e_0 = -\hat x e_0$ and $\Delta e_0 = (1 - 2/|x|)e_0$, so $-\frac{1}{2}\Delta e_0 + (\frac{1}{2} - \frac{1}{|x|})e_0 = 0$; the boundary integral on $\{|x| = \varepsilon\}$ is bounded by $2\pi \varepsilon^2 \|g\|_\infty \|e_0\|_\infty \to 0$ as $\varepsilon \to 0$. Extend to $g \in H^1(\mathbb{R}^3)$ by density and 3D Hardy.

Finally, we record the **spherical-harmonic decoupling**. Let $f \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$ and expand $f(r\omega) = \sum_{L=0}^\infty \sum_{m=-L}^L r^{-1} u_{Lm}(r) Y_{Lm}(\omega)$ in an orthonormal basis of spherical harmonics on $S^2$ (with $Y_{00} = (4\pi)^{-1/2}$). Each $u_{Lm}(r) = r \int_{S^2} \overline{Y_{Lm}(\omega)} f(r\omega)\,d\omega$ lies in $C_c^\infty(0, \infty)$. Since $\int_0^\infty r^2 |(u/r)'|^2\,dr = \int_0^\infty (|u'|^2 - (|u|^2)'/r + |u|^2/r^2)\,dr = \int_0^\infty |u'|^2\,dr$ and $-\Delta_{S^2} Y_{Lm} = L(L+1) Y_{Lm}$, Parseval on $S^2$ gives
$$
\|\nabla f\|_2^2 = \sum_{L=0}^\infty \sum_{m=-L}^L \mathcal{T}_L[u_{Lm}], \qquad \int_{\mathbb{R}^3} W(|x|)|f(x)|^2\,dx = \sum_{L=0}^\infty \sum_{m=-L}^L \int_0^\infty W(r)|u_{Lm}(r)|^2\,dr
$$
for any $W \in L^\infty_{\mathrm{loc}}(0, \infty)$. For any radial $g \in L^2(\mathbb{R}^3)$ with $g_u(r) = \sqrt{4\pi}\,r g(r)$, $\langle g, f \rangle = \langle g_u, u_{00} \rangle_{L^2(0,\infty)}$. For any rotationally invariant Hilbert–Schmidt kernel $K(x, y) = \kappa(|x|, |y|, \hat x \cdot \hat y) \in L^2(\mathbb{R}^6)$, the Funk–Hecke formula (applied to the finite partial sums $f_N = \sum_{L \le N, m} r^{-1} u_{Lm} Y_{Lm}$, which converge to $f$ in $L^2(\mathbb{R}^3)$) gives
$$
\iint_{\mathbb{R}^6} \overline{f(x)} K(x, y) f(y)\,dx\,dy = \sum_{L=0}^\infty \sum_{m=-L}^L \int_0^\infty \int_0^\infty \overline{u_{Lm}(a)}\, K_L(a, b)\, u_{Lm}(b)\,da\,db,
$$
where $K_L(a, b) = 2\pi a b \int_{-1}^1 \kappa(a, b, \mu) P_L(\mu)\,d\mu$ and $P_L$ is the Legendre polynomial of degree $L$ (normalized by $P_L(1) = 1$, so $|P_L(\mu)| \le 1$ on $[-1, 1]$ and $\int_{-1}^1 P_L(\mu)^2\,d\mu = \frac{2}{2L+1}$). Also, if $h \in L^2(\mathbb{R}^3) \setminus \{0\}$, then $C_c^\infty(\mathbb{R}^3 \setminus \{0\}) \cap \{h\}^\perp$ is dense in $H^1(\mathbb{R}^3) \cap \{h\}^\perp$: pick $\chi \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$ with $\langle h, \chi \rangle = 1$, and for $f_n \to f$ in $H^1$ take $f_n - \langle h, f_n \rangle \chi$.

### 2.2. Existence of a bound state (Chandrasekhar trial function)

**Proposition 1 (Existence).** *For every $t \in [0, 1)$, the real, symmetric function $\phi(r_1, r_2) = e^{-|r_1| - |r_2|/4} + e^{-|r_1|/4 - |r_2|}$ belongs to $H^1(\mathbb{R}^6)$ and satisfies*
$$
\frac{q_t[\phi] - \frac{1}{2}\|\phi\|_2^2}{\|\phi\|_2^2} = -\frac{323247}{631072} < -\frac{1}{2}.
$$

*Proof.* For any $a > 0$, $x \mapsto e^{-a|x|}$ is in $H^1(\mathbb{R}^3)$ with weak gradient $-a \hat x e^{-a|x|}$, so $\phi \in H^1(\mathbb{R}^6)$. Under the reflection $r_1 \mapsto -r_1$ (with $r_2$ fixed), $\phi$ is even, so $\nabla_1 \phi$ is odd and $\nabla_2 \phi$ is even; since $\nabla_1 \phi \cdot \nabla_2 \phi \in L^1(\mathbb{R}^6)$, $\int_{\mathbb{R}^6} \nabla_1 \phi \cdot \nabla_2 \phi\,dr_1\,dr_2 = 0$. Hence $q_t[\phi] = q_0[\phi]$ is independent of $t$.

For $\varphi_{a, b}(r_1, r_2) = e^{-a|r_1| - b|r_2|}$ and $p = a_1 + a_2 > 0$, $q = b_1 + b_2 > 0$, using $\int_0^\infty r^n e^{-\alpha r}\,dr = n!/\alpha^{n+1}$ we obtain:
$$
\frac{1}{\pi^2}\langle \varphi_{a_1, b_1}, \varphi_{a_2, b_2} \rangle = \frac{64}{p^3 q^3}, \qquad
\frac{1}{\pi^2}\cdot\frac{1}{2}\langle \nabla \varphi_{a_1, b_1}, \nabla \varphi_{a_2, b_2} \rangle = \frac{32(a_1 a_2 + b_1 b_2)}{p^3 q^3},
$$
$$
\frac{1}{\pi^2}\left\langle \varphi_{a_1, b_1}, \left(\frac{1}{|r_1|} + \frac{1}{|r_2|}\right)\varphi_{a_2, b_2}\right\rangle = \frac{32}{p^2 q^3} + \frac{32}{p^3 q^2}.
$$
For the repulsion integral, using the Hylleraas volume element $8\pi^2 r_1 r_2 u\,dr_1\,dr_2\,du$ ($u = |r_1 - r_2|$, $|r_1 - r_2| < u < r_1 + r_2$) and perimetric coordinates $r_1 = \frac{1}{2}(\xi_2 + \xi_3)$, $r_2 = \frac{1}{2}(\xi_1 + \xi_3)$, $u = \frac{1}{2}(\xi_1 + \xi_2)$ for $\xi_1, \xi_2, \xi_3 > 0$ (Jacobian $\frac{1}{4}$), we have $p r_1 + q r_2 = \frac{1}{2}(q \xi_1 + p \xi_2 + (p+q)\xi_3)$ and $8\pi^2 \cdot \frac{1}{4} \cdot r_1 r_2 = \frac{\pi^2}{2}(\xi_2 + \xi_3)(\xi_1 + \xi_3)$. Setting $z = p + q$ and integrating $\xi_1, \xi_2, \xi_3 \in (0, \infty)$ gives
$$
\frac{1}{\pi^2}\left\langle \varphi_{a_1, b_1}, \frac{1}{|r_1 - r_2|}\varphi_{a_2, b_2}\right\rangle
= 16\left(\frac{2}{p q z^3} + \frac{1}{p^2 q z^2} + \frac{1}{p q^2 z^2} + \frac{1}{p^2 q^2 z}\right)
= \frac{32(p^2 + 3pq + q^2)}{p^2 q^2 (p + q)^3}.
$$
(As a check, $a_1 = b_1 = a_2 = b_2 = 1$ gives $p = q = 2$, overlap $\pi^2$, and energy $-1 + \frac{5}{8} = -\frac{3}{8}$.) With $\phi = \varphi_{1, 1/4} + \varphi_{1/4, 1}$, by symmetry $\|\phi\|_2^2 = 2\pi^2 (s_1 + s_2)$ and $q_0[\phi] - \frac{1}{2}\|\phi\|_2^2 = 2\pi^2 (h_1 + h_2)$, where $(s_1, h_1)$ is the $(1, \frac{1}{4}; 1, \frac{1}{4})$ pair and $(s_2, h_2)$ is the $(1, \frac{1}{4}; \frac{1}{4}, 1)$ pair. Exact rational evaluation (verified in `verify.py`, Part 0) yields
$$
\frac{h_1 + h_2}{s_1 + s_2} = -\frac{323247}{631072} = -\frac{1}{2} - \frac{7711}{631072} < -\frac{1}{2}. \qquad \square
$$

### 2.3. Reduction of Theorem 1 to the two endpoints

Suppose we have proved:
$$
q_0[\psi] \ge 0 \quad \text{and} \quad q_{1/2}[\psi] \ge 0 \qquad \text{for all } \psi \in H^1(\mathbb{R}^6) \text{ with } \langle G, \psi \rangle = 0.
\tag{2.2}
$$
For any $t \in [0, 1/2]$, $1 - 2t \ge 0$ and $2t \ge 0$, so $q_t[\psi] = (1 - 2t) q_0[\psi] + 2t q_{1/2}[\psi] \ge 0$ for all $\psi \in H^1(\mathbb{R}^6) \cap \{G\}^\perp$.

Let $P_- = \mathbf{1}_{(-\infty, -1/2)}(H_t)$. Since $H_t$ is bounded from below (say $H_t \ge -C$), every $\psi \in \operatorname{Ran} P_-$ belongs to $D(H_t) = H^2(\mathbb{R}^6) \subset H^1(\mathbb{R}^6)$. If $\psi \in \operatorname{Ran} P_-$ is nonzero, then by the spectral theorem $q_t[\psi] = \int_{[-C, -1/2)} (\lambda + \frac{1}{2})\,d\mu_\psi(\lambda) < 0$, because $\lambda + \frac{1}{2} < 0$ everywhere on $[-C, -1/2)$ and $\mu_\psi([-C, -1/2)) = \|\psi\|_2^2 > 0$. If $\dim \operatorname{Ran} P_- \ge 2$, the linear functional $\psi \mapsto \langle G, \psi \rangle$ on $\operatorname{Ran} P_-$ has a nonzero element in its kernel, contradicting $q_t[\psi] \ge 0$. Thus $\dim \operatorname{Ran} P_- \le 1$.

On the other hand, if $\operatorname{Ran} P_- = \{0\}$, then $H_t + \frac{1}{2} \ge 0$ on $H^2(\mathbb{R}^6)$, hence $q_t[\psi] \ge 0$ for all $\psi \in H^1(\mathbb{R}^6)$ by density of $H^2(\mathbb{R}^6)$ in $H^1(\mathbb{R}^6)$ and continuity of $q_t$, contradicting Proposition 1. Therefore $\dim \operatorname{Ran} P_- = 1$. Since $\operatorname{Ran} P_-$ is a one-dimensional $H_t$-invariant subspace of $D(H_t)$, any unit vector $\psi_0 \in \operatorname{Ran} P_-$ satisfies $H_t \psi_0 = \lambda_0 \psi_0$ for some $\lambda_0 < -1/2$, and every eigenvector of $H_t$ with eigenvalue strictly below $-1/2$ lies in $\operatorname{Ran} P_- = \mathbb{C}\psi_0$. Thus $\lambda_0$ is the unique eigenvalue of $H_t$ below $-1/2$, and it is simple. Moreover, $\inf \sigma(H_t) = \lambda_0 \le (q_t[\phi] - \frac{1}{2}\|\phi\|_2^2)/\|\phi\|_2^2 = -\frac{323247}{631072}$. Finally, let $(\Pi \psi)(r_1, r_2) = \psi(r_2, r_1)$ be particle exchange. Since $\Pi$ commutes with $H_t$ and $\lambda_0$ is simple, $\Pi \psi_0 = \pm \psi_0$. Because $G$ is symmetric, any antisymmetric $\psi$ satisfies $\langle G, \psi \rangle = 0$ and hence $q_t[\psi] \ge 0$; since $q_t[\psi_0] < 0$, we must have $\Pi \psi_0 = \psi_0$. Undoing the unitary scaling $U H_{\mathrm{int}} U^{-1} = \mu q^4 H_t$ yields Theorem 1.

In both endpoint proofs, we decompose $\psi \in H^1(\mathbb{R}^6) \cap \{G\}^\perp$ into symmetric and antisymmetric parts $\psi_\pm = \frac{1}{2}(\psi \pm \Pi \psi) \in H^1_\pm(\mathbb{R}^6)$. Since $q_t$ is $\Pi$-invariant, $q_t(\psi_+, \psi_-) = 0$, so $q_t[\psi] = q_t[\psi_+] + q_t[\psi_-]$, and $\langle G, \psi_+ \rangle = \langle G, \psi \rangle = 0$, $\langle G, \psi_- \rangle = 0$. It therefore suffices to prove $q_t[\psi_+] \ge 0$ for $\psi_+ \in H^1_+(\mathbb{R}^6) \cap \{G\}^\perp$ and $q_t[\psi_-] \ge 0$ for $\psi_- \in H^1_-(\mathbb{R}^6)$, at $t = 0$ and $t = 1/2$.

---

## 3. One-Particle Coulomb Inequalities (Lemma 1)

**Lemma 1.** *For every $f \in H^1(\mathbb{R}^3)$:*
- *(a)* $\displaystyle \frac{1}{3}\|\nabla f\|_2^2 - \int_{\mathbb{R}^3} \frac{|f(x)|^2}{|x|}\,dx + \frac{1}{4}\|f\|_2^2 + \frac{5}{2}|\langle e_0, f \rangle|^2 \ge 0.$
- *(b)* *If $\langle e_0, f \rangle = 0$, then* $\displaystyle \frac{1}{3}\|\nabla f\|_2^2 - \int_{\mathbb{R}^3} \frac{|f(x)|^2}{|x|}\,dx + \frac{19}{80}\|f\|_2^2 \ge 0.$

*In particular, if $\langle e_0, f \rangle = 0$, then $\frac{1}{2}\|\nabla f\|_2^2 - \int_{\mathbb{R}^3} \frac{|f(x)|^2}{|x|}\,dx + \frac{1}{4}\|f\|_2^2 \ge 0$ (since $\frac{1}{2} > \frac{1}{3}$ and $\frac{1}{4} > \frac{19}{80}$).*

*Proof.* By density of $C_c^\infty(\mathbb{R}^3 \setminus \{0\})$ (and of $C_c^\infty(\mathbb{R}^3 \setminus \{0\}) \cap \{e_0\}^\perp$ in $H^1(\mathbb{R}^3) \cap \{e_0\}^\perp$), continuity via 3D Hardy, and spherical-harmonic decoupling, it suffices to prove the corresponding radial inequalities for $u \in C_c^\infty(0, \infty)$ at each angular momentum $\ell \ge 0$, for $E \in \{\frac{1}{4}, \frac{19}{80}\}$. Note that in both cases $\gamma_E := E - \frac{3}{16} > 0$ ($\gamma_{1/4} = \frac{1}{16}$, $\gamma_{19/80} = \frac{1}{20}$).

Recall the Barta (ground-state representation) identity: if $I \subset (0, \infty)$ is an open interval, $w \in C^2(I)$ is strictly positive and real, and $v \in C_c^\infty(I)$, then writing $v = w \zeta$ gives
$$
\int_I |v'|^2\,dr = \int_I \left(w^2 |\zeta'|^2 + w w' (|\zeta|^2)' + (w')^2 |\zeta|^2\right) dr = \int_I w^2 |\zeta'|^2\,dr + \int_I \left(-\frac{w''}{w}\right)|v|^2\,dr \ge \int_I \left(-\frac{w''}{w}\right)|v|^2\,dr.
$$

*Case $\ell \ge 1$.* Take $w_1(r) = r^2 e^{-3r/4} > 0$ on $(0, \infty)$. Direct differentiation gives $w_1''(r) = (2 - 3r + \frac{9}{16}r^2)e^{-3r/4}$, so
$$
-\frac{w_1''(r)}{3 w_1(r)} + \frac{2}{3r^2} - \frac{1}{r} = -\frac{3}{16}.
$$
Since $\ell(\ell + 1) \ge 2$, for every $u \in C_c^\infty(0, \infty)$,
$$
\frac{1}{3}\mathcal{T}_\ell[u] + \int_0^\infty \left(E - \frac{1}{r}\right)|u|^2\,dr \ge \left(E - \frac{3}{16}\right)\|u\|_2^2 \ge 0.
$$

*Case $\ell = 0$.* For $u \in H_0^1(0, \infty)$, define $q_{L_E}(u, u) := \frac{1}{3}\int_0^\infty |u'|^2\,dr + \int_0^\infty (E - \frac{1}{r})|u|^2\,dr$, which is continuous on $H_0^1(0, \infty)$ by 1D Hardy. First, let $v \in H_0^1(0, \infty)$ satisfy $v(4/3) = 0$ (using its continuous representative). Then $v|_{(0, 4/3)} \in H_0^1(0, 4/3)$ and $v|_{(4/3, \infty)} \in H_0^1(4/3, \infty)$. Set $w_0(r) = r(\frac{4}{3} - r)e^{-3r/4}$; then $w_0 > 0$ on $(0, 4/3)$, $-w_0 > 0$ on $(4/3, \infty)$, and direct differentiation gives
$$
w_0''(r) = \left(-4 + \frac{15}{4}r - \frac{9}{16}r^2\right) e^{-3r/4} = \left(-\frac{3}{r} + \frac{9}{16}\right) w_0(r),
$$
so $-\frac{w_0''}{3 w_0} - \frac{1}{r} + E = E - \frac{3}{16} = \gamma_E$ on both $(0, 4/3)$ and $(4/3, \infty)$. Applying the Barta identity to $|w_0|$ on $C_c^\infty(0, 4/3)$ and $C_c^\infty(4/3, \infty)$, passing to the limit in $H_0^1$ (using 1D Hardy on $(0, 4/3)$ for the $1/r$ term), and adding gives
$$
q_{L_E}(v, v) \ge \gamma_E \|v\|_2^2 \qquad \text{for all } v \in H_0^1(0, \infty) \text{ with } v(4/3) = 0.
$$

Next, let $z(r) = \sum_{k=1}^6 c_k r^{p_k} e^{-a_k r}$ be a real linear combination of the six basis functions
$$
(p_k, a_k) = (1, 1),\; (2, 1),\; (3, 1),\; (1, \tfrac{3}{2}),\; (1, \tfrac{4}{5}),\; (2, \tfrac{4}{5}).
$$
Since every $p_k \ge 1$ and $a_k > 0$, $z \in H_0^1(0, \infty)$ is smooth on $[0, \infty)$ with $z(0) = 0$, and $L_E z := -\frac{1}{3}z'' + (E - \frac{1}{r})z$ is a finite sum of terms $r^m e^{-a_k r}$ with $m \ge 0$, namely for each $r^p e^{-a r}$,
$$
L_E(r^p e^{-a r}) = \left[-\frac{p(p-1)}{3} r^{p-2} + \left(\frac{2pa}{3} - 1\right) r^{p-1} + \left(E - \frac{a^2}{3}\right) r^p\right] e^{-a r},
$$
so $L_E z \in L^2(0, \infty)$. Integrating by parts on $C_c^\infty(0, \infty)$ and extending by density gives $q_{L_E}(v, z) = \langle v, L_E z \rangle$ for all $v \in H_0^1(0, \infty)$ (including $v = z$).

Set $R := L_E z + u_0 \in L^2(0, \infty)$ (real-valued), and assume $z(4/3) \ne 0$. Given any $u \in C_c^\infty(0, \infty)$, put $\tau := u(4/3)/z(4/3) \in \mathbb{C}$, $v := u - \tau z \in H_0^1(0, \infty)$ (so $v(4/3) = 0$), and $\xi := \langle u_0, u \rangle \in \mathbb{C}$. Since $u_0, z, R$ are real, $\langle v, u_0 \rangle = \overline{\xi} - \overline{\tau}\langle z, u_0 \rangle$, and hence
$$
\begin{aligned}
q_{L_E}(u, u)
&= q_{L_E}(v, v) + 2\operatorname{Re}\!\left(\tau \langle v, -u_0 + R \rangle\right) + |\tau|^2 \left(-\langle z, u_0 \rangle + \langle z, R \rangle\right) \\
&= q_{L_E}(v, v) + 2\operatorname{Re}\!\left(\tau \langle v, R \rangle\right) + |\tau|^2 \left(\langle z, u_0 \rangle + \langle z, R \rangle\right) - 2\operatorname{Re}(\tau \overline{\xi}) \\
&\ge \gamma_E \|v\|_2^2 - 2|\tau|\,\|v\|_2 \|R\|_2 + |\tau|^2 \left(\langle z, u_0 \rangle + \langle z, R \rangle\right) - 2|\tau|\,|\xi| \\
&\ge d_E |\tau|^2 - 2|\tau|\,|\xi|,
\end{aligned}
$$
where $d_E := \langle z, u_0 \rangle + \langle z, R \rangle - \|R\|_2^2 / \gamma_E$ (using $\gamma_E \|v\|_2^2 - 2|\tau|\|v\|_2\|R\|_2 \ge -|\tau|^2 \|R\|_2^2 / \gamma_E$). Whenever $d_E > 0$, completing the square in $|\tau|$ gives $q_{L_E}(u, u) \ge -|\xi|^2 / d_E$.

All inner products $\langle z, u_0 \rangle$, $\langle z, R \rangle$, and $\|R\|_2^2$ are exact rational numbers via $\int_0^\infty r^n e^{-\alpha r}\,dr = n!/\alpha^{n+1}$. In `verify.py` (Part 1), we choose:
- For $E = \frac{1}{4}$: $c = (\frac{16691}{250}, \frac{277}{125}, \frac{17}{500}, \frac{11}{1000}, -\frac{13133}{250}, \frac{587}{500})$. Exact rational arithmetic certifies $d_{1/4} > \frac{2}{5}$ ($d_{1/4} \approx 0.41009046$, $\|R\|_2^2 \approx 4.819 \times 10^{-8}$), and Arb certifies $z(4/3) > 0$ ($z(4/3) \approx 1.13959$). Thus $q_{L_{1/4}}(u, u) \ge -\frac{5}{2}|\langle u_0, u \rangle|^2$, proving (a).
- For $E = \frac{19}{80}$: $c = (\frac{81973}{1000}, \frac{481}{100}, \frac{81}{500}, -\frac{3}{50}, -\frac{2653}{40}, \frac{79}{125})$. Exact rational arithmetic certifies $d_{19/80} > 0$ ($d_{19/80} \approx 0.052232568$, $\|R\|_2^2 \approx 3.513 \times 10^{-7}$), and Arb certifies $z(4/3) > 0$ ($z(4/3) \approx 1.10692$). When $\xi = \langle u_0, u \rangle = 0$, this gives $q_{L_{19/80}}(u, u) \ge 0$, proving (b). $\square$

---

## 4. Endpoint $t = 0$ (Fixed-Nucleus $\mathrm{H}^-$)

### 4.1. Properties of $S(r)$ and reduction to a one-particle form

For $r \ge 0$, define (with any fixed unit vector $\hat e \in \mathbb{R}^3$)
$$
S(r) := \int_{\mathbb{R}^3} |x - r\hat e|\, e_0(x)^2\,dx.
$$
For $a, b > 0$, substituting $u = \sqrt{a^2 + b^2 - 2ab\mu}$ gives $R_0(a, b) := \frac{1}{2}\int_{-1}^1 \sqrt{a^2 + b^2 - 2ab\mu}\,d\mu = \frac{(a+b)^3 - |a-b|^3}{6ab} = \max(a, b) + \frac{\min(a, b)^2}{3\max(a, b)}$ (and $R_0(a, 0) = R_0(0, a) = a$). Integrating $4 x^2 e^{-2x} R_0(x, r)$ over $x \in (0, r)$ and $x \in (r, \infty)$ yields, for $r > 0$,
$$
S(r) = r + \frac{1 - (1 + r/2)e^{-2r}}{r}, \qquad S(0) = \int_0^\infty 4 x^3 e^{-2x}\,dx = \frac{3}{2}.
$$
We record four elementary properties of $S$:
1. *Nondecreasing on $[0, \infty)$:* $r \mapsto S(r)$ extends to $\mathbb{R}$ as a convex, even function (by $x \mapsto -x$). For $0 \le r_1 \le r_2$ ($r_2 > 0$), writing $r_1 = \frac{r_2 + r_1}{2r_2} r_2 + \frac{r_2 - r_1}{2r_2}(-r_2)$ gives $S(r_1) \le S(r_2)$. In particular, $S(r) \ge S(0) = \frac{3}{2}$.
2. *Two-sided bounds:* Since $e^{2r} > 1 + 2r > 1 + r/2$ for $r > 0$, we have $r < S(r) < r + \frac{1}{r}$ for all $r > 0$. Thus $0 < \frac{1}{r} - \frac{1}{S(r)} < \frac{1}{r(r^2 + 1)} < \frac{1}{r^3}$ and $r^2(\frac{1}{r} - \frac{1}{S(r)}) < \frac{r}{r^2 + 1} \le \frac{1}{2}$.
3. *$1$-Lipschitz and monotonicity of $V_0(r) := \frac{1}{r} - \frac{1}{S(r)}$:* By the triangle inequality, $0 \le S(r_2) - S(r_1) \le r_2 - r_1$ for $0 < r_1 < r_2$. Since $S(r_j) > r_j$,
   $$
   \frac{1}{S(r_1)} - \frac{1}{S(r_2)} = \frac{S(r_2) - S(r_1)}{S(r_1) S(r_2)} \le \frac{r_2 - r_1}{r_1 r_2} = \frac{1}{r_1} - \frac{1}{r_2},
   $$
   so $V_0(r_2) \le V_0(r_1)$: $V_0$ is nonincreasing on $(0, \infty)$.
4. *Monotonicity of $R_0$:* For $a > b \ge 0$, $\partial_a R_0(a, b) = 1 - \frac{b^2}{3a^2} \ge \frac{2}{3} > 0$ and $\partial_b R_0(a, b) = \frac{2b}{3a} \ge 0$. By symmetry and continuity, $R_0$ is nondecreasing in each variable on $[0, \infty)^2$, and $R_0(a, b) \le a + b$.

**Proposition 2 ($t = 0$ reduction).** *Let $\varepsilon \in \{+1, -1\}$ and $\psi \in H^1_\varepsilon(\mathbb{R}^6)$ with $\langle G, \psi \rangle = 0$. Define $f(x_2) := \sqrt{2}\int_{\mathbb{R}^3} e_0(x_1)\psi(x_1, x_2)\,dx_1$. Then $f \in H^1(\mathbb{R}^3)$, $\langle e_0, f \rangle = 0$, and*
$$
q_0[\psi] \ge \frac{1}{2}\|\nabla f\|_2^2 - \int_{\mathbb{R}^3} \left(\frac{1}{|x|} - \frac{1}{S(|x|)}\right)|f(x)|^2\,dx - \varepsilon \iint_{\mathbb{R}^6} \frac{|x_1 - x_2|}{S(|x_1|) S(|x_2|)} e_0(x_1) e_0(x_2) \overline{f(x_1)} f(x_2)\,dx_1\,dx_2.
\tag{4.1}
$$

*Proof.* By Cauchy–Schwarz and Fubini, $f \in H^1(\mathbb{R}^3)$ with $\nabla f(x_2) = \sqrt{2}\int e_0(x_1) \nabla_2 \psi(x_1, x_2)\,dx_1$, and $\langle e_0, f \rangle = \sqrt{2}\langle G, \psi \rangle = 0$. Set $\varphi(x_1, x_2) = \frac{1}{\sqrt{2}}(e_0(x_1) f(x_2) + \varepsilon f(x_1) e_0(x_2)) \in H^1_\varepsilon(\mathbb{R}^6)$ and $\eta = \psi - \varphi \in H^1_\varepsilon(\mathbb{R}^6)$. Since $\langle e_0, f \rangle = 0$ and $\|e_0\|_2 = 1$, we have $p_\eta(x_2) := \int e_0(x_1)\eta(x_1, x_2)\,dx_1 = 0$ for a.e. $x_2$ (hence also $\nabla p_\eta = 0$), and by $\Pi$-symmetry $\int e_0(x_2)\eta(x_1, x_2)\,dx_2 = 0$ for a.e. $x_1$.

Let $q_h(u, v) = \frac{1}{2}\int \overline{\nabla u}\cdot\nabla v - \int |x|^{-1}\overline{u}v$ and let $q_0^{\mathrm{free}}$ be $q_0$ without the $|x_1 - x_2|^{-1}$ term. By (2.1), $q_h(u, e_0) + \frac{1}{2}\langle u, e_0 \rangle = 0$ for all $u \in H^1(\mathbb{R}^3)$. Using $\langle e_0, f \rangle = 0$ and $p_\eta = 0$:
- $q_0^{\mathrm{free}}(e_0 \otimes f, e_0 \otimes f) = q_h(f, f)$ and $q_0^{\mathrm{free}}(e_0 \otimes f, f \otimes e_0) = (q_h(e_0, f) + \frac{1}{2}\langle e_0, f \rangle)\langle f, e_0 \rangle + \langle e_0, f \rangle q_h(f, e_0) = 0$, so $q_0^{\mathrm{free}}[\varphi] = q_h(f, f)$;
- $q_0^{\mathrm{free}}(\eta, e_0 \otimes f) = \int [q_h(\eta(\cdot, x_2), e_0) + \frac{1}{2}\langle \eta(\cdot, x_2), e_0 \rangle] f(x_2)\,dx_2 + q_h(p_\eta, f) = 0$, and by $\Pi$-symmetry $q_0^{\mathrm{free}}(\eta, \varphi) = 0$;
- applying Lemma 1(b) (last line) to $\eta(\cdot, x_2)$ for a.e. $x_2$ and to $\eta(x_1, \cdot)$ for a.e. $x_1$ gives $q_0^{\mathrm{free}}[\eta] \ge 0$.

For the repulsion term, put $\alpha(r) = 1/S(r) \in (0, \frac{2}{3}]$ and $\chi(x_1, x_2) = \frac{1}{\sqrt{2}}(e_0(x_1)\alpha(|x_2|)f(x_2) + \varepsilon \alpha(|x_1|)f(x_1)e_0(x_2)) \in L^2(\mathbb{R}^6)$. Note that $|x_1 - x_2|^{1/2}\chi \in L^2(\mathbb{R}^6)$, since
$$
\int_{\mathbb{R}^6} |x_1 - x_2|\, e_0(x_1)^2 \alpha(|x_2|)^2 |f(x_2)|^2\,dx_1\,dx_2 = \int_{\mathbb{R}^3} \frac{|f(x_2)|^2}{S(|x_2|)}\,dx_2 \le \frac{2}{3}\|f\|_2^2 < \infty,
$$
and $|x_1 - x_2|^{-1/2}\psi \in L^2(\mathbb{R}^6)$ by 3D Hardy. Expanding $0 \le \int |x_1 - x_2|^{-1} |\psi - |x_1 - x_2|\chi|^2$ and using $\langle \eta, \chi \rangle = 0$ (since $p_\eta = 0$) gives
$$
\int_{\mathbb{R}^6} \frac{|\psi|^2}{|x_1 - x_2|}\,dx_1\,dx_2 \ge 2\operatorname{Re}\langle \varphi, \chi \rangle - \int_{\mathbb{R}^6} |x_1 - x_2|\,|\chi|^2\,dx_1\,dx_2.
$$
Since $\langle e_0 \otimes f, (\alpha f) \otimes e_0 \rangle = \langle e_0, \alpha f \rangle \langle f, e_0 \rangle = 0$, we have $2\operatorname{Re}\langle \varphi, \chi \rangle = 2\int \frac{|f|^2}{S(|x|)}\,dx$. Expanding $\int |x_1 - x_2|\,|\chi|^2$ gives $\int \frac{|f|^2}{S(|x|)}\,dx$ plus the symmetric exchange integral in (4.1) (which is real by symmetry in $x_1 \leftrightarrow x_2$). Combining with $q_0^{\mathrm{free}}[\psi] \ge q_h(f, f)$ yields (4.1). $\square$

### 4.2. Angular-momentum sectors at $t = 0$

The kernel in (4.1) is bounded by $\frac{4}{9}(|x_1| + |x_2|) e_0(x_1) e_0(x_2) \in L^2(\mathbb{R}^6)$, hence Hilbert–Schmidt, and $0 < V_0(r) < 1/r$ is form-continuous on $H^1(\mathbb{R}^3)$. By density of $C_c^\infty(\mathbb{R}^3 \setminus \{0\}) \cap \{e_0\}^\perp$ and spherical-harmonic decoupling, it suffices to show that for every $L \ge 0$, $\varepsilon \in \{+1, -1\}$, and $u \in C_c^\infty(0, \infty)$ (with $\langle u_0, u \rangle = 0$ when $L = 0$),
$$
\frac{1}{2}\mathcal{T}_L[u] - \int_0^\infty V_0(r)|u(r)|^2\,dr - \varepsilon \int_0^\infty \int_0^\infty \overline{u(a)}\, K^{(0)}_L(a, b)\, u(b)\,da\,db \ge 0,
\tag{4.2}
$$
where $K^{(0)}_L(a, b) = \frac{u_0(a)}{S(a)}\frac{u_0(b)}{S(b)} R_L(a, b)$ and $R_L(a, b) = \frac{1}{2}\int_{-1}^1 \sqrt{a^2 + b^2 - 2ab\mu}\,P_L(\mu)\,d\mu$ (using $4\pi a b e_0(a) e_0(b) = u_0(a) u_0(b)$).

*All $L \ge 1$ (both $\varepsilon = \pm 1$).* Since $\int_{-1}^1 P_L(\mu)\,d\mu = 0$ and $|\sqrt{a^2 + b^2 - 2ab\mu} - \max(a, b)| \le \min(a, b)$ for all $\mu \in [-1, 1]$, Cauchy–Schwarz gives
$$
|R_L(a, b)| \le \frac{\min(a, b)}{2}\int_{-1}^1 |P_L(\mu)|\,d\mu \le \frac{\min(a, b)}{2}\sqrt{2 \cdot \frac{2}{2L+1}} \le \frac{\min(a, b)}{\sqrt{3}} \le \frac{\sqrt{ab}}{\sqrt{3}}.
$$
Therefore, by Cauchy–Schwarz,
$$
\left|\iint \overline{u(a)} K^{(0)}_L(a, b) u(b)\,da\,db\right| \le \frac{1}{\sqrt{3}}\left(\int_0^\infty \frac{|u(r)|}{r}\, r^{3/2}\frac{u_0(r)}{S(r)}\,dr\right)^2 \le \frac{J_0}{\sqrt{3}}\int_0^\infty \frac{|u(r)|^2}{r^2}\,dr,
$$
where $J_0 := \int_0^\infty \frac{4 r^5 e^{-2r}}{S(r)^2}\,dr$. Using $S(r) \ge \frac{3}{2}$ on $(0, \frac{1}{2}]$, $S(r) \ge S(r_k)$ on each of the 60 subintervals $[r_k, r_{k+1}] = [\frac{1}{2} + \frac{k}{8}, \frac{1}{2} + \frac{k+1}{8}]$ of $[\frac{1}{2}, 8]$, and $S(r) \ge r$ on $[8, \infty)$, `verify.py` (Part 2a) certifies $\frac{1}{2} + \frac{J_0}{\sqrt{3}} \le 1.018052 < \frac{9}{8}$. Since $r^2 V_0(r) \le \frac{1}{2}$ and $\frac{1}{2}\mathcal{T}_L[u] \ge \frac{9}{8}\int_0^\infty |u|^2 r^{-2}\,dr$ for all $L \ge 1$, (4.2) holds.

*Sector $L = 0$ ($\varepsilon = \pm 1$, $u \perp u_0$).* This is certified in Section 7.2 and `verify.py` (Part 2b).

---

## 5. Endpoint $t = 1/2$ ($\mathrm{Ps}^-$): Jacobi Decomposition and Reduction

### 5.1. Jacobi coordinates and kinetic identities

Define the two cluster Jacobi coordinates
$$
\rho_2 := r_2 - \frac{1}{2}r_1, \qquad \rho_1 := r_1 - \frac{1}{2}r_2.
$$
The maps $(r_1, r_2) \mapsto (r_1, \rho_2)$ and $(r_1, r_2) \mapsto (r_2, \rho_1)$ each have Jacobian determinant $\pm 1$ (so unit volume element). Inverting $(r_1, r_2) \mapsto (\rho_1, \rho_2)$ gives
$$
r_1 = \frac{4}{3}\rho_1 + \frac{2}{3}\rho_2, \qquad r_2 = \frac{2}{3}\rho_1 + \frac{4}{3}\rho_2, \qquad r_1 - r_2 = \frac{2}{3}(\rho_1 - \rho_2),
$$
with Jacobian determinant $(\frac{16}{9} - \frac{4}{9})^3 = (\frac{4}{3})^3 = \frac{64}{27}$: $dr_1\,dr_2 = \frac{64}{27}\,d\rho_1\,d\rho_2$. Also, by the triangle inequality, $|\rho_1| \le |r_1| + \frac{1}{2}|r_2|$ and $|\rho_2| \le |r_2| + \frac{1}{2}|r_1|$; adding gives $|r_1| + |r_2| \ge \frac{2}{3}(|\rho_1| + |\rho_2|)$. We write $r_{12} := |r_1 - r_2|$, and set
$$
U_1(r_1, r_2) := \frac{1}{r_{12}} - \frac{1}{|r_2|}, \qquad U_2(r_1, r_2) := \frac{1}{r_{12}} - \frac{1}{|r_1|}.
$$
In $(r_1, \rho_2)$ coordinates, writing $\tilde\psi(r_1, \rho_2) = \psi(r_1, \rho_2 + \frac{1}{2}r_1)$, we have $\nabla_{r_1}\tilde\psi = \nabla_1\psi + \frac{1}{2}\nabla_2\psi$ and $\nabla_{\rho_2}\tilde\psi = \nabla_2\psi$, i.e., $\nabla_1\psi = \nabla_{r_1}\tilde\psi - \frac{1}{2}\nabla_{\rho_2}\tilde\psi$. Thus, for all $\varphi, \psi \in H^1(\mathbb{R}^6)$,
$$
\frac{1}{2}\overline{\nabla_1\varphi}\cdot\nabla_1\psi + \frac{1}{2}\overline{\nabla_2\varphi}\cdot\nabla_2\psi + \frac{1}{4}\!\left(\overline{\nabla_1\varphi}\cdot\nabla_2\psi + \overline{\nabla_2\varphi}\cdot\nabla_1\psi\right)
= \frac{1}{2}\overline{\nabla_{r_1}\tilde\varphi}\cdot\nabla_{r_1}\tilde\psi + \frac{3}{8}\overline{\nabla_{\rho_2}\tilde\varphi}\cdot\nabla_{\rho_2}\tilde\psi,
\tag{5.1}
$$
and symmetrically in $(r_2, \rho_1)$. Moreover, for any two complex vectors $a, b \in \mathbb{C}^3$, expanding both sides gives the exact two-channel identity
$$
\frac{1}{2}|a|^2 + \frac{1}{2}|b|^2 + \frac{1}{2}\operatorname{Re}(\overline{a}\cdot b)
= \frac{1}{3}\left|a + \frac{1}{2}b\right|^2 + \frac{1}{3}\left|b + \frac{1}{2}a\right|^2 + \frac{1}{12}|a - b|^2.
\tag{5.2}
$$
(Indeed, the coefficients of $|a|^2$ and $|b|^2$ are $\frac{1}{3} + \frac{1}{12} + \frac{1}{12} = \frac{1}{2}$, and of $\operatorname{Re}(\overline{a}\cdot b)$ is $\frac{1}{3} + \frac{1}{3} - \frac{1}{6} = \frac{1}{2}$.) Changing variables to $u = r_1 - r_2$, $v = \frac{1}{2}(r_1 + r_2)$ (unit Jacobian, $\nabla_u \eta = \frac{1}{2}(\nabla_1\eta - \nabla_2\eta)$) and applying 3D Hardy in $u$ for a.e. $v$ gives
$$
\frac{1}{12}\int_{\mathbb{R}^6} |\nabla_1\eta - \nabla_2\eta|^2\,dr_1\,dr_2 = \frac{1}{3}\int_{\mathbb{R}^6} |\nabla_u\eta|^2\,du\,dv \ge \frac{1}{12}\int_{\mathbb{R}^6} \frac{|\eta|^2}{r_{12}^2}\,dr_1\,dr_2
\tag{5.3}
$$
for all $\eta \in H^1(\mathbb{R}^6)$.

### 5.2. The two-channel overlap operator and orthogonal decompositions

For $\varepsilon \in \{+1, -1\}$ and $f \in L^2(\mathbb{R}^3)$, define $J_\varepsilon : L^2(\mathbb{R}^3) \to L^2_\varepsilon(\mathbb{R}^6)$ by
$$
(J_\varepsilon f)(r_1, r_2) := \frac{1}{\sqrt{2}}\left(e_0(r_1) f(\rho_2) + \varepsilon\, e_0(r_2) f(\rho_1)\right),
$$
and for $\psi \in L^2(\mathbb{R}^6)$ define $p_\psi(\rho_2) := \int_{\mathbb{R}^3} e_0(r_1)\psi(r_1, \rho_2 + \frac{1}{2}r_1)\,dr_1$. (Note that $p_\psi \in H^1(\mathbb{R}^3)$ whenever $\psi \in H^1(\mathbb{R}^6)$, with $\nabla p_\psi(\rho_2) = \int e_0(r_1) \nabla_{\rho_2}\tilde\psi(r_1, \rho_2)\,dr_1$.) Define the overlap operator $\mathcal{S}$ on $L^2(\mathbb{R}^3)$ by
$$
(\mathcal{S} f)(\rho_2) := \int_{\mathbb{R}^3} e_0(r_1) e_0(r_2) f(\rho_1)\,dr_1 = \int_{\mathbb{R}^3} \mathcal{S}(\rho_2, \rho_1) f(\rho_1)\,d\rho_1,
$$
where $\mathcal{S}(\rho_2, \rho_1) = \frac{64}{27\pi} \exp\!\left(-|\frac{4}{3}\rho_1 + \frac{2}{3}\rho_2| - |\frac{2}{3}\rho_1 + \frac{4}{3}\rho_2|\right)$. Then $p_{J_\varepsilon f} = \frac{1}{\sqrt{2}}(I + \varepsilon \mathcal{S}) f$ and $\|J_\varepsilon f\|_2^2 = \langle f, (I + \varepsilon \mathcal{S}) f \rangle$.

**Lemma 2.** *$\mathcal{S}$ is compact and self-adjoint on $L^2(\mathbb{R}^3)$ with $\|\mathcal{S}\| < 1$, and $\mathcal{S}$ maps $L^2(\mathbb{R}^3)$ boundedly into $H^1(\mathbb{R}^3)$.*

*Proof.* The kernel $\mathcal{S}(\rho_2, \rho_1)$ is real, symmetric, and satisfies $0 < \mathcal{S}(\rho_2, \rho_1) \le \frac{64}{27\pi} e^{-\frac{2}{3}(|\rho_1| + |\rho_2|)} \in L^2(\mathbb{R}^6)$, so $\mathcal{S}$ is Hilbert–Schmidt (hence compact) and self-adjoint. Since $x \mapsto e^{-|x|}$ is locally Lipschitz with $|\nabla e^{-|x|}| = e^{-|x|}$ a.e., the weak gradient $\nabla_{\rho_2}\mathcal{S}(\rho_2, \rho_1)$ satisfies $|\nabla_{\rho_2}\mathcal{S}(\rho_2, \rho_1)| \le (\frac{2}{3} + \frac{4}{3})\mathcal{S}(\rho_2, \rho_1) = 2\mathcal{S}(\rho_2, \rho_1) \in L^2(\mathbb{R}^6)$; by Fubini, $\mathcal{S} : L^2(\mathbb{R}^3) \to H^1(\mathbb{R}^3)$ is bounded.

Since $\langle f, (I \pm \mathcal{S})f \rangle = \|J_\pm f\|_2^2 \ge 0$, we have $\|\mathcal{S}\| \le 1$. If $\|\mathcal{S}\| = 1$, compactness and self-adjointness yield $\tau \in \{+1, -1\}$ and $f \in L^2(\mathbb{R}^3) \setminus \{0\}$ with $\mathcal{S} f = \tau f$. Because $\rho_2 \mapsto \mathcal{S}(\rho_2, \cdot)$ is continuous into $L^2(\mathbb{R}^3)$ (by dominated convergence with bound $\frac{64}{27\pi} e^{-\frac{2}{3}|\rho_1|}$), replacing $f$ by $\tau \mathcal{S} f$ gives a continuous representative. Since $\|J_{-\tau} f\|_2^2 = \langle f, (I - \tau \mathcal{S})f \rangle = 0$, continuity implies
$$
e_0\!\left(\tfrac{4}{3}\rho_1 + \tfrac{2}{3}\rho_2\right) f(\rho_2) = \tau\, e_0\!\left(\tfrac{2}{3}\rho_1 + \tfrac{4}{3}\rho_2\right) f(\rho_1) \qquad \text{for all } \rho_1, \rho_2 \in \mathbb{R}^3.
$$
Setting $\rho_1 = 0$ gives $f(\rho_2) = \tau f(0) e^{-\frac{2}{3}|\rho_2|}$. Since $f \not\equiv 0$, $f(0) \ne 0$; setting $\rho_2 = 0$ then gives $\tau = 1$. Now taking $\rho_1 = \hat e$ and $\rho_2 = -2\hat e$ (for a unit vector $\hat e$) gives $r_1 = 0$ and $r_2 = -2\hat e$, so $f(0) e^{-4/3} = f(0) e^{-2} e^{-2/3} = f(0) e^{-8/3}$, a contradiction. Hence $\|\mathcal{S}\| < 1$. $\square$

Fix the normalized, real, radial Schwartz function
$$
h_0(\rho) := \pi^{-3/4} e^{-|\rho|^2 / 2}, \qquad \|h_0\|_{L^2(\mathbb{R}^3)} = 1,
$$
and let $Q_h := I - |h_0\rangle\langle h_0|$ be the orthogonal projection onto $\mathcal{V} := \{h_0\}^\perp \subset L^2(\mathbb{R}^3)$. By Lemma 2, $I + \mathcal{S} \ge (1 - \|\mathcal{S}\|)I$ is invertible on $L^2(\mathbb{R}^3)$ and $Q_h(I - \mathcal{S})|_{\mathcal{V}} \ge (1 - \|\mathcal{S}\|)I_{\mathcal{V}}$ is invertible on $\mathcal{V}$. Hence:
- **Symmetric decomposition.** For every $\psi_+ \in H^1_+(\mathbb{R}^6)$, set $f := \sqrt{2}(I + \mathcal{S})^{-1} p_{\psi_+} \in L^2(\mathbb{R}^3)$. Then $f = \sqrt{2} p_{\psi_+} - \mathcal{S} f \in H^1(\mathbb{R}^3)$ by Lemma 2, and $\eta := \psi_+ - J_+ f \in H^1_+(\mathbb{R}^6)$ satisfies $p_\eta = p_{\psi_+} - \frac{1}{\sqrt{2}}(I + \mathcal{S})f = 0$ (and by symmetry $\int e_0(r_2)\eta(\rho_1 + \frac{1}{2}r_2, r_2)\,dr_2 = 0$).
- **Antisymmetric decomposition.** For every $\psi_- \in H^1_-(\mathbb{R}^6)$, let $f \in \mathcal{V}$ be the unique solution of $Q_h(I - \mathcal{S})f = \sqrt{2} Q_h p_{\psi_-}$. Then $(I - \mathcal{S})f = \sqrt{2} p_{\psi_-} - \sqrt{2} c h_0$ for some $c \in \mathbb{C}$, so $f = \sqrt{2} p_{\psi_-} - \sqrt{2} c h_0 + \mathcal{S} f \in H^1(\mathbb{R}^3) \cap \{h_0\}^\perp$. Setting $\eta := \psi_- - J_- f \in H^1_-(\mathbb{R}^6)$, we have $p_\eta = c h_0$, and by antisymmetry $p_{2,\eta}(\rho_1) := \int e_0(r_2)\eta(\rho_1 + \frac{1}{2}r_2, r_2)\,dr_2 = -p_\eta(\rho_1) = -c h_0(\rho_1)$. In particular,
  $$
  \langle J_- h_0, \eta \rangle = \frac{1}{\sqrt{2}}\left(\langle h_0, p_\eta \rangle - \langle h_0, p_{2,\eta} \rangle\right) = \sqrt{2}\, c, \qquad \|p_\eta\|_2^2 + \|p_{2,\eta}\|_2^2 = 2|c|^2 = |\langle J_- h_0, \eta \rangle|^2.
  \tag{5.4}
  $$

### 5.3. Exchange kernel and completion of the square

**Lemma 3 (Channel and exchange terms).** *For every $f \in H^1(\mathbb{R}^3)$ and $\varepsilon \in \{+1, -1\}$,*
$$
q_{1/2}[J_\varepsilon f] = \frac{3}{8}\|\nabla f\|_2^2 + \varepsilon \iint_{\mathbb{R}^6} \overline{f(\rho_2)}\, K_{\mathrm{ex}}(\rho_1, \rho_2)\, f(\rho_1)\,d\rho_1\,d\rho_2,
$$
*where (with $r_1 = \frac{4}{3}\rho_1 + \frac{2}{3}\rho_2$, $r_2 = \frac{2}{3}\rho_1 + \frac{4}{3}\rho_2$, $r_{12} = |r_1 - r_2|$)*
$$
K_{\mathrm{ex}}(\rho_1, \rho_2) := \frac{64}{27\pi} e^{-|r_1| - |r_2|} \left(-\frac{5}{6} + \frac{1}{3|r_1|} + \frac{1}{3|r_2|} + \frac{1}{r_{12}} - \frac{2}{3}\frac{r_1 \cdot r_2}{|r_1|\,|r_2|}\right).
$$

*Proof.* First observe that $K_{\mathrm{ex}} \in L^2(\mathbb{R}^6)$: changing back to $(r_1, r_2)$, $e^{-2|r_1|-2|r_2|}$ times $1$, $|r_1|^{-2}$, $|r_2|^{-2}$, and $r_{12}^{-2}$ are all integrable on $\mathbb{R}^6$ (for $r_{12}^{-2}$, $\int_{\mathbb{R}^3} e^{-2|r_1|} |r_1 - r_2|^{-2}\,dr_1 \le 4\pi \int_0^1 dr + \int e^{-2|r_1|}\,dr_1 = 5\pi$). Hence both sides are continuous in $f \in H^1(\mathbb{R}^3)$, so by density we may assume $f \in C_c^\infty(\mathbb{R}^3)$.

Write $\varphi_1(r_1, r_2) = e_0(r_1) f(\rho_2)$ and $\varphi_2(r_1, r_2) = e_0(r_2) f(\rho_1)$. By (5.1) and (2.1),
$$
q_{1/2}[\varphi_1] = \frac{3}{8}\|\nabla f\|_2^2 + \int_{\mathbb{R}^3} |f(\rho_2)|^2 \left(\int_{\mathbb{R}^3} \left(\frac{1}{|\rho_2 - \frac{1}{2}r_1|} - \frac{1}{|\rho_2 + \frac{1}{2}r_1|}\right) e_0(r_1)^2\,dr_1\right) d\rho_2 = \frac{3}{8}\|\nabla f\|_2^2,
$$
because the inner integrand is in $L^1(\mathbb{R}^3)$ and odd under $r_1 \mapsto -r_1$. By symmetry, $q_{1/2}[\varphi_2] = \frac{3}{8}\|\nabla f\|_2^2$.

For $q_{1/2}(\varphi_1, \varphi_2)$, using (5.1) in $(r_2, \rho_1)$ coordinates, (2.1) in $r_2$, and integrating by parts in $\rho_1$ (since $f \in C_c^\infty(\mathbb{R}^3)$ and $\varphi_1 \in H^1(\mathbb{R}^6)$), we get
$$
q_{1/2}(\varphi_1, \varphi_2) = \int_{\mathbb{R}^6} \overline{f(\rho_2)}\, e_0(r_1) e_0(r_2) \left(-\frac{3}{8}\Delta_{\rho_1} f(\rho_1) + U_2 f(\rho_1)\right) dr_1\,dr_2.
$$
Change variables to $(\rho_1, \rho_2)$ (Jacobian $\frac{64}{27}$) and fix $\rho_2 \in \mathbb{R}^3 \setminus \{0\}$. Set $F(\rho_1) := e_0(\frac{4}{3}\rho_1 + \frac{2}{3}\rho_2) e_0(\frac{2}{3}\rho_1 + \frac{4}{3}\rho_2)$, which is smooth on $\mathbb{R}^3 \setminus \{a_1, a_2\}$ with $a_1 = -\frac{1}{2}\rho_2$, $a_2 = -2\rho_2$. For $0 < \delta < \frac{3}{4}|\rho_2|$, the balls $B_\delta(a_1)$ and $B_\delta(a_2)$ are disjoint; applying Green's second identity on $\Omega_\delta = \mathbb{R}^3 \setminus (B_\delta(a_1) \cup B_\delta(a_2))$ gives
$$
\int_{\Omega_\delta} F\,\Delta f\,d\rho_1 = \int_{\Omega_\delta} (\Delta F)\,f\,d\rho_1 + \int_{\partial \Omega_\delta} (F\,\partial_\nu f - f\,\partial_\nu F)\,dS.
$$
Since $F$, $\nabla F$, $f$, and $\nabla f$ are uniformly bounded on $\mathbb{R}^3 \setminus \{a_1, a_2\}$ and $|\partial \Omega_\delta| = 8\pi \delta^2$, the boundary term vanishes as $\delta \to 0$. On $\mathbb{R}^3 \setminus \{a_1, a_2\}$, using $\Delta e_0(x) = (1 - 2/|x|)e_0(x)$ and $\nabla e_0(x) = -\hat x e_0(x)$,
$$
\frac{\Delta_{\rho_1} F}{F} = \frac{16}{9}\left(1 - \frac{2}{|r_1|}\right) + \frac{4}{9}\left(1 - \frac{2}{|r_2|}\right) + 2\cdot\frac{4}{3}\cdot\frac{2}{3}\,\hat r_1 \cdot \hat r_2 = \frac{20}{9} - \frac{32}{9|r_1|} - \frac{8}{9|r_2|} + \frac{16}{9}\,\hat r_1 \cdot \hat r_2.
$$
Since $\Delta F \in L^1_{\mathrm{loc}}(\mathbb{R}^3)$, dominated convergence gives $\int F \Delta f = \int (\Delta F) f$. Multiplying by $-\frac{3}{8}$ and adding $U_2 = \frac{1}{r_{12}} - \frac{1}{|r_1|}$ yields $-\frac{5}{6} + (\frac{4}{3} - 1)\frac{1}{|r_1|} + \frac{1}{3|r_2|} + \frac{1}{r_{12}} - \frac{2}{3}\hat r_1 \cdot \hat r_2$. Since $K_{\mathrm{ex}}$ is real and symmetric in $(\rho_1, \rho_2)$, $q_{1/2}(\varphi_1, \varphi_2)$ is real, and $q_{1/2}[J_\varepsilon f] = \frac{1}{2}(q_{1/2}[\varphi_1] + q_{1/2}[\varphi_2] + 2\varepsilon \operatorname{Re} q_{1/2}(\varphi_1, \varphi_2))$ gives the claim. $\square$

Now define, for $\rho > 0$ and $\rho_1, \rho_2 \in \mathbb{R}^3$,
$$
I_2(\rho) := \int_{\mathbb{R}^3} r_{12} U_1^2\, e_0(r_1)^2\,dr_1, \qquad I_1(\rho) := \int_{\mathbb{R}^3} r_{12} U_1\, e_0(r_1)^2\,dr_1 = \int_{\mathbb{R}^3} \left(1 - \frac{r_{12}}{|r_2|}\right) e_0(r_1)^2\,dr_1
$$
(evaluated at $\rho_2 = \rho \hat e$, so $r_{12} = |\rho \hat e - \frac{1}{2}r_1|$ and $|r_2| = |\rho \hat e + \frac{1}{2}r_1|$; Section 6.1 shows $I_1, I_2 \in L^\infty(0, \infty)$), and
$$
K_{\mathrm{tot}}(\rho_1, \rho_2) := K_{\mathrm{ex}}(\rho_1, \rho_2) - \frac{64}{27\pi} e^{-|r_1|-|r_2|} r_{12} U_1 U_2
= \frac{64}{27\pi} e^{-|r_1|-|r_2|} k_{\mathrm{tot}}(r_1, r_2),
$$
where, because $r_{12} U_1 U_2 = \frac{1}{r_{12}} - \frac{1}{|r_1|} - \frac{1}{|r_2|} + \frac{r_{12}}{|r_1|\,|r_2|}$, the $1/r_{12}$ term cancels:
$$
k_{\mathrm{tot}}(r_1, r_2) := -\frac{5}{6} + \frac{4}{3|r_1|} + \frac{4}{3|r_2|} - \frac{r_{12}}{|r_1|\,|r_2|} - \frac{2}{3}\hat r_1 \cdot \hat r_2.
\tag{5.5}
$$
Since $0 \le r_{12} \le |r_1| + |r_2|$, we have $0 \le \frac{r_{12}}{|r_1||r_2|} \le \frac{1}{|r_1|} + \frac{1}{|r_2|}$, so $0 \le \frac{4}{3|r_1|} + \frac{4}{3|r_2|} - \frac{r_{12}}{|r_1||r_2|} \le \frac{4}{3|r_1|} + \frac{4}{3|r_2|}$, and thus
$$
|k_{\mathrm{tot}}(r_1, r_2)| \le \frac{3}{2} + \frac{4}{3|r_1|} + \frac{4}{3|r_2|}.
\tag{5.6}
$$
In particular, both $K_{\mathrm{pol}} := K_{\mathrm{ex}} - K_{\mathrm{tot}}$ and $K_{\mathrm{tot}}$ lie in $L^2(\mathbb{R}^6)$ (Hilbert–Schmidt). For $f \in H^1(\mathbb{R}^3)$, set $W_{\varepsilon, f} := \frac{1}{\sqrt{2}}(U_1 \varphi_1 + \varepsilon U_2 \varphi_2)$. Then $r_{12}^{1/2} W_{\varepsilon, f} \in L^2(\mathbb{R}^6)$ (since $\int r_{12} |W_{\varepsilon, f}|^2 \le 2 \|I_2\|_\infty \|f\|_2^2$), and expanding gives
$$
q_{1/2}[J_\varepsilon f] - \int_{\mathbb{R}^6} r_{12} |W_{\varepsilon, f}|^2\,dr_1\,dr_2 = \mathcal{Q}_\varepsilon[f] := \frac{3}{8}\|\nabla f\|_2^2 - \int_{\mathbb{R}^3} I_2(|\rho|)|f(\rho)|^2\,d\rho + \varepsilon \langle f, K_{\mathrm{tot}} f \rangle.
\tag{5.7}
$$

**Proposition 3 ($t = 1/2$ symmetric reduction).** *Define the radial function $p(\rho_2) := \int_{\mathbb{R}^3} e_0(r_1)^2 e_0(\rho_2 + \frac{1}{2}r_1)\,dr_1$, set $G_0(r_1, r_2) := \frac{1}{12}\bigl(e_0(r_1) e^{-b|\rho_2|^2} + e_0(r_2) e^{-b|\rho_1|^2}\bigr)$ with $b = \frac{3}{20}$, and let*
$$
d_G := \int_{\mathbb{R}^6} |G - G_0|^2 \, \frac{120\, r_{12}^2}{10 + 3 r_{12}^2}\,dr_1\,dr_2.
$$
*If $d_G \le \overline{d}_G$ (with $\overline{d}_G > 0$), then for every $\psi_+ \in H^1_+(\mathbb{R}^6)$ with $\langle G, \psi_+ \rangle = 0$, its symmetric decomposition $\psi_+ = J_+ f + \eta$ satisfies*
$$
q_{1/2}[\psi_+] \ge \mathcal{Q}_+[f] + \frac{1}{\overline{d}_G}\left|\langle \sqrt{2}\, p, f \rangle\right|^2.
\tag{5.8}
$$

*Proof.* Since $p_\eta = 0$ and $\eta$ is symmetric, applying (5.2), Lemma 1(b) in $r_1$ at fixed $\rho_2$ and in $r_2$ at fixed $\rho_1$, and (5.3) gives (using $\frac{1}{2} - 2 \cdot \frac{19}{80} = \frac{1}{40}$)
$$
q_{1/2}[\eta] \ge \int_{\mathbb{R}^6} \left(D_{\mathrm{free}}(r_{12}) + \frac{1}{r_{12}}\right) |\eta|^2\,dr_1\,dr_2, \qquad D_{\mathrm{free}}(r_{12}) := \frac{1}{40} + \frac{1}{12 r_{12}^2} = \frac{10 + 3 r_{12}^2}{120\, r_{12}^2}.
$$
For the cross term, by (5.1), (2.1), and $\nabla p_\eta = 0$, $q_{1/2}(\eta, \varphi_1) = \frac{3}{8}\langle \nabla p_\eta, \nabla f \rangle + \langle \eta, U_1 \varphi_1 \rangle = \langle \eta, U_1 \varphi_1 \rangle$, so by symmetry $q_{1/2}(\eta, J_+ f) = \langle \eta, W_{+, f} \rangle$. Completing the square, $\int r_{12}^{-1}|\eta|^2 + 2\operatorname{Re}\langle \eta, W_{+, f} \rangle = \int r_{12}^{-1}|\eta + r_{12} W_{+, f}|^2 - \int r_{12}|W_{+, f}|^2 \ge -\int r_{12}|W_{+, f}|^2$.

Finally, $G_0 = J_+(\frac{\sqrt{2}}{12} e^{-b|\cdot|^2})$ satisfies $\langle G_0, \eta \rangle = 0$ (since $p_\eta = 0$), and $\langle G, J_+ f \rangle = \sqrt{2}\langle G, \varphi_1 \rangle = \langle \sqrt{2}\,p, f \rangle$. Since $\langle G, \psi_+ \rangle = 0$, we have $\langle \sqrt{2}\,p, f \rangle = -\langle G, \eta \rangle = -\langle G - G_0, \eta \rangle$. By Cauchy–Schwarz,
$$
|\langle \sqrt{2}\,p, f \rangle|^2 \le \left(\int_{\mathbb{R}^6} \frac{|G - G_0|^2}{D_{\mathrm{free}}(r_{12})}\,dr_1\,dr_2\right)\left(\int_{\mathbb{R}^6} D_{\mathrm{free}}(r_{12})|\eta|^2\,dr_1\,dr_2\right) \le \overline{d}_G \int_{\mathbb{R}^6} D_{\mathrm{free}}(r_{12})|\eta|^2\,dr_1\,dr_2.
$$
Combining with (5.7) yields (5.8). $\square$

**Proposition 4 ($t = 1/2$ antisymmetric reduction).** *Set $M := \frac{5}{2}$, $g := J_- h_0$, and $s_0 := \int_{\mathbb{R}^6} r_{12} |g|^2\,dr_1\,dr_2$. Suppose $s_0 \le \overline{s}$ with $0 < \overline{s} < 1/M$. Define the real radial functions $k_h := -\frac{3}{8}\Delta h_0 \in L^2(\mathbb{R}^3)$ and*
$$
w(\rho_1) := I_1(|\rho_1|) h_0(\rho_1) - \frac{64}{27\pi}\int_{\mathbb{R}^3} e^{-|r_1| - |r_2|} \left(1 - \frac{r_{12}}{|r_1|}\right) h_0(\rho_2)\,d\rho_2.
$$
*Then for every $\psi_- \in H^1_-(\mathbb{R}^6)$, its antisymmetric decomposition $\psi_- = J_- f + \eta$ ($f \in H^1(\mathbb{R}^3) \cap \{h_0\}^\perp$) satisfies*
$$
q_{1/2}[\psi_-] \ge \mathcal{Q}_-[f] - \frac{M|\alpha|^2 + 2\operatorname{Re}(\overline{\alpha}\beta) + \overline{s}|\beta|^2}{1 - M\overline{s}}, \qquad \alpha := \langle w, f \rangle, \quad \beta := \langle k_h, f \rangle.
\tag{5.9}
$$

*Proof.* Applying (5.2) (dropping $\frac{1}{12}|\nabla_1\eta - \nabla_2\eta|^2 \ge 0$), Lemma 1(a) in both $(r_1, \rho_2)$ and $(r_2, \rho_1)$ (using $\frac{1}{2} = \frac{1}{4} + \frac{1}{4}$), and (5.4) yields
$$
q_{1/2}[\eta] \ge \int_{\mathbb{R}^6} \frac{|\eta|^2}{r_{12}}\,dr_1\,dr_2 - M\bigl(\|p_\eta\|_2^2 + \|p_{2,\eta}\|_2^2\bigr) = \int_{\mathbb{R}^6} \frac{|\eta|^2}{r_{12}}\,dr_1\,dr_2 - M|\langle g, \eta \rangle|^2.
$$
For the cross term, since $p_\eta = c h_0$ and $h_0$ is a real Schwartz function, (5.1) and (2.1) give
$$
q_{1/2}(\eta, \varphi_1) = \frac{3}{8}\langle \nabla p_\eta, \nabla f \rangle + \langle \eta, U_1 \varphi_1 \rangle = \overline{c}\left\langle -\tfrac{3}{8}\Delta h_0, f \right\rangle + \langle \eta, U_1 \varphi_1 \rangle = \overline{c}\,\beta + \langle \eta, U_1 \varphi_1 \rangle.
$$
By antisymmetry of $\eta$ and (5.4) ($\langle \eta, g \rangle = \overline{\langle g, \eta \rangle} = \sqrt{2}\,\overline{c}$),
$$
q_{1/2}(\eta, J_- f) = \sqrt{2}\,q_{1/2}(\eta, \varphi_1) = \sqrt{2}\,\overline{c}\,\beta + \langle \eta, W_{-, f} \rangle = \langle \eta, W_{-, f} + \beta g \rangle.
$$
Next, check $\langle g, r_{12} W_{-, f} \rangle = \langle w, f \rangle$: since $g$ is real and both $g$ and $r_{12} W_{-, f}$ are antisymmetric,
$$
\begin{aligned}
\langle g, r_{12} W_{-, f} \rangle
&= \int_{\mathbb{R}^6} e_0(r_1) h_0(\rho_2)\, r_{12}\bigl(U_1 e_0(r_1) f(\rho_2) - U_2 e_0(r_2) f(\rho_1)\bigr)\,dr_1\,dr_2 \\
&= \int_{\mathbb{R}^3} I_1(|\rho_2|) h_0(\rho_2) f(\rho_2)\,d\rho_2 - \frac{64}{27\pi}\iint_{\mathbb{R}^6} e^{-|r_1|-|r_2|}\left(1 - \frac{r_{12}}{|r_1|}\right) h_0(\rho_2) f(\rho_1)\,d\rho_1\,d\rho_2 = \langle w, f \rangle,
\end{aligned}
$$
where Fubini applies because $|1 - r_{12}/|r_1|| \le |r_2|/|r_1|$ and $e^{-|r_1|-|r_2|}|r_2|/|r_1| \in L^2(\mathbb{R}^6)$ (which also implies $w \in L^2(\mathbb{R}^3)$).

Now set $s := s_0 \in [0, \overline{s}]$ (so $1 - Ms > 0$), $\lambda := \frac{M\alpha + \beta}{1 - Ms} \in \mathbb{C}$, $\eta_0 := -r_{12}(W_{-, f} + \lambda g)$, and $\zeta := \eta - \eta_0$. Note that $r_{12}^{-1/2}\eta, r_{12}^{-1/2}\eta_0, r_{12}^{1/2} g \in L^2(\mathbb{R}^6)$, so $r_{12}^{-1/2}\zeta \in L^2(\mathbb{R}^6)$ and $\langle g, \zeta \rangle$ is well-defined. Moreover, $\langle g, \eta_0 \rangle = -(\alpha + s\lambda)$, so
$$
r_{12}^{-1}\eta_0 - M\langle g, \eta_0 \rangle g = -W_{-, f} + \bigl(M\alpha - (1 - Ms)\lambda\bigr) g = -(W_{-, f} + \beta g).
$$
Hence the cross term in $\zeta$ cancels in $F(\eta) := \int r_{12}^{-1}|\eta|^2 - M|\langle g, \eta \rangle|^2 + 2\operatorname{Re}\langle \eta, W_{-, f} + \beta g \rangle$:
$$
F(\eta) = \left(\int_{\mathbb{R}^6} \frac{|\zeta|^2}{r_{12}}\,dr_1\,dr_2 - M|\langle g, \zeta \rangle|^2\right) + \operatorname{Re}\langle \eta_0, W_{-, f} + \beta g \rangle.
$$
By Cauchy–Schwarz, $|\langle g, \zeta \rangle|^2 \le s \int r_{12}^{-1}|\zeta|^2$, so the first term is at least $(1 - Ms)\int r_{12}^{-1}|\zeta|^2 \ge 0$. For the second term,
$$
-\operatorname{Re}\langle \eta_0, W_{-, f} + \beta g \rangle = \int_{\mathbb{R}^6} r_{12}|W_{-, f}|^2 + \operatorname{Re}\!\bigl(\overline{\lambda}(\alpha + s\beta) + \overline{\alpha}\beta\bigr) = \int_{\mathbb{R}^6} r_{12}|W_{-, f}|^2 + \mathcal{R}(s; \alpha, \beta),
$$
where
$$
\mathcal{R}(s; \alpha, \beta) := \frac{M|\alpha|^2 + 2\operatorname{Re}(\overline{\alpha}\beta) + s|\beta|^2}{1 - Ms} = \frac{|M\alpha + \beta|^2}{M(1 - Ms)} - \frac{|\beta|^2}{M}.
$$
The second expression shows immediately that $s \mapsto \mathcal{R}(s; \alpha, \beta)$ is nondecreasing on $[0, 1/M)$ for all $\alpha, \beta \in \mathbb{C}$, so $\mathcal{R}(s_0; \alpha, \beta) \le \mathcal{R}(\overline{s}; \alpha, \beta)$. Combining with (5.7) yields (5.9). $\square$

---

## 6. Explicit Formulas and Analytic Bounds at $t = 1/2$

### 6.1. Folded formulas and bounds for $I_2(\rho)$ and $I_1(\rho)$

For $\rho > 0$, substitute $r_1 = 2\rho y$ ($dr_1 = 8\rho^3 dy$, $e_0(r_1)^2 = \pi^{-1} e^{-4\rho |y|}$). With $t = |y|$, $\mu = \hat e \cdot \hat y$, $u = \sqrt{1 + t^2 - 2t\mu}$, and $v = \sqrt{1 + t^2 + 2t\mu}$, we have $I_2(\rho) = 32\rho^2 \int_0^\infty t^2 e^{-4\rho t}\phi_2(t)\,dt$ and $I_1(\rho) = -32\rho^3 \int_0^\infty t^2 e^{-4\rho t}\phi_1(t)\,dt$, where
$$
\phi_2(t) := \frac{1}{2}\int_{-1}^1 u\left(\frac{1}{u} - \frac{1}{v}\right)^2 d\mu = \frac{1}{2}\int_{-1}^1 \left(\frac{1}{u} - \frac{2}{v} + \frac{u}{v^2}\right) d\mu, \qquad
\phi_1(t) := \frac{1}{2}\int_{-1}^1 \left(\frac{u}{v} - 1\right) d\mu.
$$
By scaling homogeneity, for $s > 1$, $\phi_2(s) = s^{-1}\phi_2(1/s)$ and $\phi_1(s) = \phi_1(1/s)$. Substituting $s = 1/t$ on $(1, \infty)$ folds both integrals onto $(0, 1)$:
$$
I_2(\rho) = 32\rho^2 \int_0^1 \phi_2(t)\left(t^2 e^{-4\rho t} + t^{-3} e^{-4\rho/t}\right) dt, \qquad
I_1(\rho) = -32\rho^3 \int_0^1 \phi_1(t)\left(t^2 e^{-4\rho t} + t^{-4} e^{-4\rho/t}\right) dt.
\tag{6.1}
$$

Equivalently, setting $v = \rho t$ in the unfolded formula for $I_1$ and using $\phi_1(s) = \phi_1(1/s)$ gives
$$
I_1(\rho) = -32 \int_0^\infty v^2 e^{-4v}\, \phi_1\!\left(\min\!\left(\frac{v}{\rho}, \frac{\rho}{v}\right)\right) dv.
\tag{6.1b}
$$

For $t \in (0, 1)$, set $u_- = 1 - t$, $u_+ = 1 + t$, and $C = \sqrt{2(1 + t^2)}$, so $u^2 + v^2 = C^2 = u_-^2 + u_+^2$.
- **Closed form of $\phi_2$.** Since $\frac{1}{2}\int_{-1}^1 u^{-1}\,d\mu = \frac{1}{2}\int_{-1}^1 v^{-1}\,d\mu = 1$, substituting $u\,du = -t\,d\mu$ gives
  $$
  \phi_2(t) = \frac{1}{2t}\int_{u_-}^{u_+} \frac{u^2}{C^2 - u^2}\,du - 1 = \frac{C}{4t}\left[\ln\frac{C + u}{C - u}\right]_{u_-}^{u_+} - 2 = \frac{C}{2t}\ln\frac{u_+(C + u_+)}{u_-(C + u_-)} - 2,
  $$
  using $C^2 - u_+^2 = u_-^2$ and $C^2 - u_-^2 = u_+^2$ so that $\frac{C+u_+}{C-u_+} = \frac{(C+u_+)^2}{u_-^2}$ and $\frac{C+u_-}{C-u_-} = \frac{(C+u_-)^2}{u_+^2}$.
- **Pointwise bounds on $\phi_2$.** Pairing $\mu$ with $-\mu$ and using $v^2 - u^2 = 4t\mu$,
  $$
  \phi_2(t) = \frac{1}{2}\int_0^1 \frac{(v - u)^2(u + v)}{u^2 v^2}\,d\mu = 8t^2 \int_0^1 \frac{\mu^2}{u^2 v^2 (u + v)}\,d\mu.
  $$
  Since $u^2 v^2 = (1 + t^2)^2 - 4t^2\mu^2 \ge (1 - t^2)^2$ and $u + v = |\hat e - y| + |\hat e + y| \ge 2$, we obtain
  $$
  0 \le \phi_2(t) \le \frac{4t^2}{3(1 - t^2)^2} \qquad (0 < t < 1).
  \tag{6.2}
  $$
  Also, since $C < 2$, $u_+ < 2$, $C + u_+ < 4$, and $C + u_- > \sqrt{2} > 1$, we have $\phi_2(t) < \frac{1}{t}\ln\frac{8}{1 - t}$ for all $t \in (0, 1)$.
- **Closed form and bounds on $\phi_1$.** Substituting $v\,dv = t\,d\mu$ gives
  $$
  \phi_1(t) = \frac{1}{2t}\int_{u_-}^{u_+} \sqrt{C^2 - v^2}\,dv - 1 = \frac{1}{4t}\left[v\sqrt{C^2 - v^2} + C^2 \arcsin\frac{v}{C}\right]_{u_-}^{u_+} - 1.
  $$
  The first term vanishes ($u_+ u_- - u_- u_+ = 0$). Writing $\theta = \arcsin(u_+/C) \in (\frac{\pi}{4}, \frac{\pi}{2})$, we have $\cos\theta = u_-/C$, so $\tan\theta = \frac{1+t}{1-t} = \tan(\frac{\pi}{4} + \arctan t)$, giving $\theta = \frac{\pi}{4} + \arctan t$ and $\arcsin(u_-/C) = \frac{\pi}{2} - \theta = \frac{\pi}{4} - \arctan t$. Hence
  $$
  \phi_1(t) = \frac{1 + t^2}{t}\arctan t - 1.
  $$
  Since $0 < \arctan t < t$ on $(0, 1)$, we have $\phi_1'(t) = \frac{t - (1 - t^2)\arctan t}{t^2} > 0$, $\lim_{t \to 0^+} \phi_1(t) = 0$, and $\lim_{t \to 1^-} \phi_1(t) = \frac{\pi}{2} - 1$. Extending by continuity to $[0, 1]$, $\phi_1$ is strictly increasing on $[0, 1]$ and satisfies $0 \le \phi_1(t) \le t^2 \le 1$.
- **Small-$\rho$ and large-$\rho$ bounds.** Note that $e > 1 + 1 + \frac{1}{2} + \frac{1}{6} = \frac{8}{3}$, so $e^3 > \frac{512}{27} > 16$, giving $\ln 8 < \ln 16 < 3$. Thus $\int_0^1 \ln\frac{8}{1-t}\,dt = \ln 8 + 1 < 4$ and $\int_{1/2}^1 2\ln\frac{8}{1-t}\,dt = \ln 16 + 1 < 4$. Also, on $(0, \frac{1}{2}]$, (6.2) gives $\phi_2(t) \le \frac{64}{27}t^2 < 3t^2$, and $\int_0^{1/2} t^{-1} e^{-4\rho/t}\,dt = \int_2^\infty s^{-1} e^{-4\rho s}\,ds \le \frac{e^{-8\rho}}{8\rho}$. Therefore, for every $\rho > 0$:
  $$
  I_2(\rho) \le 32\rho^2\left(4 + \frac{3}{8\rho} + 8 \cdot 4\right) = 12\rho + 1152\rho^2.
  $$
  For $\rho \ge 2$, on $(0, \frac{1}{2}]$ we have $(1 - x)^2(1 + 4x) - 1 = x(2 - 7x + 4x^2) \ge 0$ for $x = t^2 \in [0, \frac{1}{4}]$, so $\phi_2(t) \le \frac{4}{3}(t^2 + 4t^4)$, giving
  $$
  32\rho^2 \int_0^{1/2} \phi_2(t) t^2 e^{-4\rho t}\,dt \le \frac{128}{3}\rho^2\left(\frac{4!}{(4\rho)^5} + \frac{4\cdot 6!}{(4\rho)^7}\right) = \frac{1}{\rho^3} + \frac{15}{2\rho^5}.
  $$
  The remaining three pieces of (6.1) are bounded by $32\rho^2 \cdot 4 e^{-2\rho} = 128\rho^2 e^{-2\rho}$ (inner, $[\frac{1}{2}, 1)$), $12\rho e^{-8\rho}$ (outer, $(0, \frac{1}{2}]$), and $1024\rho^2 e^{-4\rho}$ (outer, $[\frac{1}{2}, 1)$). Since $\rho \ge 2$ and $e > 2$, $\frac{12}{\rho}e^{-6\rho} + 1024 e^{-2\rho} \le 6 e^{-12} + 1024 e^{-4} < 1 + 64 < 128$, so
  $$
  I_2(\rho) \le \frac{1}{\rho^3} + \frac{15}{2\rho^5} + 256\rho^2 e^{-2\rho} \qquad (\rho \ge 2).
  \tag{6.3}
  $$
  Both the right-hand side of (6.3) and $\rho^2$ times it are strictly decreasing on $[2, \infty)$ (as $\frac{d}{d\rho}(\rho^4 e^{-2\rho}) = 2\rho^3(2 - \rho)e^{-2\rho} \le 0$). In particular, $I_2 \in L^\infty(0, \infty)$.

  For $I_1(\rho)$, since $0 \le \phi_1(t) \le t^2$, we have $I_1(\rho) \le 0$ and $|I_1(\rho)| \le 32\rho^3(\int_0^1 t^4\,dt + \int_1^\infty e^{-4\rho s}\,ds) \le 8\rho^2 + \frac{32}{5}\rho^3$ for all $\rho > 0$. Also, since $r_{12} \le |r_1| + |r_2|$, $|I_1(\rho)| = \int (\frac{r_{12}}{|r_2|} - 1)e_0(r_1)^2\,dr_1 \le \int \frac{|r_1|}{|\rho\hat e + r_1/2|} e_0(r_1)^2\,dr_1 = \int_0^\infty \frac{4 r^3 e^{-2r}}{\max(\rho, r/2)}\,dr \le \min(2, \frac{3}{2\rho})$. Thus $I_1 \in L^\infty(0, \infty)$, and $I_1(\rho) \in [-1, 0]$ for all $\rho \ge \frac{3}{2}$.

- **Interval enclosures in `verify.py` (Part 3b).** For $I_2$ on subintervals $[\rho_\ell, \rho_h] \subset [\frac{1}{32}, 12]$, we partition $[t_0, 1 - \varepsilon]$ ($t_0 = \frac{1}{256}$, $\varepsilon = \frac{1}{4096}$) into graded bins $[t_\ell, t_h]$, bound $\phi_2$ above on each bin (using (6.2) for $t_h \le \frac{1}{16}$, and the minimum of (6.2) and a subdivided interval evaluation of the closed form otherwise), integrate $t^2$ and $t^{-3}$ exactly, and bound $\rho^2 e^{-c\rho}$ ($c = 4 t_\ell$ or $4/t_h$) using unimodality (unique maximum $4 e^{-2}/c^2$ at $\rho = 2/c$). The $(0, t_0]$ tail is bounded via (6.2) by $32\rho_h^2 \frac{4}{3(1-t_0^2)^2}\bigl(\frac{t_0^5}{5} + \frac{t_0 e^{-4\rho_\ell/t_0}}{4\rho_\ell}\bigr)$, and the $[1 - \varepsilon, 1)$ tail via $\int_{1-\varepsilon}^1 t^{-1}\ln\frac{8}{1-t}\,dt \le \frac{\varepsilon(\ln(8/\varepsilon) + 1)}{1 - \varepsilon}$ times $32\rho_h^2\bigl(e^{-4\rho_\ell(1-\varepsilon)} + (1-\varepsilon)^{-3} e^{-4\rho_\ell}\bigr)$. For $I_1$ on $[\frac{1}{32}, 6]$, we evaluate (6.1b) on $v$-bins $[k/512, (k+1)/512]$ ($0 \le k < 3072$, $R_v = 6$) and $\rho$-subintervals $[r_a/512, r_b/512]$ using a monotone lookup table of $\phi_1(m/4096)$ ($0 \le m \le 4096$, with $\phi_1(0) = 0$) and exact bin weights $32\int v^2 e^{-4v}\,dv$, rounded outward to integers scaled by $2^{40}$, with tail $0 \le 32\int_6^\infty v^2 e^{-4v}\phi_1\,dv \le 32\int_6^\infty v^2 e^{-4v}\,dv$; multiplying each subinterval enclosure of $I_1$ by the exact nonnegative integral $\int_{r_a/512}^{r_b/512} u_h(\rho)\,d\rho$ and summing also encloses the cell average of $I_1 u_h$. For $\rho \ge 6$ we use $I_1 \in [-1, 0]$.

### 6.2. Radial functions $p_u$, $u_h$, and $k_h$

- For $p(\rho) = \pi^{-3/2}\int_{\mathbb{R}^3} e^{-2|r_1| - |\rho\hat e + r_1/2|}\,dr_1$, set $v = r_1/2$ ($dr_1 = 8 dv$) and use $\int_{-1}^1 e^{-|\rho\hat e + v|}\,d\mu = \frac{1}{\rho v}\int_{|\rho - v|}^{\rho + v} u e^{-u}\,du = \frac{1}{\rho v}\bigl[(1 + |\rho - v|)e^{-|\rho - v|} - (1 + \rho + v)e^{-\rho - v}\bigr]$. Splitting $v \in (0, \rho)$ and $v \in (\rho, \infty)$ yields $p_u(\rho) := \sqrt{4\pi}\,\rho p(\rho)$:
  $$
  p_u(\rho) = \frac{128}{3375}\Bigl((60\rho - 16)e^{-\rho} + (15\rho + 16)e^{-4\rho}\Bigr).
  $$
  For $\rho \ge 1$, both terms are positive and $e^{-4\rho} < e^{-\rho}$, so $0 < p_u(\rho) < \frac{128}{3375}\cdot 75\rho e^{-\rho}$.
- For $h_0(\rho) = \pi^{-3/4} e^{-\rho^2/2}$, the radial functions of $h_0$ and $k_h = -\frac{3}{8}\Delta h_0$ are
  $$
  u_h(r) = 2\pi^{-1/4} r e^{-r^2/2}, \qquad k_{h, u}(r) = -\frac{3}{8}u_h''(r) = \frac{3}{4}\pi^{-1/4} r(3 - r^2) e^{-r^2/2}.
  $$
  Note $u_h$ is increasing on $[0, 1]$ and decreasing on $[1, \infty)$, $\int_{a}^{b} r e^{-r^2/2}\,dr = e^{-a^2/2} - e^{-b^2/2}$, and $\int_{a}^{b} r(3 - r^2)e^{-r^2/2}\,dr = \bigl[(r^2 - 1)e^{-r^2/2}\bigr]_{a}^{b}$.
- The radial function of $w$ in Proposition 4 is
  $$
  w_u(a) = I_1(a) u_h(a) - \int_0^\infty K_{Ug, 0}(a, b)\, u_h(b)\,db, \qquad
  K_{Ug, 0}(a, b) := \frac{128}{27} a b \int_{-1}^1 e^{-|r_1| - |r_2|}\left(1 - \frac{r_{12}}{|r_1|}\right) d\mu,
  $$
  where $|\rho_1| = a$, $|\rho_2| = b$, and $\mu = \hat\rho_1 \cdot \hat\rho_2$.

### 6.3. The $s = |r_1| + |r_2|$ substitution and analytic bounds for $K_{\mathrm{tot}, L}$ and $K_{Ug, 0}$

Fix $a = |\rho_1| > 0$, $b = |\rho_2| > 0$, and $\mu = \hat\rho_1 \cdot \hat\rho_2 \in (-1, 1)$. Set $P := a^2 + b^2$ and $D := \frac{4}{3}(a^2 - b^2)$ (signed). Writing $r_1, r_2$ for $|r_1|, |r_2|$ in this subsection, we have
$$
r_1^2 = \frac{16a^2 + 4b^2 + 16ab\mu}{9}, \qquad r_2^2 = \frac{4a^2 + 16b^2 + 16ab\mu}{9}, \qquad r_{12}^2 = \frac{4}{9}(P - 2ab\mu),
$$
so $r_1^2 - r_2^2 = D$ and $r_1^2 + r_2^2 = \frac{20 P + 32 ab\mu}{9}$, while $\vec r_1 \cdot \vec r_2 = \frac{8P + 20 ab\mu}{9} = \frac{5}{8}(r_1^2 + r_2^2) - \frac{1}{2}P$. Both $r_1$ and $r_2$ are strictly positive and strictly increasing in $\mu \in (-1, 1)$. Set $s := r_1 + r_2$. Then $r_1 - r_2 = D/s$, so
$$
r_1 = \frac{s + D/s}{2}, \qquad r_2 = \frac{s - D/s}{2}, \qquad r_1 r_2 = \frac{s^2 - D^2/s^2}{4}, \qquad r_1^2 + r_2^2 = \frac{q(s)}{2},
$$
where $q(s) := s^2 + D^2/s^2$. As $\mu$ runs from $-1$ to $+1$, $s$ runs strictly increasingly from $s_{\mathrm{lo}}(a, b)$ to $s_{\mathrm{hi}}(a, b)$, where
$$
s_{\mathrm{lo}}(a, b) = \frac{2}{3}\bigl(|2a - b| + |a - 2b|\bigr) = \max\!\left(2|a - b|,\, \frac{2}{3}(a + b)\right), \qquad s_{\mathrm{hi}}(a, b) = 2(a + b).
$$
(For $a \ge 2b$, $|2a-b| + |a-2b| = 3(a-b) \ge a+b$; for $b \le a \le 2b$, it equals $a + b \ge 3(a-b)$; by symmetry the formula holds for all $a, b \ge 0$.) Note that $s_{\mathrm{lo}}^2 \ge 2|a-b|\cdot \frac{2}{3}(a+b) = |D|$, so $s^2 \ge |D|$ and $q'(s) = 2(s^4 - D^2)/s^3 \ge 0$ on $[s_{\mathrm{lo}}, s_{\mathrm{hi}}]$. Solving for $\mu(s)$ and differentiating gives
$$
\mu(s) = \frac{\frac{9}{2}q(s) - 20 P}{32 a b}, \qquad \frac{128}{27} a b\,\frac{d\mu}{ds} = \frac{128}{27}\cdot\frac{9}{64}\cdot 2\left(s - \frac{D^2}{s^3}\right) = \frac{4}{3}\frac{s^2 - D^2/s^2}{s} = \frac{16}{3}\frac{r_1 r_2}{s}.
$$
Also $r_{12}(s)^2 = r_1^2 + r_2^2 - 2\vec r_1 \cdot \vec r_2 = P - \frac{1}{8}q(s)$, and $0 \le r_{12}(s) \le r_1 + r_2 = s$. Multiplying $k_{\mathrm{tot}}$ by $\frac{r_1 r_2}{s}$, the $D^2/s^3$ terms cancel:
$$
-\frac{5}{6}\frac{r_1 r_2}{s} - \frac{2}{3}\frac{\vec r_1 \cdot \vec r_2}{s} = -\frac{5}{24}\left(s - \frac{D^2}{s^3}\right) - \frac{5}{24}\left(s + \frac{D^2}{s^3}\right) + \frac{P}{3s} = -\frac{5}{12}s + \frac{P}{3s},
$$
and $\frac{4}{3}\frac{r_1 + r_2}{s} = \frac{4}{3}$. Therefore, for all $a, b > 0$ and all $L \ge 0$,
$$
K_{\mathrm{tot}, L}(a, b) = \frac{16}{3}\int_{s_{\mathrm{lo}}(a, b)}^{s_{\mathrm{hi}}(a, b)} e^{-s}\, g(s; a, b)\, P_L(\mu(s))\,ds, \qquad
g(s; a, b) := \frac{4}{3} - \frac{5}{12}s + \frac{P}{3s} - \frac{r_{12}(s)}{s},
\tag{6.4}
$$
and $|K_{\mathrm{tot}, L}(a, b)| \le K_{\mathrm{tot}, \mathrm{abs}}(a, b) := \frac{16}{3}\int_{s_{\mathrm{lo}}}^{s_{\mathrm{hi}}} e^{-s}|g(s; a, b)|\,ds$. Similarly, since $(1 - \frac{r_{12}}{r_1})\frac{r_1 r_2}{s} = \frac{r_1 r_2}{s} - \frac{r_2}{s}r_{12}$,
$$
K_{Ug, 0}(a, b) = \frac{16}{3}\int_{s_{\mathrm{lo}}(a, b)}^{s_{\mathrm{hi}}(a, b)} e^{-s}\left(\frac{s - D^2/s^3}{4} - \frac{1 - D/s^2}{2}\,r_{12}(s)\right) ds.
\tag{6.5}
$$
Notice that $|g(s; a, b)| \le \frac{7}{3} + \frac{5}{12}s + \frac{P}{3s}$ (since $0 \le r_{12}/s \le 1$), and in (6.5) the integrand in parentheses has modulus $\frac{r_2}{s}|r_1 - r_{12}| \le \frac{r_2^2}{s} \le s$.

**Analytic pointwise bounds** (used near $a = 0$ or $b = 0$ and for large $s_{\mathrm{lo}}$ / tails): using $r_1 = \frac{2}{3}|2\rho_1 + \rho_2|$, we have $\int_{-1}^1 \frac{ab}{r_1}\,d\mu = \frac{3ab}{\max(2a, b)} = \frac{3}{2}\min(2a, b)$, and symmetrically $\int_{-1}^1 \frac{ab}{r_2}\,d\mu = \frac{3}{2}\min(a, 2b)$. Since $r_1 + r_2 \ge s_{\mathrm{lo}}(a, b) \ge \frac{2}{3}(a + b)$, (5.6) and $|1 - r_{12}/r_1| \le r_2/r_1 \le (2a + 4b)/(3 r_1)$ give, for all $a, b > 0$,
$$
K_{\mathrm{tot}, \mathrm{abs}}(a, b) \le \frac{128}{27} e^{-s_{\mathrm{lo}}(a, b)}\bigl(3ab + 2\min(2a, b) + 2\min(a, 2b)\bigr) \le \frac{128}{27} (3a + 6) e^{-2a/3}\, b e^{-2b/3},
\tag{6.6}
$$
$$
|K_{Ug, 0}(a, b)| \le \frac{128}{27} e^{-s_{\mathrm{lo}}(a, b)} (a + 2b)\min(2a, b),
\tag{6.7}
$$
which implies both $|K_{Ug, 0}(a, b)| \le \frac{256}{27} e^{-2a/3 - 2b/3} a(a + 2b)$ (using $\min(2a, b) \le 2a$) and $|K_{Ug, 0}(a, b)| \le \frac{128}{27} e^{-2a/3}(ab + 2b^2)$ (using $\min(2a, b) \le b$ and $e^{-2b/3} \le 1$).

### 6.4. Exact-convolution upper bounds for $s_0$ and $d_G$

With $u = r_{12}$, since $\vec r_1 \cdot \vec r_2 = \frac{1}{2}(r_1^2 + r_2^2 - u^2)$, the squared Jacobi lengths separate linearly in $(r_1^2, r_2^2, u^2)$:
$$
|\rho_1|^2 = \frac{r_1^2}{2} + \frac{u^2}{2} - \frac{r_2^2}{4}, \qquad |\rho_2|^2 = \frac{r_2^2}{2} + \frac{u^2}{2} - \frac{r_1^2}{4}, \qquad |\rho_1|^2 + |\rho_2|^2 = \frac{r_1^2 + r_2^2}{4} + u^2.
$$
For nonnegative measurable functions $g_1, g_2, g_3$ on $[0, \infty)$ and $R > 0$, define the triangle integral
$$
\mathcal{I}_R(g_1, g_2, g_3) := \int_0^R \int_0^R g_1(r_1) g_2(r_2) \left(\int_{|r_1 - r_2|}^{r_1 + r_2} g_3(u)\,du\right) dr_1\,dr_2.
$$
Using the Hylleraas element $8\pi^2 r_1 r_2 u\,dr_1\,dr_2\,du$ (and, for the direct terms, $(r_1, \rho_2)$ with $v = r_1/2$, $dr_1 = 8\,dv$, $u = |v - \rho_2|$):
- For $s_0 = I_{\mathrm{dir}} - I_{\mathrm{ex}}$ (with $h_0(\rho) = \pi^{-3/4} e^{-\rho^2/2}$):
  $$
  I_{\mathrm{dir}} = \frac{64}{\sqrt{\pi}}\,\mathcal{I}_\infty\!\left(v e^{-4v},\, \rho e^{-\rho^2},\, u^2\right), \qquad
  I_{\mathrm{ex}} = \frac{8}{\sqrt{\pi}}\,\mathcal{I}_\infty\!\left(r e^{-r - r^2/8},\, r e^{-r - r^2/8},\, u^2 e^{-u^2/2}\right).
  $$
  At $R_q = 8$, since $I_{\mathrm{ex}}$ has a nonnegative integrand, $I_{\mathrm{ex}} \ge \frac{8}{\sqrt{\pi}}\mathcal{I}_8(\cdots)$. For the tail of $I_{\mathrm{dir}}$ on $\max(|v|, |\rho|) \ge 8$, using $|v - \rho| \le |v| + |\rho|$, $\int_{\mathbb{R}^3} \frac{8}{\pi}e^{-4|v|}(1, |v|)\,dv = (1, \frac{3}{4}) \le (1, 1)$, $\int_{\mathbb{R}^3} \pi^{-3/2}e^{-|\rho|^2}(1, |\rho|)\,d\rho = (1, \frac{2}{\sqrt{\pi}}) \le (1, 2)$, and $e^{-\rho^2} \le e^{-8\rho}$ for $\rho \ge 8$:
  $$
  I_{\mathrm{dir}} - \frac{64}{\sqrt{\pi}}\mathcal{I}_8 \le 32\int_8^\infty (v^3 + 2v^2)e^{-4v}\,dv + \frac{4}{\sqrt{\pi}}\int_8^\infty (\rho^3 + \rho^2)e^{-8\rho}\,d\rho.
  $$
- For $d_G = I_{GG} - 4c I_{Gd} + 2c^2(I_{dd} + I_{ex})$ (with $c = \frac{1}{12}$, $b = \frac{3}{20}$, $w_D(u) := u \cdot \frac{120 u^2}{10 + 3u^2}$):
  $$
  \begin{aligned}
  I_{GG} &= 8\,\mathcal{I}_\infty\!\left(r e^{-2r},\, r e^{-2r},\, w_D(u)\right), &
  I_{dd} &= 64\pi\,\mathcal{I}_\infty\!\left(v e^{-4v},\, \rho e^{-2b\rho^2},\, w_D(u)\right), \\
  I_{ex} &= 8\pi\,\mathcal{I}_\infty\!\left(r e^{-r - br^2/4},\, r e^{-r - br^2/4},\, w_D(u) e^{-bu^2}\right), &
  I_{Gd} &= 8\sqrt{\pi}\,\mathcal{I}_\infty\!\left(r e^{-2r + br^2/4},\, r e^{-r - br^2/2},\, w_D(u) e^{-bu^2/2}\right).
  \end{aligned}
  $$
  At $R_G = 10$, we drop the nonnegative tail of $I_{Gd}$ (since it enters with $-4c < 0$). Using $\frac{120 u^2}{10 + 3u^2} \le 40$, $\|e^{-b|\cdot|^2}\|_2^2 = (\frac{\pi}{2b})^{3/2}$, $2b\rho^2 = \frac{3}{10}\rho^2 \ge 3\rho$ for $\rho \ge 10$, and $e^{-bu^2} \le 1$, $r + \frac{b}{4}r^2 \ge \frac{11}{8}r$ for $r \ge 10$, the tails on $\max \ge 10$ satisfy:
  $$
  \begin{aligned}
  I_{GG}^{\mathrm{tail}} &\le 320 \int_{10}^\infty r^2 e^{-2r}\,dr, \qquad
  I_{dd}^{\mathrm{tail}} \le 40\left[\left(\frac{\pi}{2b}\right)^{3/2} \cdot 32\int_{10}^\infty v^2 e^{-4v}\,dv + 4\pi \int_{10}^\infty \rho^2 e^{-3\rho}\,d\rho\right], \\
  I_{ex}^{\mathrm{tail}} &\le 80 \cdot 16\pi \left(\int_{10}^\infty r^2 e^{-11r/8}\,dr\right)\left(\int_0^\infty r^2 e^{-r}\,dr\right).
  \end{aligned}
  $$

**Piecewise-constant evaluation of $\mathcal{I}_R$.** Let $R = N h$ ($h > 0$). If $g_1, g_2, g_3$ are replaced by nonnegative piecewise-constant functions taking values $a_i$ on $[ih, (i+1)h)$, $b_j$ on $[jh, (j+1)h)$ ($0 \le i, j < N$), and $c_m$ on $[mh, (m+1)h)$ ($0 \le m < 2N$), set $P_k := \sum_{m=0}^{k-1} c_m$. For $(x, y) \in [0, 1]^2$, let $Z = x + y \in [0, 2]$; then $\int_0^1 \mathbb{P}(Z \ge t)\,dt = \int_0^1 (1 - \frac{t^2}{2})\,dt = \frac{5}{6}$ and $\int_0^1 \mathbb{P}(Z \ge 1 + t)\,dt = \int_0^1 \frac{(1-t)^2}{2}\,dt = \frac{1}{6}$. Hence, by Fubini,
$$
\int_0^1 \int_0^1 \left(\int_0^{k + x + y} c_{\lfloor t \rfloor}\,dt\right) dx\,dy = P_k + \frac{5}{6}c_k + \frac{1}{6}c_{k+1} \qquad (k = i + j).
$$
Similarly, for $d = |i - j| \ge 1$, $|i - j + x - y|$ equals $(d - 1) + x + (1 - y)$ (if $i > j$) or $(d - 1) + y + (1 - x)$ (if $j > i$), which has the same law as $(d - 1) + Z$, giving $P_{d-1} + \frac{5}{6}c_{d-1} + \frac{1}{6}c_d$; for $d = 0$, $\int_0^1 \int_0^1 |x - y|\,dx\,dy = \frac{1}{3}$, giving $\frac{1}{3}c_0$. Therefore
$$
\mathcal{I}_R(a, b, c) = \frac{h^3}{6}\left[\sum_{k=0}^{2N-2} \left(\sum_{i+j=k} a_i b_j\right)(6 P_k + 5 c_k + c_{k+1}) - \sum_{d=-(N-1)}^{N-1} \left(\sum_{i-j=d} a_i b_j\right) Q_{|d|}\right],
$$
where $Q_0 = 2 c_0$ and $Q_d = 6 P_{d-1} + 5 c_{d-1} + c_d$ for $d \ge 1$. Rounding the pointwise upper (resp. lower) bounds of $2^{48} g_\ell$ upward (resp. downward) to nonnegative integers, both convolutions are evaluated in exact integer arithmetic via `fmpz_poly` multiplication (with $a(x) b(x)$ and $a(x) b_{\mathrm{rev}}(x)$). Note that for $g(r) = r e^{c_1 r + c_2 r^2}$, $g'(r) = (1 + c_1 r + 2 c_2 r^2) e^{c_1 r + c_2 r^2}$: when $c_1, c_2 \le 0$, $d(r) = 1 + c_1 r + 2 c_2 r^2$ is nonincreasing on $[0, \infty)$; when $c_2 > 0$, $d(r)$ is convex (so $d(x_0), d(x_1) \le 0$ implies $d \le 0$ on $[x_0, x_1]$); on any remaining bin we bound $r \in [x_0, x_1]$ and take the exact extremum of the quadratic $c_1 r + c_2 r^2$ on $[x_0, x_1]$. For the $u$-factors, $u^2$ and $w_D(u) = u(40 - \frac{400}{10 + 3u^2})$ are nondecreasing on $[0, \infty)$, while $e^{c_2 u^2}$ ($c_2 \le 0$) is nonincreasing. In `verify.py` (Part 3a), using $N = 16384$ ($h = \frac{1}{2048}$) for $s_0$ and $N = 5120$ ($h = \frac{1}{512}$) for $d_G$, this certifies
$$
s_0 \le 0.124724 < \frac{1}{8} =: \overline{s}, \qquad d_G \le 3.22544 < \frac{10}{3} =: \overline{d}_G.
$$

---

## 7. One-Dimensional Radial Certification (Lemma 4)

### 7.1. Green's-matrix discretization and a posteriori Cholesky

**Lemma 4.** *Let $L \in \{0, 1, 2\}$ and let $0 = r_0 < r_1 < \dots < r_m = R_V$ partition $[0, R_V]$ into $I_j = [r_j, r_{j+1}]$ of length $h_j = r_{j+1} - r_j$. Set $e_j := h_j^{-1/2}\mathbf{1}_{I_j}$, $G_L(a, b) := \frac{\min(a, b)^{L+1}}{(2L+1)\max(a, b)^L}$, and define the real symmetric $m \times m$ matrix*
$$
(\mathbf{G}_L)_{jk} := \frac{1}{\sqrt{h_j h_k}}\int_{I_j}\int_{I_k} G_L(a, b)\,da\,db.
$$
*Assume $\mathbf{G}_L$ is strictly positive definite. For every $u \in C_c^\infty(0, \infty)$, let $c \in \mathbb{C}^m$ have entries $c_j := \langle e_j, u \rangle$, and set $\bar u := \sum_{j=0}^{m-1} c_j e_j$ and $\tilde u := u - \bar u$ on $[0, R_V]$. Then:*
1. $\mathcal{T}_L[u] \ge c^* \mathbf{G}_L^{-1} c$. *In particular, for any $v \in \mathbb{R}^m$, $|v^T c| \le (v^T \mathbf{G}_L v)^{1/2} \mathcal{T}_L[u]^{1/2}$.*
2. *On each $I_j$, $\int_{I_j} \tilde u = 0$, $\int_{I_j} |u|^2 = |c_j|^2 + \int_{I_j} |\tilde u|^2$, and $\int_{I_j} |\tilde u|^2\,dr \le \frac{h_j^2}{6}\int_{I_j} |u'|^2\,dr$.*
3. *On each $I_j$, $h_j |c_j|^2 \le \left(\int_{I_j} r^2\,dr\right) \int_{I_j} \frac{|u(r)|^2}{r^2}\,dr$.*
4. *For any real symmetric matrix $\mathbf{M} \in \mathbb{R}^{m \times m}$ and $\gamma_{\mathrm{eff}} > 0$, if $\gamma_{\mathrm{eff}} \mathbf{G}_L - \mathbf{G}_L \mathbf{M} \mathbf{G}_L \succ 0$, then $\gamma_{\mathrm{eff}} \mathcal{T}_L[u] \ge c^* \mathbf{M} c$.*

*Proof.*
1. For each $j$, define $g_j(r) := \int_0^\infty G_L(r, b) e_j(b)\,db = \frac{r^{-L}}{2L+1}\int_0^r b^{L+1} e_j(b)\,db + \frac{r^{L+1}}{2L+1}\int_r^\infty b^{-L} e_j(b)\,db$ for $r > 0$. Differentiating shows $g_j \in C^1(0, \infty) \cap H^2_{\mathrm{loc}}(0, \infty)$ with
   $$
   g_j'(r) = -\frac{L r^{-L-1}}{2L+1}\int_0^r b^{L+1} e_j(b)\,db + \frac{(L+1)r^L}{2L+1}\int_r^\infty b^{-L} e_j(b)\,db, \qquad -g_j''(r) + \frac{L(L+1)}{r^2}g_j(r) = e_j(r) \text{ a.e.}
   $$
   As $r \to 0^+$, $(g_j, g_j')$ is $(O(r), O(1))$ for $L = 0$, $(O(r^2|\ln r|), O(r|\ln r|))$ for $L = 1$, and $(O(r^2), O(r))$ for $L = 2$. For $r > r_{j+1}$, $g_j(r) = C_j r^{-L}$, so $g_j'(r) = 0$ for $L = 0$ and $(g_j, g_j') = (O(r^{-L}), O(r^{-L-1}))$ for $L \in \{1, 2\}$. Thus $g_j' \in L^2(0, \infty)$ (and $g_j/r \in L^2(0, \infty)$ for $L \in \{1, 2\}$; note $g_j$ itself need not be in $L^2$ for $L = 0$), and $g_j(r) g_k'(r) \to 0$ as $r \to 0^+$ and as $r \to \infty$. Integrating by parts on $[\delta, R]$ and sending $\delta \to 0^+$, $R \to \infty$ gives $\mathcal{T}_L(g_j, g_k) = \int_0^\infty g_j e_k\,dr = (\mathbf{G}_L)_{jk}$, and for $u \in C_c^\infty(0, \infty)$, $\mathcal{T}_L(g_j, u) = \int_0^\infty e_j u\,dr = c_j$. Setting $\alpha := \mathbf{G}_L^{-1} c \in \mathbb{C}^m$ and $g := \sum_j \alpha_j g_j$,
   $$
   0 \le \mathcal{T}_L[u - g] = \mathcal{T}_L[u] - 2\operatorname{Re}(\alpha^* c) + \alpha^* \mathbf{G}_L \alpha = \mathcal{T}_L[u] - c^* \mathbf{G}_L^{-1} c.
   $$
   Then $|v^T c| = |(\mathbf{G}_L^{1/2} v)^T (\mathbf{G}_L^{-1/2} c)| \le (v^T \mathbf{G}_L v)^{1/2} (c^* \mathbf{G}_L^{-1} c)^{1/2} \le (v^T \mathbf{G}_L v)^{1/2} \mathcal{T}_L[u]^{1/2}$.
2. Orthogonality of $\tilde u$ to $\mathbf{1}_{I_j}$ gives $\int_{I_j} |u|^2 = |c_j|^2 + \int_{I_j} |\tilde u|^2$ and
   $$
   \int_{I_j} |\tilde u(x)|^2\,dx = \frac{1}{2h_j}\int_{I_j}\int_{I_j} |u(x) - u(y)|^2\,dx\,dy \le \frac{1}{2h_j}\left(\int_{I_j}\int_{I_j} |x - y|\,dx\,dy\right)\int_{I_j} |u'|^2\,ds = \frac{h_j^2}{6}\int_{I_j} |u'|^2\,ds,
   $$
   since $|u(x) - u(y)|^2 \le |x - y|\int_{I_j} |u'|^2$ and $\int_0^h \int_0^h |x - y|\,dx\,dy = h^3/3$.
3. Apply Cauchy–Schwarz to $\sqrt{h_j}\,c_j = \int_{I_j} r \cdot (u(r)/r)\,dr$.
4. With $y = \mathbf{G}_L^{-1} c$, $\gamma_{\mathrm{eff}} \mathcal{T}_L[u] - c^* \mathbf{M} c \ge c^*(\gamma_{\mathrm{eff}}\mathbf{G}_L^{-1} - \mathbf{M})c = y^*(\gamma_{\mathrm{eff}}\mathbf{G}_L - \mathbf{G}_L \mathbf{M} \mathbf{G}_L) y \ge 0$. $\square$

The exact entries of $\mathbf{G}_L$ (for $I_j = [a_0, a_1]$, $I_k = [b_0, b_1]$, $j < k$, before dividing off-diagonals by $\sqrt{h_j h_k}$) are:
- $L = 0$: $(\mathbf{G}_0)_{jj} = h_j(a_0 + h_j/3)$; off-diagonal integral $\frac{1}{2}(a_1^2 - a_0^2) h_k$.
- $L = 1$: $(\mathbf{G}_1)_{jj} = \frac{2}{9h_j}\bigl(\frac{a_1^3 - a_0^3}{3} - a_0^3 \ln\frac{a_1}{a_0}\bigr)$ (and $\frac{2}{27}a_1^2$ when $a_0 = 0$); off-diagonal integral $\frac{1}{9}(a_1^3 - a_0^3)\ln\frac{b_1}{b_0}$.
- $L = 2$: $(\mathbf{G}_2)_{jj} = \frac{1}{10 h_j}\bigl(\frac{a_1^3 - a_0^3}{3} - \frac{a_0^3 h_j}{a_1}\bigr)$ (and $\frac{1}{30}a_1^2$ when $a_0 = 0$); off-diagonal integral $\frac{1}{20}(a_1^4 - a_0^4)\frac{h_k}{b_0 b_1}$.

**A posteriori SPD certification (`certify_spd_cholesky`).** Given an interval matrix $\mathbf{A}$ enclosing a real symmetric matrix $\mathbf{S}$, for each $i \le j$ let $M_{ij} = M_{ji}$ and $R_{ij} = R_{ji} \ge 0$ be the exact midpoint and radius of $A_{ij} \cup A_{ji}$, and form the exact real symmetric matrix $\mathbf{B}$ with $B_{ij} = M_{ij}$ ($i \ne j$) and $B_{ii} \le M_{ii} - \sum_{j=0}^{m-1} R_{ij}$. Since $|S_{ij} - M_{ij}| \le R_{ij}$, for any $x \in \mathbb{R}^m$, $x^T(\mathbf{S} - \mathbf{M})x \ge -\sum_{i,j} R_{ij}\frac{x_i^2 + x_j^2}{2} = -\sum_i (\sum_j R_{ij}) x_i^2$, so $\mathbf{S} \succeq \mathbf{B}$. Next, construct an exact lower-triangular matrix $\mathbf{L}$ approximating the Cholesky factor of $\mathbf{B} - 2^{-60}\mathbf{I}$ using midpoint-only arithmetic at 256-bit precision (this step is purely heuristic). Finally, in rigorous Arb ball arithmetic, compute an enclosure of the real symmetric matrix $\mathbf{E} := \mathbf{B} - \mathbf{L}\mathbf{L}^T$ and verify $E_{ii} > \sum_{j \ne i} |E_{ij}|$ for every $i$. By Gershgorin's theorem, $\mathbf{E} \succ 0$; since $\mathbf{L}\mathbf{L}^T \succeq 0$, we conclude $\mathbf{S} \succeq \mathbf{B} = \mathbf{L}\mathbf{L}^T + \mathbf{E} \succ 0$ (and since $\mathbf{S}$ is real symmetric, $y^*\mathbf{S}y = (\operatorname{Re} y)^T \mathbf{S}(\operatorname{Re} y) + (\operatorname{Im} y)^T \mathbf{S}(\operatorname{Im} y) > 0$ for all $y \in \mathbb{C}^m \setminus \{0\}$).

### 7.2. Error bounds and certification of $t = 0$, $L = 0$

Let $0 = r_0 < \dots < r_{m_k} = R_K < \dots < r_m = R_V$ with $R_K = 18$, $R_V = 400$, $m_k = 84$, $m = 92$, and $r_1 = \frac{1}{64}$ (exact partition in `verify.py`, Part 2b).
- *Kernel on $[0, R_K]^2$:* Using monotonicity of $S$, unimodality of $u_0(r) = 2r e^{-r}$ (increasing on $[0, 1]$, decreasing on $[1, \infty)$), and monotonicity of $R_0$, we enclose $K^{(0)}_0(a, b) \in [\bar K_{jk} - \rho_{jk}, \bar K_{jk} + \rho_{jk}]$ on $I_j \times I_k$ (symmetric in $j, k$). By $|u(a)||u(b)| \le \frac{1}{2}(|u(a)|^2 + |u(b)|^2)$,
  $$
  \left|\iint_{[0, R_K]^2} \bigl(K^{(0)}_0(a, b) - \bar K(a, b)\bigr)\overline{u(a)}u(b)\,da\,db\right| \le \sum_{j=0}^{m_k-1} \Delta V_j \int_{I_j} |u|^2\,dr, \qquad \Delta V_j := \sum_{k=0}^{m_k-1} \rho_{jk} h_k.
  $$
- *Potential:* On $I_0 = [0, r_1]$, $|u(r)|^2 = |\int_0^r u'|^2 \le r \int_{I_0} |u'|^2$, so $\int_{I_0} V_0 |u|^2 \le \int_{I_0} |u|^2 r^{-1}\,dr \le r_1 \int_{I_0} |u'|^2$; set $\bar V_0 = \Delta V_0$. On $I_j$ ($1 \le j < m_k$), set $\bar V_j \ge V_0(r_j) + \Delta V_j$ (since $V_0$ is nonincreasing). On $I_j$ ($m_k \le j < m$), set $\bar V_j \ge r_j^{-3}$. By Lemma 4(2) and disjointness of $I_j$, the potential plus kernel-error integral on $[0, R_V]$ is at most $\sum_{j=0}^{m-1} \bar V_j |c_j|^2 + \varepsilon_V \mathcal{T}_0[u]$, where $\varepsilon_V = \max\bigl(r_1 + \bar V_0 h_0^2/6,\, \max_{1 \le j < m} \bar V_j h_j^2/6\bigr)$.
- *Tails:* On $[R_V, \infty)$, $V_0(r) \le r^{-3} \le R_V^{-1} r^{-2}$, giving $\varepsilon_{V, \mathrm{tail}} = 4/R_V$ by 1D Hardy. On $(0, \infty)^2 \setminus [0, R_K]^2$, using $|K^{(0)}_0(a, b)| \le \frac{4}{9} u_0(a) u_0(b)(a + b)$, symmetry (factor $2$ over $a \ge R_K, b \ge 0$), and $\int_{\ell}^\infty |u(r)| r^p u_0(r)\,dr \le 2 \mathcal{T}_0[u]^{1/2} \nu_p(\ell)$ with $\nu_p(\ell) := \bigl(4\int_\ell^\infty r^{2p+4} e^{-2r}\,dr\bigr)^{1/2}$, we get $\varepsilon_{K, \mathrm{tail}} = \frac{32}{9}\bigl(\nu_1(R_K)\nu_0(0) + \nu_0(R_K)\nu_1(0)\bigr)$.
- *Orthogonality $u \perp u_0$:* Let $\bar u_{0, j} = h_j^{-1}\int_{I_j} u_0$ ($j < m_k$) and $(u_{0, c})_j = \sqrt{h_j}\,\bar u_{0, j}$. Since $\int_{I_j}(u_0 - \bar u_{0, j}) = 0$, if $|u_0 - \bar u_{0, j}| \le \delta_j$ on $I_j$, then $|\int_{I_j} (u_0 - \bar u_{0, j}) u| = |\int_{I_j} (u_0 - \bar u_{0, j}) \tilde u| \le \delta_j \sqrt{h_j^3/6}\,\|u'\|_{L^2(I_j)}$. By Cauchy–Schwarz over $j$ and 1D Hardy on $[R_K, \infty)$, $|u_{0, c}^T c| = |\langle u_0 - \bar u_0, u \rangle| \le \varepsilon_{u_0} \mathcal{T}_0[u]^{1/2}$ with $\varepsilon_{u_0} = \bigl(\sum_{j < m_k} \delta_j^2 h_j^3 / 6\bigr)^{1/2} + 2\nu_0(R_K)$. Hence, for $\lambda = 4$, $0 \ge \lambda |u_{0, c}^T c|^2 - \lambda \varepsilon_{u_0}^2 \mathcal{T}_0[u]$.

Setting $\gamma_{\mathrm{eff}} = \frac{1}{2} - (\varepsilon_V + \varepsilon_{V, \mathrm{tail}} + \varepsilon_{K, \mathrm{tail}} + \lambda \varepsilon_{u_0}^2)$ and $\mathbf{M}_\varepsilon = \operatorname{diag}(\bar V) + \varepsilon (\sqrt{h_j h_k}\bar K_{jk}) - \lambda u_{0, c} u_{0, c}^T$ (padded by zeros for $j, k \ge m_k$), `verify.py` (Part 2b) certifies $\mathbf{G}_0 \succ 0$ and $\gamma_{\mathrm{eff}} \mathbf{G}_0 - \mathbf{G}_0 \mathbf{M}_\varepsilon \mathbf{G}_0 \succ 0$ for both $\varepsilon = \pm 1$.

### 7.3. Cell-average discretization and certification of $t = 1/2$

By Propositions 3 and 4, continuity on $H^1(\mathbb{R}^3)$ (since $I_2 \in L^\infty$, $K_{\mathrm{tot}} \in L^2(\mathbb{R}^6)$, and $p, w, k_h \in L^2(\mathbb{R}^3)$), density of $C_c^\infty(\mathbb{R}^3 \setminus \{0\})$ (and of its intersection with $\{h_0\}^\perp$), and spherical-harmonic decoupling (noting that $p, w, k_h, h_0$ are all radial, so the rank-one/two terms act solely on $u_{00}$), it suffices to prove for all $u \in C_c^\infty(0, \infty)$:
- For $L \ge 1$ and $\varepsilon \in \{+1, -1\}$: $\frac{3}{8}\mathcal{T}_L[u] - \int_0^\infty I_2 |u|^2 + \varepsilon \langle u, K_{\mathrm{tot}, L} u \rangle \ge 0$.
- For $L = 0$, $\varepsilon = +1$: $\frac{3}{8}\mathcal{T}_0[u] - \int_0^\infty I_2 |u|^2 + \langle u, K_{\mathrm{tot}, 0} u \rangle + \frac{3}{10}|\langle \sqrt{2}\,p_u, u \rangle|^2 \ge 0$.
- For $L = 0$, $\varepsilon = -1$, $\langle u_h, u \rangle = 0$: $\frac{3}{8}\mathcal{T}_0[u] - \int_0^\infty I_2 |u|^2 - \langle u, K_{\mathrm{tot}, 0} u \rangle - \mathcal{R}(\frac{1}{8}; \langle w_u, u \rangle, \langle k_{h, u}, u \rangle) \ge 0$.

*High angular momenta ($L \ge 3$, both $\varepsilon = \pm 1$).* Writing $v(r) = u(r)/r$, using $|K_{\mathrm{tot}, L}| \le K_{\mathrm{tot}, \mathrm{abs}}$, symmetry of $K_{\mathrm{tot}, \mathrm{abs}}$, and $|v(a)||v(b)| \le \frac{1}{2}(|v(a)|^2 + |v(b)|^2)$,
$$
\int_0^\infty I_2 |u|^2 + |\langle u, K_{\mathrm{tot}, L} u \rangle| \le \int_0^\infty |v(a)|^2 \left(a^2 I_2(a) + a \int_0^\infty K_{\mathrm{tot}, \mathrm{abs}}(a, b)\, b\,db\right) da.
$$
Using the cell upper bounds on $I_2$ and $K_{\mathrm{tot}, \mathrm{abs}}$ on $[0, R_K]$ ($R_K = 28$), (6.6) for $b \ge R_K$ and for $a \ge R_K$ (noting $\frac{d}{da}[a(3a+6)e^{-2a/3}] = (-2a^2 + 2a + 6)e^{-2a/3} < 0$ for $a \ge 3$), and (6.3) for $a \ge R_K$, `verify.py` (Part 3d) certifies that the supremum over $a > 0$ is at most $2.49660$ (certified upper bound `[2.49659 +/- 1.37e-6]`), which is strictly less than $\frac{3}{8}(3 + \frac{1}{2})^2 = \frac{147}{32} = 4.59375$ (the $L = 2$ threshold is $\frac{75}{32} = 2.34375$, so $L = 2$ is handled directly via $\mathbf{G}_2$ below).

*Cell-average kernel bound (for $L \in \{0, 1, 2\}$).* On $[0, R_K]^2$, let $K = K_{\mathrm{tot}, L}$ (real symmetric) and let $K^{\mathrm{avg}}_{jk} := (h_j h_k)^{-1}\iint_{I_j \times I_k} K(a, b)\,da\,db$. Suppose we have certified symmetric bounds $|K^{\mathrm{avg}}_{jk} - \bar K_{jk}| \le \delta_{jk}$ and, for some constant $K^0_{jk}$, $|K(a, b) - K^0_{jk}| \le \rho_{jk}$ for all $(a, b) \in I_j \times I_k$. Writing $u = \bar u + \tilde u$ and using $\int_{I_j} \tilde u = 0$,
$$
\iint_{[0, R_K]^2} K(a, b)\overline{u(a)}u(b)\,da\,db
= \sum_{j, k} K^{\mathrm{avg}}_{jk}\sqrt{h_j h_k}\,\overline{c_j} c_k
+ 2\operatorname{Re}\sum_{j, k} \iint_{I_j \times I_k} (K - K^0_{jk})\overline{\bar u(a)}\tilde u(b)\,da\,db
+ \sum_{j, k} \iint_{I_j \times I_k} (K - K^0_{jk})\overline{\tilde u(a)}\tilde u(b)\,da\,db.
$$
- For the cell-average error, $\sqrt{h_j h_k}|c_j||c_k| \le \frac{1}{2}(h_k |c_j|^2 + h_j |c_k|^2)$ gives $|\sum_{j,k}(K^{\mathrm{avg}}_{jk} - \bar K_{jk})\sqrt{h_j h_k}\overline{c_j}c_k| \le \sum_j \Delta V^{\mathrm{avg}}_j |c_j|^2$ with $\Delta V^{\mathrm{avg}}_j := \sum_k \delta_{jk} h_k$.
- For the cross and $\tilde u$–$\tilde u$ terms, by Cauchy–Schwarz on $I_j \times I_k$, Lemma 4(2)–(3), Cauchy–Schwarz over $(j, k)$, and 1D Hardy ($\|u/r\|_2^2 \le C_L \mathcal{T}_L[u]$, $\|u'\|_2^2 \le \mathcal{T}_L[u]$), their sum has modulus at most $\varepsilon_{\mathrm{osc}, L}\mathcal{T}_L[u]$, where (with $\sigma_j := \int_{I_j} r^2\,dr = \frac{1}{3}(r_{j+1}^3 - r_j^3)$)
  $$
  \varepsilon_{\mathrm{osc}, L} := 2\sqrt{C_L}\left(\frac{1}{6}\sum_{j, k} \rho_{jk}^2 \sigma_j h_k^3\right)^{1/2} + \left(\frac{1}{36}\sum_{j, k} \rho_{jk}^2 h_j^3 h_k^3\right)^{1/2}.
  $$

*Enclosing $K_{\mathrm{tot}, L}$ and $K_{Ug, 0}$ via (6.4)–(6.5).* We use a graded partition of $[0, R_V]$ with $R_K = 28$, $R_V = 1200$, $m_k = 117$, and $m = 133$, and a fixed 290-slice partition of $s \in [\frac{1}{32}, 30]$ (step $\frac{1}{64}$ on $[\frac{1}{32}, 1]$, $\frac{1}{32}$ on $[1, 3]$, $\frac{1}{16}$ on $[3, 6]$, $\frac{1}{8}$ on $[6, 14]$, $\frac{1}{4}$ on $[14, 24]$, and $\frac{1}{2}$ on $[24, 30]$; whenever $a_0, b_0 \ge \frac{1}{32}$, $\min s_{\mathrm{lo}} \ge \frac{4}{3}\cdot\frac{1}{32} = \frac{1}{24} > \frac{1}{32}$). On each $s$-slice $[s_p, s_q]$, the moments $w_k := \int_{s_p}^{s_q} s^k e^{-s}\,ds$ are evaluated in closed form for $k \in \{0, 1, 2\}$, and for $k \in \{-1, -2, -3\}$ by the Hermite–Hadamard inequality (midpoint $\le$ integral $\le$ trapezoid, on 32 substeps, or 8 on clipped endpoint slices), since $f_m(s) = e^{-s} s^{-m}$ ($m \in \{1, 2, 3\}$) is strictly convex on $(0, \infty)$: $f_m''(s) = e^{-s} s^{-m}(1 + \frac{2m}{s} + \frac{m(m+1)}{s^2}) > 0$.

For $K_{\mathrm{tot}, L}$ on $I_j \times I_k$ ($j \ge k$), if $k = 0$ or $\min s_{\mathrm{lo}} \ge 18$, we use (6.6). Otherwise we integrate up to $s_{\mathrm{cut}} = \min(\max s_{\mathrm{hi}}, \min s_{\mathrm{lo}} + 9)$ (bounding $[s_{\mathrm{cut}}, \max s_{\mathrm{hi}}]$ via $|g(s)| \le \frac{7}{3} + \frac{5}{12}s + \frac{P_{\mathrm{hi}}}{3 s_{\mathrm{cut}}}$ and $|P_L| \le 1$). On each slice $[s_p, s_q]$, for every $(a, b) \in I_j \times I_k$ and $s \in [s_p, s_q] \cap [s_{\mathrm{lo}}(a, b), s_{\mathrm{hi}}(a, b)]$, we have $s^2 \ge |D| \in [D_{\mathrm{lo}}, D_{\mathrm{hi}}]$, and since $s \mapsto s^2 + D^2/s^2$ is increasing on $[\sqrt{|D|}, \infty)$:
$$
q(s) \ge \begin{cases} s_p^2 + D_{\mathrm{lo}}^2/s_p^2 & \text{if } s_p^2 \ge D_{\mathrm{lo}}, \\ 2 D_{\mathrm{lo}} & \text{otherwise,} \end{cases}
\qquad
q(s) \le \begin{cases} s_q^2 + D_{\mathrm{hi}}^2/s_q^2 & \text{if } s_q^2 \ge D_{\mathrm{hi}}, \\ 2 s_q^2 & \text{otherwise} \end{cases}
$$
(the second case uses $|D| \le s^2 \le s_q^2$). This yields pointwise bounds $r_{12} \in [\underline{r}, \overline{r}]$ (clamped above by $s_q$), $g \in [g_{\mathrm{lo}}, g_{\mathrm{hi}}]$, $\mu \in [\mu_{\mathrm{lo}}, \mu_{\mathrm{hi}}] \subseteq [-1, 1]$, and $P_2(\mu) = \frac{3\mu^2 - 1}{2}$. To obtain $O(h^2 + \Delta s^2)$ cell-average enclosures on a *full* slice ($s_p \ge \max s_{\mathrm{lo}}$ and $s_q \le \min s_{\mathrm{hi}}$), we use two elementary inequalities valid on any probability space:
1. *Jensen and secant for $\sqrt{X}$:* if $X \ge 0$ and $\sqrt{X} \in [\underline{r}, \overline{r}]$, then $\mathbb{E}[\sqrt{X}] \le \sqrt{\mathbb{E}[X]}$, and since $(\sqrt{X} - \underline{r})(\overline{r} - \sqrt{X}) \ge 0$, $\mathbb{E}[\sqrt{X}] \ge \frac{\underline{r}\,\overline{r} + \mathbb{E}[X]}{\underline{r} + \overline{r}}$ (whenever $\underline{r} + \overline{r} > 0$).
2. *Popoviciu covariance bound:* if $Y \in [y_-, y_+]$ and $Z \in [z_-, z_+]$, then with $y_0 = \frac{1}{2}(y_- + y_+)$, $\operatorname{Var}(Y) = \mathbb{E}[(Y - y_0)^2] - (\mathbb{E}[Y] - y_0)^2 \le \frac{1}{4}(y_+ - y_-)^2$, and similarly for $Z$, so by Cauchy–Schwarz $|\mathbb{E}[YZ] - \mathbb{E}[Y]\mathbb{E}[Z]| \le \frac{1}{4}(y_+ - y_-)(z_+ - z_-)$.

Specifically, on a full slice $[s_p, s_q]$:
- For $K^{\mathrm{avg}}_{0, jk}$, apply (1) to $X = P - \frac{1}{8}(s^2 + D^2/s^2)$ under $d\nu_1 = \frac{da}{h_j}\frac{db}{h_k}\frac{e^{-s} s^{-1}\,ds}{w_{-1}}$, where $\mathbb{E}_{\nu_1}[X] = \mathbb{E}[P] - \frac{1}{8}(w_1 + \mathbb{E}[D^2] w_{-3})/w_{-1}$ and $\mathbb{E}[D^2] = \frac{16}{9}(\mathbb{E}[a^4] - 2\mathbb{E}[a^2]\mathbb{E}[b^2] + \mathbb{E}[b^4])$. This encloses $\mathcal{G} := \int_{s_p}^{s_q} e^{-s}\mathbb{E}_{a,b}[g]\,ds = \frac{4}{3}w_0 - \frac{5}{12}w_1 + w_{-1}(\frac{1}{3}\mathbb{E}[P] - \mathbb{E}_{\nu_1}[r_{12}])$.
- For $K^{\mathrm{avg}}_{1, jk}$, apply (2) to $(g, \mu)$ under $d\nu_0 = \frac{da}{h_j}\frac{db}{h_k}\frac{e^{-s}\,ds}{w_0}$: we have $w_0 \mathbb{E}_{\nu_0}[g] = \mathcal{G}$, and
  $$
  \mathbb{E}_{\nu_0}[\mu] = \frac{\frac{9}{2}w_2 \mathbb{E}[a^{-1}b^{-1}] + 8 w_{-2}\mathbb{E}[a^3 b^{-1} - 2ab + a^{-1}b^3]}{32 w_0} - \frac{5}{8}\mathbb{E}[a b^{-1} + a^{-1} b],
  $$
  computed from exact uniform moments $\mathbb{E}[a^{-1}] = h_j^{-1}\ln(a_1/a_0)$ and $\mathbb{E}[a^p]$ ($p = 1, 3$); hence $\bigl|\int_{s_p}^{s_q} e^{-s}\mathbb{E}_{a,b}[g\mu]\,ds - \mathcal{G}\,\mathbb{E}_{\nu_0}[\mu]\bigr| \le \frac{1}{4}w_0(g_{\mathrm{hi}} - g_{\mathrm{lo}})(\mu_{\mathrm{hi}} - \mu_{\mathrm{lo}})$.
- For $K^{\mathrm{avg}}_{2, jk}$, the pointwise product bound on $g P_2(\mu)$ already suffices.
- For $K_{Ug, 0}$ on $I_j \times J_k$ ($J_k = [b_0, b_1]$ from the 128-cell partition of $[0, 6]$ with step $\frac{1}{32}$ on $[0, 3]$, $\frac{1}{16}$ on $[3, 4]$, and $\frac{1}{8}$ on $[4, 6]$), we apply (6.7) when $j = 0$, $k = 0$, $a_0 \ge 12$, or $\min s_{\mathrm{lo}} \ge 16$. Otherwise we further split $I_j \times J_k$ into equal sub-cells of size $\frac{1}{64} \times \frac{1}{64}$ when $a_1, b_1 \le 2$, and into sub-cells of size $\frac{1}{32} \times \frac{1}{32}$ when $a_1, b_1 \le 3$ otherwise (leaving $I_j \times J_k$ unsplit elsewhere). On each resulting rectangle $I \times J$ (of $a$-length $h_I$ and weight $U_J := \int_J u_h(b)\,db$), with $s_{\mathrm{cut}} = \min(\max s_{\mathrm{hi}}, \min s_{\mathrm{lo}} + 10)$ (bounding the $[s_{\mathrm{cut}}, \max s_{\mathrm{hi}}]$ tail by $\frac{16}{3}\int_{s_{\mathrm{cut}}}^\infty s e^{-s}\,ds = \frac{16}{3}(s_{\mathrm{cut}} + 1)e^{-s_{\mathrm{cut}}}$), we enclose the $(da/h_I)(u_h(b)\,db / U_J)$-weighted average and the pointwise range. Using the exact antiderivatives $\int b^3 e^{-b^2/2}\,db = -(b^2 + 2)e^{-b^2/2}$ and $\int b^5 e^{-b^2/2}\,db = -(b^4 + 4b^2 + 8)e^{-b^2/2}$, we compute $\mathbb{E}_h[b^2]$ and $\mathbb{E}_h[b^4]$, and under $d\nu_h = \frac{da}{h_I}\frac{u_h(b)\,db}{U_J}\frac{e^{-s}\,ds}{w_0}$ we apply (1) to $X$ (with $\mathbb{E}_{\nu_h}[X] = \mathbb{E}_h[P] - \frac{1}{8}(w_2 + \mathbb{E}_h[D^2]w_{-2})/w_0$) and (2) to $(\frac{1 - D/s^2}{2}, r_{12})$ (with $\mathbb{E}_{\nu_h}[\frac{1 - D/s^2}{2}] = \frac{1}{2}(1 - \mathbb{E}_h[D]w_{-2}/w_0)$), while $\int_{s_p}^{s_q} e^{-s}\mathbb{E}_h[\frac{s - D^2/s^3}{4}]\,ds = \frac{1}{4}(w_1 - \mathbb{E}_h[D^2]w_{-3})$. Summing $U_J$ times the sub-cell bounds over the $b$-subintervals of $J_k$, then averaging over the $n_a$ equal $a$-subintervals of $I_j$ (and taking the minimum/maximum over them for the pointwise bound), encloses $h_j^{-1}\int_{I_j}\int_{J_k} K_{Ug, 0}(a, b) u_h(b)\,db\,da$ and $\int_{J_k} K_{Ug, 0}(a, b) u_h(b)\,db$ for $a \in I_j$.

On a *partial* slice, we subdivide $[s_p, s_q]$ into $n_{\mathrm{part}}$ equal sub-slices $[t_p, t_q]$ ($4$ if $\min s_{\mathrm{lo}} < 8$, else $1$, for $K_{\mathrm{tot}}$; $8$ if $\min s_{\mathrm{lo}} < 6$, else $2$, for $K_{Ug, 0}$). For $s \in [t_p, t_q]$, the active set $A(s) = \{(a, b) \in I \times J : |a - b| \le s/2,\; s/2 \le a + b \le 3s/2\}$ satisfies $A_{\mathrm{lo}} \le |A(s)| \le A_{\mathrm{hi}}$, where $A_{\mathrm{lo}}$ uses $(|a-b| \le t_p/2,\; t_q/2 \le a+b \le 3t_p/2)$ and $A_{\mathrm{hi}}$ uses $(|a-b| \le t_q/2,\; t_p/2 \le a+b \le 3t_q/2)$; both areas are computed in exact scaled integer arithmetic (multiplying the rational endpoints by $4$ times the least common multiple of their denominators so that all twelve pairwise intersections of the six bounding lines are exact integers) by integrating the piecewise-linear vertical slice length between those intersections. For $K_{\mathrm{tot}}$ ($I \times J = I_j \times I_k$), the active fraction is $|A(s)|/(h_j h_k) \in [A_{\mathrm{lo}}/(h_j h_k), A_{\mathrm{hi}}/(h_j h_k)]$; for $K_{Ug, 0}$, with $u_h \in [u_{h,\mathrm{lo}}, u_{h,\mathrm{hi}}]$ on $J$, the weighted active fraction $(h_I U_J)^{-1}\iint_{A(s)} u_h(b)\,da\,db$ lies in $[u_{h,\mathrm{lo}} A_{\mathrm{lo}}/(h_I U_J),\, \min(1, u_{h,\mathrm{hi}} A_{\mathrm{hi}}/(h_I U_J))]$ (and equals $1$ whenever $A_{\mathrm{lo}} = |I \times J|$, since the closed inner set then equals $I \times J$). (The exact extrema of $s_{\mathrm{lo}}$ on $[a_0, a_1] \times [b_0, b_1]$ follow because on $\{a \ge b\}$, $s_{\mathrm{lo}}$ is increasing in $a$, and for fixed $a$, $b \mapsto \max(2(a-b), \frac{2}{3}(a+b))$ is minimized at $b = a/2$; by convexity the maximum is attained at a corner.)

*Potential and kernel tails at $t = 1/2$:* On $[0, R_V]$, $\int_0^{R_V} I_2 |u|^2 \le \sum_j \bar I_{2, j} |c_j|^2 + \varepsilon_V \mathcal{T}_L[u]$ with $\varepsilon_V = \max_j \bar I_{2, j} h_j^2 / 6$. On $[R_V, \infty)$, (6.3) and 1D Hardy give $C_L \bigl(R_V^{-1} + \frac{15}{2}R_V^{-3} + 256 R_V^4 e^{-2R_V}\bigr)\mathcal{T}_L[u]$. On $(0, \infty)^2 \setminus [0, R_K]^2$, (6.6), symmetry, and 1D Hardy give $C_L K_{\mathrm{tail}} \mathcal{T}_L[u]$ with
$$
K_{\mathrm{tail}} := \frac{256}{27}\left(\int_{R_K}^\infty (9a^4 + 36a^3 + 36a^2)e^{-4a/3}\,da\right)^{1/2}\left(\int_0^\infty b^4 e^{-4b/3}\,db\right)^{1/2}.
$$

*Rank-one penalty in ${}^1S^e$ ($L = 0, \varepsilon = +1$):* Let $q = \sqrt{2}\,p_u$ and let $\bar q$ be its exact cell-average step function on $[0, R_K]$ ($q_{c, j} = \sqrt{h_j}\,\bar q_j$). As in Section 7.2 (using $0 < p_u(r) < \frac{128}{3375}\cdot 75 r e^{-r}$ on $[R_K, \infty)$), $|\langle q - \bar q, u \rangle| \le \varepsilon_q \mathcal{T}_0[u]^{1/2}$. By Young's inequality with $\tau = \frac{1}{5}$, $|\langle \bar q, u \rangle|^2 \le (1 + \tau)|\langle q, u \rangle|^2 + (1 + \tau^{-1})|\langle q - \bar q, u \rangle|^2$, so
$$
\frac{3}{10}|\langle q, u \rangle|^2 \ge \frac{1}{4}|q_c^T c|^2 - \frac{3}{2}\varepsilon_q^2 \mathcal{T}_0[u].
$$

*Rank-two Sherman–Morrison term and constraint in ${}^3S^e$ ($L = 0, \varepsilon = -1, u \perp u_h$):* With $M = \frac{5}{2}$ and $\overline{s} = \frac{1}{8}$, we have $1 - M\overline{s} = \frac{11}{16}$, $\frac{1}{M(1 - M\overline{s})} = \frac{32}{55}$, and $\frac{1}{M} = \frac{2}{5}$.
- Exact cell averages of $u_h$ and $k_{h, u}$ on $[0, R_K]$ give $|u_{h, c}^T c| \le \varepsilon_{u_h}\mathcal{T}_0[u]^{1/2}$ and $|\beta - \bar\beta| \le \varepsilon_k \mathcal{T}_0[u]^{1/2}$ ($\bar\beta = k_{h, c}^T c$), using $e^{-r^2/2} \le e^{-2r}$ and $|3 - r^2| \le r^2$ for $r \ge R_K = 28$. We add the penalty $\lambda |u_{h, c}^T c|^2 - \lambda \varepsilon_{u_h}^2 \mathcal{T}_0[u] \le 0$ with $\lambda = 20$.
- For $w_u$, we enclose both the cell average $w^{\mathrm{avg}}_j \in [\bar w_j - \delta_{w, j}, \bar w_j + \delta_{w, j}]$ and the pointwise value $w_u(a) \in [w^0_j - \rho_{w, j}, w^0_j + \rho_{w, j}]$ on each $I_j$ ($j < m_k$), using the $K_{Ug, 0}$ enclosures on $[0, 6]$ above and the first consequence of (6.7) for $b \ge 6$ (where $e^{-b^2/2} \le e^{-3b}$). With $\bar\alpha = w_c^T c$ ($w_{c, j} = \sqrt{h_j}\,\bar w_j$) and $d_j = \sqrt{h_j}(w^{\mathrm{avg}}_j - \bar w_j)$, $|d_j| \le \tilde d_j := \sqrt{h_j}\,\delta_{w, j}$, since $\mathbf{G}_0$ is entrywise nonnegative, Lemma 4(1) gives $|d^T c| \le (d^T \mathbf{G}_0 d)^{1/2}\mathcal{T}_0[u]^{1/2} \le (\tilde d^T \mathbf{G}_0 \tilde d)^{1/2}\mathcal{T}_0[u]^{1/2}$. Adding the oscillation bound $\bigl(\sum_j \rho_{w, j}^2 h_j^3 / 6\bigr)^{1/2}$ (from $\int_{I_j} w_u u = \sqrt{h_j}\,w^{\mathrm{avg}}_j c_j + \int_{I_j} (w_u - w^0_j)\tilde u$, as $\int_{I_j} \tilde u = 0$) and the tail on $[R_K, \infty)$ (using $|I_1| \le 1$, the second consequence of (6.7), $\int_0^\infty b^2 e^{-b^2/2}\,db = \sqrt{\pi/2}$, and $\int_0^\infty b^3 e^{-b^2/2}\,db = 2$) yields $|\alpha - \bar\alpha| \le \varepsilon_w \mathcal{T}_0[u]^{1/2}$.
- Writing $\mathcal{R}(\overline{s}; \alpha, \beta) = \frac{32}{55}|z|^2 - \frac{2}{5}|\beta|^2$ with $z = M\alpha + \beta$, $\bar z = M\bar\alpha + \bar\beta = z_c^T c$ ($z_c = M w_c + k_{h, c}$), set $N_k := (k_{h, c}^T \mathbf{G}_0 k_{h, c})^{1/2}$ and $\varepsilon_z := M\varepsilon_w + \varepsilon_k$, so $|z - \bar z| \le \varepsilon_z \mathcal{T}_0[u]^{1/2}$. Applying Young's inequality with $\tau = \frac{1}{12}$ gives $|z|^2 \le (1 + \tau)|\bar z|^2 + (1 + \tau^{-1})|z - \bar z|^2 = \frac{13}{12}|\bar z|^2 + 13|z - \bar z|^2$, while $|\bar\beta|^2 - |\beta|^2 \le 2|\bar\beta||\beta - \bar\beta|$ (trivial if $|\bar\beta| \le |\beta|$, and from $|\bar\beta| + |\beta| < 2|\bar\beta|$ otherwise). Since $\frac{32}{55}\cdot\frac{13}{12} = \frac{104}{165}$ and $\frac{32}{55}\cdot 13 = \frac{416}{55}$, Lemma 4(1) yields
  $$
  \mathcal{R}(\overline{s}; \alpha, \beta) \le \frac{104}{165}|z_c^T c|^2 - \frac{2}{5}|k_{h, c}^T c|^2 + \varepsilon_{\mathcal{R}} \mathcal{T}_0[u], \qquad \varepsilon_{\mathcal{R}} := \frac{416}{55}\varepsilon_z^2 + \frac{4}{5} N_k \varepsilon_k.
  $$

*Assembled matrices at $t = 1/2$.* Let $\mathbf{K}_L$ denote the $m \times m$ symmetric matrix with entries $\sqrt{h_j h_k}\,\bar K_{L, jk}$ for $j, k < m_k$ (and $0$ otherwise), and pad $\Delta V^{\mathrm{avg}}_L$ and $q_c, z_c, k_{h, c}, u_{h, c}$ by zeros for indices $\ge m_k$. Writing $\varepsilon_{\mathrm{base}, L} := \varepsilon_V + \varepsilon_{\mathrm{osc}, L} + C_L\bigl(R_V^{-1} + \frac{15}{2}R_V^{-3} + 256 R_V^4 e^{-2R_V} + K_{\mathrm{tail}}\bigr)$, Lemma 4(4) reduces the six remaining sectors to $\mathbf{G}_L \succ 0$ and $\gamma_{\mathrm{eff}} \mathbf{G}_L - \mathbf{G}_L \mathbf{M} \mathbf{G}_L \succ 0$ (noting the sign $-\varepsilon \mathbf{K}_L$ because $\mathcal{Q}_\varepsilon$ contains $+\varepsilon\langle f, K_{\mathrm{tot}} f\rangle$):
- $L \in \{1, 2\}$, $\varepsilon \in \{+1, -1\}$: $\gamma_{\mathrm{eff}} = \frac{3}{8} - \varepsilon_{\mathrm{base}, L}$, $\mathbf{M} = \operatorname{diag}(\bar I_2 + \Delta V^{\mathrm{avg}}_L) - \varepsilon \mathbf{K}_L$.
- $L = 0$, $\varepsilon = +1$ (${}^1S^e$): $\gamma_{\mathrm{eff}} = \frac{3}{8} - \varepsilon_{\mathrm{base}, 0} - \frac{3}{2}\varepsilon_q^2$, $\mathbf{M} = \operatorname{diag}(\bar I_2 + \Delta V^{\mathrm{avg}}_0) - \mathbf{K}_0 - \frac{1}{4} q_c q_c^T$.
- $L = 0$, $\varepsilon = -1$ (${}^3S^e$): $\gamma_{\mathrm{eff}} = \frac{3}{8} - \varepsilon_{\mathrm{base}, 0} - \varepsilon_{\mathcal{R}} - 20\varepsilon_{u_h}^2$, $\mathbf{M} = \operatorname{diag}(\bar I_2 + \Delta V^{\mathrm{avg}}_0) + \mathbf{K}_0 + \frac{104}{165} z_c z_c^T - \frac{2}{5} k_{h, c} k_{h, c}^T - 20 u_{h, c} u_{h, c}^T$.

---

## 8. Summary of Certified Numerical Checks and Consistency Tests

All numerical steps are executed by the standalone offline script `verify.py`, which imports only the Python standard library (`bisect`, `fractions.Fraction`, `json`, `sys`, `time`) and `python-flint` (`arb`, `arb_mat`, `ctx`, `fmpz_poly`). No floating-point literal, `float` conversion, external certificate file, or network access enters any certified computation (`time.monotonic` is used solely for optional `--timing` messages on stderr). Every partition is checked for exact endpoint agreement and strict monotonicity (`check_partition`), every $s$-slice loop verifies gap-free coverage of $[\min s_{\mathrm{lo}}, s_{\mathrm{cut}}]$, every final certified `arb` inequality (`require_pos`, `require_lt`) checks `is_finite()` together with strict certified comparison (and `arb_mid_rad`, `arb_floor_nn_int`, and `arb_ceil_nn_int` also check `is_finite()`), and every check raises `RuntimeError` (no bare `assert`), so execution is identical under `python3 -I -B -O verify.py`.

The table below summarizes the certified outputs from `check_output.txt` (Python 3.13.18, `python-flint` 0.9.0; Arb display intervals reproduce `check_output.txt` verbatim). For each Green's-matrix sector, `verify.py` first certifies $\mathbf{G}_L \succ 0$ and then certifies $\gamma_{\mathrm{eff}} \mathbf{G}_L - \mathbf{G}_L \mathbf{M} \mathbf{G}_L \succ 0$ via `certify_spd_cholesky` at 256-bit precision; `min_piv` reports the smallest diagonal entry of the exact candidate Cholesky factor $\mathbf{L}$ of $\mathbf{B} - 2^{-60}\mathbf{I}$, while strict positive definiteness is established by verifying $E_{ii} > \sum_{j \ne i} |E_{ij}|$ in every row of $\mathbf{E} = \mathbf{B} - \mathbf{L}\mathbf{L}^T$.

| Part | Statement / sector | Dimension / grid | Certified value (from `check_output.txt`) | Target / status |
| --- | --- | --- | --- | --- |
| 0 | Chandrasekhar bound (Prop. 1) | exact $\mathbb{Q}$ | $E(1, 1/4) = -323247/631072$ ($\mathrm{Ps}^-$: $-323247/1262144$) | $< -1/2$ ($< -1/4$), PASS |
| 1 | Lemma 1(a), $E = 1/4$ | exact $\mathbb{Q}$ + Arb | `denom=[0.41009046 +/- 2.90e-9]`, $\lVert R\rVert_2^2$: `[4.819e-8 +/- 3.12e-12]`, `z(4/3)=[1.13959 +/- 1.55e-6]` | $d_{1/4} > 2/5$, $z(4/3) > 0$, PASS |
| 1 | Lemma 1(b), $E = 19/80$ | exact $\mathbb{Q}$ + Arb | `denom=[0.052232568 +/- 3.42e-10]`, $\lVert R\rVert_2^2$: `[3.513e-7 +/- 1.88e-13]`, `z(4/3)=[1.10692 +/- 3.49e-6]` | $d_{19/80} > 0$, $z(4/3) > 0$, PASS |
| 2a | $t = 0$, all $L \ge 1$, $\varepsilon = \pm 1$ | 60 bins on $[1/2, 8]$ | `[1.0180516 +/- 5.74e-9]` | $< 9/8 = 1.125$, PASS |
| 2b | $t = 0$, ${}^1S^e$ ($L = 0, \varepsilon = +1$) | $m = 92$ ($m_k = 84$) | `gamma_eff=[0.473398 +/- 2.05e-7]/0.5`, `min_piv=[0.0068582 +/- 3.37e-8]` | SPD, PASS |
| 2b | $t = 0$, ${}^3S^e$ ($L = 0, \varepsilon = -1$) | $m = 92$ ($m_k = 84$) | `gamma_eff=[0.473398 +/- 2.05e-7]/0.5`, `min_piv=[0.0071075 +/- 2.18e-9]` | SPD, PASS |
| 3a | $d_G$ (Sec. 6.4) | $N = 5120$, $R_G = 10$ | `d_G <= [3.22543 +/- 1.69e-6]`, `tail=[0.0101 +/- 3.65e-5]` | $< 10/3$, PASS |
| 3a | $s_0$ (Sec. 6.4) | $N = 16384$, $R_q = 8$ | `s_0 <= [0.124723 +/- 1.34e-7]`, `tail=[7.09e-11 +/- 4.72e-14]` | $< 1/8$, PASS |
| 3b | $I_2, I_1$ enclosures (Sec. 6.1) | $m_k = 117$ | `max I_2_ub=[1.53915 +/- 3.52e-6]` | finite, PASS |
| 3c | $K_{\mathrm{tot}, L}$ ($L = 0, 1, 2$), $K_{Ug, 0}$ | 290 $s$-slices, $n_b = 128$ | enclosed via $s = \lvert r_1\rvert + \lvert r_2\rvert$ | finite, PASS |
| 3d | $t = 1/2$, all $L \ge 3$, $\varepsilon = \pm 1$ | $m_k = 117$, $R_K = 28$ | `max=[2.49659 +/- 1.37e-6]`, `tail=[0.036686 +/- 4.92e-7]` | $< 147/32 = 4.59375$, PASS |
| 3e | $t = 1/2$, ${}^1D^e$ ($L = 2, \varepsilon = +1$) | $m = 133$ ($m_k = 117$) | `gamma_eff=[0.366891 +/- 3.66e-8]/0.375`, `e_osc=[0.006909 +/- 4.97e-7]`, `min_piv=[0.0034555 +/- 1.42e-8]` | SPD, PASS |
| 3e | $t = 1/2$, ${}^3D^e$ ($L = 2, \varepsilon = -1$) | $m = 133$ ($m_k = 117$) | `gamma_eff=[0.366891 +/- 3.66e-8]/0.375`, `e_osc=[0.006909 +/- 4.97e-7]`, `min_piv=[0.0034555 +/- 1.85e-8]` | SPD, PASS |
| 3e | $t = 1/2$, ${}^1P^o$ ($L = 1, \varepsilon = +1$) | $m = 133$ ($m_k = 117$) | `gamma_eff=[0.363704 +/- 1.73e-7]/0.375`, `e_osc=[0.009743 +/- 2.22e-7]`, `min_piv=[0.0051272 +/- 3.10e-8]` | SPD, PASS |
| 3e | $t = 1/2$, ${}^3P^o$ ($L = 1, \varepsilon = -1$) | $m = 133$ ($m_k = 117$) | `gamma_eff=[0.363704 +/- 1.73e-7]/0.375`, `e_osc=[0.009743 +/- 2.22e-7]`, `min_piv=[0.0051273 +/- 1.45e-8]` | SPD, PASS |
| 3e | $t = 1/2$, ${}^1S^e$ ($L = 0, \varepsilon = +1$) | $m = 133$ ($m_k = 117$) | `gamma_eff=[0.348930 +/- 2.43e-7]/0.375`, `e_osc=[0.02009 +/- 2.32e-6]`, `eps_q=[0.003502 +/- 3.59e-7]`, `min_piv=[0.010687 +/- 2.73e-8]` | SPD, PASS |
| 3e | $t = 1/2$, ${}^3S^e$ ($L = 0, \varepsilon = -1$) | $m = 133$ ($m_k = 117$) | `gamma_eff=[0.335243 +/- 3.80e-7]/0.375`, `min_piv=[0.019358 +/- 3.93e-7]` | SPD, PASS |

For $t = 1/2$, ${}^3S^e$, the error-budget line in `check_output.txt` reports `eps_V=[0.001002 +/- 4.86e-8]`, `e_osc0=[0.02009 +/- 2.32e-6]`, `eps_base0=[0.02605 +/- 1.85e-6]`, `N_z=[0.5556 +/- 1.94e-5]` (printed for reference; $N_z = (z_c^T \mathbf{G}_0 z_c)^{1/2}$ does not enter $\varepsilon_{\mathcal{R}}$ under Young's inequality), `eps_w=[0.01570 +/- 2.65e-6]` (`avg=[0.01223 +/- 4.02e-6]`, `osc=[0.003365 +/- 4.42e-7]`), `N_k=[0.4589 +/- 3.74e-5]`, `eps_k=[0.002079 +/- 1.91e-7]`, `eps_uh=[0.0009435 +/- 2.72e-8]`, and `eps_R=[0.01369 +/- 3.03e-6]`.

**Consistency and negative checks.** `verify.py` also verifies three expected failures (plus the exact $1s^2$ benchmark $\langle H_0 \rangle = -3/8$, exact agreement of the closed-form and perimetric repulsion formulas, $\|u_0\|_2^2 = 1$, and symmetry of $L_{1/4}$ on the 6-term basis):
1. *Large mass ratio (Part 0):* At $\sigma = 3$ ($t = 3/4$), the general-$t$ analogue of (5.2) has coefficient $\frac{1}{2(1+t)} = \frac{2}{7}$ in front of $-\Delta$, and the operator $-\frac{2}{7}\Delta - \frac{1}{|r|} + \frac{1}{4}$ fails to be nonnegative on $\{e_0\}^\perp$: an explicit radial combination of $r e^{-2r}$ and $r e^{-4r/5}$ orthogonal to $u_0$ has exact negative Rayleigh quotient `[-0.00458676 +/- 2.17e-9] < 0` (and hence also for every $\sigma > 3$, including $\mathrm{H}_2^+$ at $\sigma \approx 1836$, since $\frac{1}{2(1+t)}$ decreases with $\sigma$).
2. *Unconstrained $t = 0$, ${}^1S^e$ (Part 2c):* Dropping the orthogonality penalty $\lambda u_{0, c} u_{0, c}^T$ makes the discretized form fail to be positive semidefinite even at the full kinetic coefficient $\gamma = 1/2$: $u_{0, c}^T (\frac{1}{2}\mathbf{G}_0 - \mathbf{G}_0 \mathbf{M}_{\mathrm{unc}} \mathbf{G}_0) u_{0, c}$ lies in `[-13.910 +/- 3.34e-4]` ($< 0$), consistent with $\mathrm{H}^-$ having a bound state.
3. *Unconstrained $t = 1/2$, ${}^1S^e$ (Part 3f):* Dropping the orthogonality penalty $\frac{1}{4} q_c q_c^T$ likewise makes the discretized form fail even at $\gamma = 3/8$: $q_c^T (\frac{3}{8}\mathbf{G}_0 - \mathbf{G}_0 \mathbf{M}_{\mathrm{unc}} \mathbf{G}_0) q_c$ lies in `[-15.223 +/- 1.97e-4]` ($< 0$), consistent with $\mathrm{Ps}^-$ having a bound state.

(Note that the spectroscopic labels ${}^1S^e, {}^3S^e, {}^1P^o, {}^3P^o, {}^1D^e, {}^3D^e$ in `verify.py` refer to the $(\varepsilon, L)$ channel of the one-particle function $f$; unnatural-parity components of $\psi$ automatically satisfy $p_\psi = 0$ and are already absorbed into the strictly positive remainder $\eta$ in Propositions 2–4, since no parity or angular-momentum restriction is placed on $\psi$ or $\eta$.)

Combining Parts 1 and 2a–2b establishes $q_0[\psi] \ge 0$ on $H^1(\mathbb{R}^6) \cap \{G\}^\perp$, and combining Parts 1 and 3a–3e establishes $q_{1/2}[\psi] \ge 0$ on $H^1(\mathbb{R}^6) \cap \{G\}^\perp$. Together with Part 0 and Section 2.3, this proves (2.2) and completes the proof of Theorem 1.

---

## References

1. R. N. Hill, "Proof that the $\mathrm{H}^-$ ion has only one bound state. Details and extension to finite nuclear mass," *J. Math. Phys.* **18**(12), 2316–2330 (1977), https://doi.org/10.1063/1.523241. *(Bibliographic metadata and abstract inspected via OpenAlex record W1976175766; cited for historical context only, not used in the proof.)*
2. R. N. Hill, "Proof that the $\mathrm{H}^-$ Ion Has Only One Bound State," *Phys. Rev. Lett.* **38**(12), 643–646 (1977), https://doi.org/10.1103/physrevlett.38.643. *(Bibliographic metadata and abstract inspected via OpenAlex record W2081536918; cited for historical context only, not used in the proof.)*
3. E. A. G. Armour, J.-M. Richard, and K. Varga, "Stability of few-charge systems in quantum mechanics," *Phys. Rep.* **413**(1), 1–90 (2005), https://doi.org/10.1016/j.physrep.2005.02.003, https://arxiv.org/abs/physics/0411204. *(arXiv abstract and OpenAlex bibliographic metadata inspected; cited for historical context only, not used in the proof.)*
4. H. Liang, "Absence of binding for the helium anion," arXiv:2611.19370v2 (submitted 14 Nov 2026, revised 20 Nov 2026), https://arxiv.org/abs/2611.19370. *(LaTeX source inspected; cited for methodological inspiration only, not used in the proof.)*
