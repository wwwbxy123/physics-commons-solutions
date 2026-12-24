# Rigid charge sheets cannot exceed the Child-Langmuir current without reversing the cathode field

Solution to [PC-90495](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90495) ([issue #3728](https://github.com/OpenRSI-Foundation/physics-commons/issues/3728)).

## 1. Statement of results

Consider the one-dimensional planar vacuum diode of PC-90495, initially empty, in the dimensionless units of [ZC, §1, §3]: distance in gap widths, time in the steady Child-Langmuir transit time at peak voltage, charge per unit area in the steady Child-Langmuir gap charge $Q_{\mathrm{CL}} = 1$, and electric field in that charge unit divided by the permittivity, so that the steady Child-Langmuir current density is $1$ and the peak voltage is $U := 3/4$.

Let $0 \le s_1 < s_2 < \cdots$ be a locally finite sequence of launch times (empty, finite, or countably infinite, meaning $\{i : s_i \le T_0\}$ is finite for every $T_0 \ge 0$), and let $h_i > 0$ be arbitrary sheet charges, with no restriction on equality or ratios of sizes. Write $(z)_+ := \max(z, 0)$ and $Q(t) := \sum_{s_i \le t} h_i$ for $t \ge 0$. Let $V : [0, \infty) \to [0, 3/4]$ be Lebesgue measurable. For each sheet $i$, with $x_i(s_i) = \dot{x}_i(s_i) = 0$ and positions continued past $1$ for bookkeeping, the cathode field and acceleration are
$$
F(t) = V(t) - \sum_{s_i \le t} h_i (1 - x_i(t))_+, \qquad
\ddot{x}_i(t) = 6\Bigl(F(t) + \sum_{j > i :\, s_j \le t} h_j + \tfrac{1}{2} h_i\Bigr),
\tag{1.1}
$$
understood in the twice-integrated sense for all $t \ge s_i$:
$$
x_i(t) = \int_{s_i}^t \int_{s_i}^v 6\Bigl(F(u) + \sum_{j > i :\, s_j \le u} h_j + \tfrac{1}{2} h_i\Bigr)\, du\, dv.
\tag{1.2}
$$
A train (together with $V$ and continuous trajectories $x_i : [s_i, \infty) \to \mathbb{R}$ satisfying (1.1)–(1.2)) is *admissible* if $F(t) \ge 0$ for all $t \ge 0$, including at every launch time $t = s_i$ (where the sum in $F(s_i)$ includes sheet $i$). Define the continuous majorant
$$
G(t) := U + \sum_{s_i \le t} h_i \min(x_i(t), 1), \qquad t \ge 0.
\tag{1.3}
$$

We answer the question of PC-90495 (whether every admissible train satisfies $\limsup_{t \to \infty} Q(t)/t \le 1$) in the affirmative—rigid charge sheets cannot exceed the long-time Child-Langmuir current—proving the sharp unit long-time bound together with a strict finite-time bound whose additive offset lies strictly below the steady gap charge $1$.

**Theorem 1.1.** *Every admissible rigid-sheet train satisfies*
$$
Q(t) \le G(t) < t + 22/25 < t + 1 \qquad \text{for all } t \ge 0,
\tag{1.4}
$$
*and consequently*
$$
\limsup_{t \to \infty} \frac{Q(t)}{t} \le 1.
\tag{1.5}
$$

In particular, the rigid-sheet analogue of Theorem 1 and Corollary 1 of [K] holds for an initially empty gap (with the strictly smaller offset $22/25$ in place of $Q_{\mathrm{CL}} = 1$).

**Corollary 1.2.** *Let a rigid-sheet train be admissible. Define the charge collected at the anode by $Q_{\mathrm{col}}(t) := \sum_{s_i \le t :\, x_i(t) \ge 1} h_i$ and the external-circuit charge delivered on $[0, t]$ (from $t = 0^-$, where $F(0^-) + Q(0^-) = V(0)$) by $Q_{\mathrm{circ}}(t) := F(t) + Q(t) - V(0)$. Then:*
1. *For all $0 \le t_0 \le t$, the charge emitted during $[t_0, t]$ satisfies*
   $$
   \sum_{t_0 \le s_i \le t} h_i < (t - t_0) + 22/25 < (t - t_0) + 1.
   $$
2. *For all $t \ge 0$, $Q_{\mathrm{col}}(t) \le G(t) - \frac{3}{4} < t + 13/100 < t + 1$ and $Q_{\mathrm{circ}}(t) \le G(t) < t + 22/25 < t + 1$.*
3. *The long-time averages satisfy $\limsup_{t \to \infty} Q_{\mathrm{col}}(t)/t \le 1$, $\limsup_{t \to \infty} Q_{\mathrm{circ}}(t)/t \le 1$, and*
   $$
   \limsup_{\tau \to \infty} \sup_{t_0 \ge 0} \frac{1}{\tau} \sum_{t_0 \le s_i \le t_0 + \tau} h_i \le 1.
   $$

For completeness, we include a short self-contained proof that the constant $1$ in (1.5) is sharp (already established in [ZC, §10]).

**Proposition 1.3.** *For every $\lambda \in (0, 1)$, there exists an admissible equal-sheet train at constant voltage $V \equiv 3/4$ with $F(t) > 0$ for all $t \ge 0$ and $\lim_{t \to \infty} Q(t)/t = \lambda$.*

*Remark 1.4.* (a) The proofs of Theorem 1.1 and Corollary 1.2 use only the weak ordering $0 \le s_1 \le s_2 \le \cdots$ (not strict inequality $s_i < s_{i+1}$), so they apply verbatim to ordered simultaneous launches governed by (1.1)–(1.2) with $F(t) \ge 0$ for all $t \ge 0$. (b) The additive constant $22/25$ in (1.4) is not claimed to be optimal. A single sheet of charge $3/4$ launched at $t = 0$ at $V \equiv 3/4$ solves $\ddot{x}_1 = \frac{9}{2}\min(x_1, 1) + \frac{9}{4}$ from $x_1(0) = \dot{x}_1(0) = 0$ (explicitly $x_1(t) = \frac{1}{2}(\cosh(3t/\sqrt{2}) - 1) \ge 0$ until $x_1 = 1$, after which $\ddot{x}_1 = 27/4 > 0$, so $F(t) = \frac{3}{4}\min(x_1(t), 1) \ge 0$ for all $t \ge 0$) and has $Q(0) = 3/4$, so the optimal additive offset lies in $[3/4, 22/25]$.

### Proof overview

The proof of Theorem 1.1 works directly in physical time on a finite-horizon truncation, without reducing to greedy launches or constant voltage, and uses only Tonelli's theorem, elementary calculus, and an exact-integer certificate (`cert.json`, checked by `verify.py`). Following [T2, §2], we partition cumulative charge into cells $[a_i, b_i]$ of width $h_i$, prepend one artificial cell $[a_0, b_0] = [-h_{\mathrm{pre}}, 0]$, append artificial tail cells of width $1/50$, and shift time by $C = 41/50$.

We compare the shifted majorant $\tilde{G}(t)$ against an outer barrier $W(u) = u + E(u) - N(u)$ built from additive per-cell profiles $e_{h_i}(u - b_i) \ge 0$ (supported in $[1 - h_i, 1]$) and $n_{h_i}(u - b_i) \ge 0$ (supported in $[\sigma_0, T_{\mathrm{end}}]$, where $\sigma_0 := N_{\max}$). Two zero-overhang density envelopes $\phi, \psi \ge 0$, integrated over the pairwise disjoint intervals $(u - b_i, u - a_i)$, enforce $0 \le N(u) \le N_\phi \le N_{\max}$ and $W'(u) \le M$ almost everywhere, regardless of how unequal cells are ordered.

A single reserve $n_h$ is insufficient for large sheets because increasing $n_h$ inflates $N_{\max}$, which weakens the launch-delay saving and the linearized kernel. The main additional ingredient is a second, additive per-cell reserve $\tilde{D}(u) = \sum_{i \ge 1} \tilde{d}_i(u)$ satisfying $\tilde{G}(u) \le W(u) - \tilde{D}(u)$, which does *not* enter $W$, $E_{\max}$, $N_{\max}$, $M$, $\phi$, or $\psi$. Because $(\tilde{Q}(u) - c)_+ = \sum_{i : a_i \ge c} \mathbf{1}_{u \ge \tilde{s}_i} h_i$ is strictly additive over cells beyond the cut $c$, the exact deficit $6(\tilde{Q}(u) - c)_+(W(u) - \tilde{G}(u))$ feeds each launched cell $i$ its own reserve $\tilde{d}_i(u)$ back with weight $6 h_i$ (while an unlaunched cell at $u \ge b_i + \sigma_0$ already contributes $3 h_i^2 \ge 6 h_i d_{h_i}(u - b_i)$ since $d_h \le h/2$). On the early window $[\tilde{s}_i, b_i + \sigma_0)$, setting $\tilde{d}_i(u) = L_i^{\mathrm{pre}}(u)$ (the pre-launch saving already accumulated by sheet $i$) both enforces a self-delay fixed-point inequality $W(\tilde{s}_i) - b_i \ge L_i^{\mathrm{pre}}(\tilde{s}_i)$ at launch and provides an early feedback term up to $b_i + \sigma_0$. A sequential factorial-iteration (Volterra–Gronwall) argument closes $\tilde{G} \le W - \tilde{D}$ across the launch times in order, yielding a strict contradiction at any putative first contact $\tilde{G}(t_*) = W(t_*)$.

---

## 2. Cumulative majorant, endpoint cut, and ladder extension

Throughout Sections 2–6, fix an admissible train (allowing $0 \le s_1 \le s_2 \le \cdots$ so that Remark 1.4(a) is covered simultaneously) and fix a horizon $T_0 \ge 0$. By local finiteness, there is a unique integer $P \ge 0$ such that $\{i : s_i \le T_0\} = \{1, \dots, P\}$. On $[0, T_0]$, sheets with $i > P$ never enter $Q$, $F$, $G$, or (1.2).

Set $b_0 := 0$, and for $1 \le i \le P$ set $b_i := \sum_{r=1}^i h_r$, $a_i := b_{i-1}$, and $\mu_i := (a_i + b_i)/2 = b_i - h_i/2$. Define
$$
J_c(q, z) := \begin{cases}
2(q - c)(z - c) - (q - c)^2 & \text{if } q > c, \\
0 & \text{if } q \le c,
\end{cases}
\qquad c, q, z \in \mathbb{R}.
\tag{2.1}
$$

**Lemma 2.1.** *On $[0, T_0]$, the following hold:*
1. *For each $1 \le i \le P$, we have $h_i \in (0, 3/4]$ and $x_i(t) \ge 0$ for all $t \in [s_i, T_0]$.*
2. *$G$ is continuous on $[0, T_0]$, $G(0) = U = 3/4$, and $Q(t) \le F(t) + Q(t) \le G(t)$ for all $t \in [0, T_0]$.*
3. *For every $c \in \{b_0, b_1, \dots, b_P\} \cup [b_P, \infty)$ and every $t \in [0, T_0]$,*
   $$
   G(t) \le U + c + 3 \int_0^t (t - u) J_c(Q(u), G(u))\, du.
   \tag{2.2}
   $$

*Proof.* (1) For each $1 \le i \le P$, evaluating $F(s_i) \ge 0$ and using $V(s_i) \le U$, $(1 - x_j(s_i))_+ \ge 0$, and $x_i(s_i) = 0$ gives
$$
0 \le F(s_i) \le U - h_i (1 - x_i(s_i))_+ = U - h_i,
$$
so $0 < h_i \le U = 3/4$. On $[s_i, T_0]$, the integrand $\alpha_i(u) := 6\bigl(F(u) + \sum_{j > i : s_j \le u} h_j + \frac{1}{2} h_i\bigr)$ is Lebesgue measurable (since $V$ is measurable, each $x_j$ is continuous, and the sums are finite), satisfies $\alpha_i(u) \ge 3 h_i > 0$ (since $F(u) \ge 0$), and satisfies $\alpha_i(u) \le 6(U + b_P)$ (since $F(u) \le V(u) \le U$). Hence (1.2) implies $x_i(t) \ge 0$ for all $t \in [s_i, T_0]$, and Tonelli's theorem gives
$$
x_i(t) = \int_{s_i}^t (t - u) \alpha_i(u)\, du, \qquad t \in [s_i, T_0].
$$

(2) Using the identity $1 - (1 - x)_+ = \min(x, 1)$ for all $x \in \mathbb{R}$, we obtain
$$
F(t) + Q(t) = V(t) + \sum_{s_i \le t} h_i \bigl(1 - (1 - x_i(t))_+\bigr)
= V(t) + \sum_{s_i \le t} h_i \min(x_i(t), 1) \le G(t),
$$
since $V(t) \le U$. Because $F(t) \ge 0$, we have $Q(t) \le F(t) + Q(t) \le G(t)$. For each $1 \le i \le P$, the function $t \mapsto h_i \min(x_i(t), 1)\mathbf{1}_{t \ge s_i}$ is continuous on $[0, T_0]$ because $x_i$ is continuous on $[s_i, T_0]$ and $x_i(s_i) = 0$. Thus $G$ is a finite sum of continuous functions, and $G(0) = U$ (even if some $s_i = 0$, as $x_i(0) = 0$).

(3) For $1 \le i \le P$ and $u \in [s_i, T_0]$, since $s_1 \le \cdots \le s_P$, every $r \le i$ satisfies $s_r \le u$. Therefore $\sum_{j > i : s_j \le u} h_j + \frac{1}{2} h_i = Q(u) - b_i + \frac{1}{2} h_i = Q(u) - \mu_i$, and by (2),
$$
\alpha_i(u) = 6\bigl(F(u) + Q(u) - \mu_i\bigr) \le 6\bigl(G(u) - \mu_i\bigr).
$$
Fix $c \in \{b_0, \dots, b_P\} \cup [b_P, \infty)$ and $t \in [0, T_0]$. Every $i \in \{1, \dots, P\}$ satisfies either $b_i \le c$ or $a_i \ge c$. Using $\min(x_i(t), 1) \le 1$ when $b_i \le c$ and $\min(x_i(t), 1) \le x_i(t) \le 6 \int_{s_i}^t (t - u)(G(u) - \mu_i)\, du$ when $a_i \ge c$, we obtain
$$
G(t) \le U + \sum_{\substack{1 \le i \le P \\ b_i \le c}} h_i
+ \int_0^t (t - u) \sum_{\substack{1 \le i \le P \\ a_i \ge c,\, s_i \le u}} 6 h_i \bigl(G(u) - \mu_i\bigr)\, du.
$$
The first sum equals $\min(c, b_P) \le c$. For each $u \in [0, t]$, let $k(u) := \max(\{0\} \cup \{i \le P : s_i \le u\})$; then $\{i \le P : s_i \le u\} = \{1, \dots, k(u)\}$ and $Q(u) = b_{k(u)}$. If $Q(u) \le c$, the inner sum is empty and equals $0 = 3 J_c(Q(u), G(u))$. If $Q(u) > c$, then $c = b_{k_c}$ for some $0 \le k_c < k(u)$, and since $h_i(G(u) - \mu_i) = \int_{a_i}^{b_i} (G(u) - w)\, dw$, the inner sum equals
$$
6 \int_c^{Q(u)} \bigl(G(u) - w\bigr)\, dw
= 3\bigl[2(Q(u) - c)(G(u) - c) - (Q(u) - c)^2\bigr]
= 3 J_c(Q(u), G(u)).
$$
This proves (2.2). $\square$

### Ladder extension and time shift

Given parameters $h_{\mathrm{pre}} \in (0, 3/4]$ and $C > 0$ (fixed from the certificate in Section 7, with $C = p_*(h_{\mathrm{pre}})$), extend the cells $[a_i, b_i]$ to all integers $i \ge 0$ by setting:
- $i = 0$: $h_0 := h_{\mathrm{pre}}$, $a_0 := -h_{\mathrm{pre}}$, $b_0 := 0$;
- $i > P$: $h_i := 1/50$, $a_i := b_{i-1}$, $b_i := b_{i-1} + 1/50$.

Then $h_i \in (0, 3/4]$ for all $i \ge 0$, $b_i \to +\infty$ as $i \to \infty$, and the half-open intervals $[a_i, b_i)$ ($i \ge 0$) partition $[-h_{\mathrm{pre}}, \infty)$ (with $[a_i, b_i)$ for $i \ge 1$ partitioning $[0, \infty)$). Write $\Lambda_+ := \{b_i : i \ge 0\} \subset \{b_0, \dots, b_P\} \cup [b_P, \infty)$.

Shift time by $C$: set $\tilde{s}_i := s_i + C \ge C$ for $1 \le i \le P$, and $\tilde{s}_i := +\infty$ for $i > P$. Define $\tilde{G}(t) := G(t - C)$ for $t \in [C, T_0 + C]$, and define $\tilde{Q}(u) := Q(u - C)$ for $u \in [C, T_0 + C]$ and $\tilde{Q}(u) := 0$ for $u < C$. Thus $\tilde{Q}(u) = \sum_{i \ge 1 : \tilde{s}_i \le u} h_i$ for all $u \le T_0 + C$, $\tilde{G}$ is continuous on $[C, T_0 + C]$ with $\tilde{G}(C) = U$, $\tilde{Q} \le \tilde{G}$ on $[C, T_0 + C]$, and changing variables $u \mapsto u - C$ in (2.2) gives, for every $c \in \Lambda_+$ and every $t \in [C, T_0 + C]$,
$$
\tilde{G}(t) \le U + c + 3 \int_C^t (t - u) J_c(\tilde{Q}(u), \tilde{G}(u))\, du.
\tag{2.3}
$$

---

## 3. Two-reserve barrier, envelopes, and per-cell decomposition

### 3.1. Barrier parameters and profile axioms

Fix rational constants satisfying
$$
0 < E_{\max} < \tfrac{1}{4}, \qquad
0 < N_{\max} < \tfrac{1}{4}, \qquad
N_{\max} < m_0 \le 1 < m_{\max} \le 2,
$$
$$
M > 1, \qquad 0 \le s_{\mathrm{out}} < M - 1, \qquad
f_{\mathrm{sl}} := M - 1 - s_{\mathrm{out}} > 0, \qquad
T_{\mathrm{end}} \ge 1 + m_{\max} + E_{\max}.
$$
Set $\sigma_0 := N_{\max}$ and $m_{n,0} := m_0 - N_{\max}/2 > 0$. Note that for every $h \in (0, 3/4]$, we have $\sigma_0 < 1/4 \le 1 - h < 1 < T_{\mathrm{end}}$.

Suppose we are given bounded, nonnegative, Borel-measurable functions $\phi, \psi : \mathbb{R} \to [0, \infty)$ supported in $[0, T_{\mathrm{end}} + 3/4]$ with
$$
N_\phi := \int_{\mathbb{R}} \phi(r)\, dr \le N_{\max}, \qquad
\int_{\mathbb{R}} \psi(r)\, dr \le s_{\mathrm{out}},
\tag{3.1}
$$
and, for every $h \in (0, 3/4]$, a switch point $p_*(h) \in (1 - h, 1)$ and functions $e_h, n_h, d_h : \mathbb{R} \to [0, \infty)$ (writing $f_h := e_h - n_h$) satisfying:
- **(A1) (Switch range.)** $p_*(h) \ge N_{\max}/2$ and $p_*(h) + h \le m_{\max}$.
- **(A2) (Excursion.)** $e_h$ is continuous and piecewise $C^1$ (with finitely many knots), vanishes outside $(1 - h, 1)$, and satisfies $0 \le e_h(\sigma) \le E_{\max}$ for all $\sigma \in \mathbb{R}$.
- **(A3) (Outer reserve and $\phi$-envelope.)** $n_h$ is continuous and piecewise $C^1$ (with finitely many knots), vanishes outside $(\sigma_0, T_{\mathrm{end}})$, and satisfies
  $$
  0 \le n_h(\sigma) \le \int_{\sigma}^{\sigma + h} \phi(r)\, dr \qquad \text{for all } \sigma \in \mathbb{R}.
  $$
- **(A4) (Upper slope and $\psi$-envelope.)** At every $\sigma \in \mathbb{R}$ outside the finitely many knots of $e_h$ and $n_h$,
  $$
  f_h'(\sigma) \le f_{\mathrm{sl}} \mathbf{1}_{(1 - h, 1)}(\sigma) + \int_{\sigma}^{\sigma + h} \psi(r)\, dr.
  $$
- **(A5) (Inner reserve.)** $d_h$ is Borel-measurable, vanishes outside $[\sigma_0, p_*(h))$, and satisfies $0 \le d_h(\sigma) \le h/2$ for all $\sigma \in \mathbb{R}$.

On the extended ladder $([a_i, b_i])_{i \ge 0}$, define for all $u \in \mathbb{R}$:
$$
E(u) := \sum_{i \ge 0} e_{h_i}(u - b_i), \qquad
N(u) := \sum_{i \ge 0} n_{h_i}(u - b_i), \qquad
W(u) := u + E(u) - N(u).
\tag{3.2}
$$

**Lemma 3.1.** *On every bounded interval $[A, B] \subset \mathbb{R}$, only finitely many terms in (3.2) are nonzero, and $W$ is continuous and piecewise $C^1$ on $[A, B]$. For all $u \in \mathbb{R}$, at most one index $i \ge 0$ satisfies $e_{h_i}(u - b_i) > 0$, and*
$$
0 \le E(u) \le E_{\max}, \qquad 0 \le N(u) \le N_\phi \le N_{\max}, \qquad
u - N_{\max} \le W(u) \le u + E_{\max}.
\tag{3.3}
$$
*Moreover, for all $u_0 \in \mathbb{R}$ and all $v \ge 0$,*
$$
W(u_0 - v) \ge W(u_0) - M v.
\tag{3.4}
$$

*Proof.* Both $e_{h_i}(u - b_i)$ and $n_{h_i}(u - b_i)$ vanish outside $(b_i + \sigma_0, b_i + T_{\mathrm{end}})$. Since $b_i \to +\infty$, only finitely many $i \ge 0$ satisfy $b_i + \sigma_0 < B$, so the sums in (3.2) are finite on $[A, B]$, and $W$ is continuous and piecewise $C^1$ on $[A, B]$ with finitely many knots.

For each $i \ge 0$, $u - b_i \in (1 - h_i, 1)$ is equivalent to $u \in (a_i + 1, b_i + 1)$. Because the open intervals $(a_i + 1, b_i + 1)$ are pairwise disjoint, at most one $e_{h_i}(u - b_i)$ is nonzero at any $u$, so (A2) yields $0 \le E(u) \le E_{\max}$. Likewise, for fixed $u \in \mathbb{R}$, the open intervals $(u - b_i, u - a_i) = (u - b_i, u - b_i + h_i)$ are pairwise disjoint (if $i < i'$, then $b_i \le a_{i'}$, so $u - a_{i'} \le u - b_i$). Since $\phi \ge 0$, (A3) and (3.1) yield
$$
0 \le N(u) \le \sum_{i \ge 0} \int_{u - b_i}^{u - a_i} \phi(r)\, dr \le \int_{\mathbb{R}} \phi(r)\, dr = N_\phi \le N_{\max}.
$$
The bounds on $W(u)$ in (3.3) follow immediately.

For (3.4), on $[u_0 - v, u_0]$ only finitely many $i \ge 0$ contribute to $W$. At every $u \in (u_0 - v, u_0)$ outside their finitely many knots, (A4), the pairwise disjointness of $(a_i + 1, b_i + 1)$ and of $(u - b_i, u - a_i)$, $\psi \ge 0$, and (3.1) give
$$
W'(u) = 1 + \sum_{i \ge 0} f_{h_i}'(u - b_i)
\le 1 + f_{\mathrm{sl}} \sum_{i \ge 0} \mathbf{1}_{(a_i + 1, b_i + 1)}(u)
+ \sum_{i \ge 0} \int_{u - b_i}^{u - a_i} \psi(r)\, dr
\le 1 + f_{\mathrm{sl}} + s_{\mathrm{out}} = M.
$$
Integrating across the finitely many $C^1$ pieces of $W$ on $[u_0 - v, u_0]$ gives $W(u_0) - W(u_0 - v) \le M v$. $\square$

### 3.2. Quadratic expansion and unlaunched-cell splitting

**Lemma 3.2.** *For all $x \in \mathbb{R}$ and all $u \in \mathbb{R}$,*
$$
\bigl(x + E(u) - N(u)\bigr)_+^2
\le x_+^2
+ \sum_{i \ge 0} \Bigl(2 e_{h_i}(u - b_i) x_+ + e_{h_i}(u - b_i)^2 \mathbf{1}_{x > -e_{h_i}(u - b_i)}\Bigr)
- \sum_{i \ge 0} 2 n_{h_i}(u - b_i) \bigl(x - \tfrac{1}{2} N_{\max}\bigr)_+.
\tag{3.5}
$$

*Proof.* Write $e := E(u) \ge 0$ and $\nu := N(u) \in [0, N_{\max}]$. First we check $(x + e)_+^2 \le x_+^2 + 2 e x_+ + e^2 \mathbf{1}_{x > -e}$: if $x \le -e$, both sides are $0$; if $-e < x < 0$, then $0 < x + e < e$, so $(x + e)^2 < e^2$; if $x \ge 0$, then $(x + e)^2 = x^2 + 2 e x + e^2$, which equals the right-hand side both when $e > 0$ (since $x > -e$) and when $e = 0$ (since $e^2 = 0$).

Second, $y \mapsto y_+^2$ is $C^1$ on $\mathbb{R}$ with derivative $2 y_+$. Since $e \ge 0$ and $\nu \ge 0$,
$$
(x + e)_+^2 - (x + e - \nu)_+^2
= 2 \int_0^\nu (x + e - \theta)_+\, d\theta
\ge 2 \int_0^\nu (x - \theta)_+\, d\theta.
$$
Because $(x - \theta)_+ \ge 0$ and $(x - \theta)_+ \ge x - \theta$, the integral is bounded below by $\max\bigl(0, \int_0^\nu (x - \theta)\, d\theta\bigr) = \max(0, \nu(x - \nu/2)) = \nu(x - \nu/2)_+ \ge \nu(x - N_{\max}/2)_+$ (using $\nu \le N_{\max}$). Subtracting yields
$$
(x + e - \nu)_+^2 \le x_+^2 + 2 e x_+ + e^2 \mathbf{1}_{x > -e} - 2 \nu \bigl(x - \tfrac{1}{2} N_{\max}\bigr)_+.
$$
By Lemma 3.1, at most one $e_{h_i}(u - b_i)$ is positive, so $e^2 \mathbf{1}_{x > -e} = \sum_{i \ge 0} e_{h_i}(u - b_i)^2 \mathbf{1}_{x > -e_{h_i}(u - b_i)}$. Expanding $e$ and $\nu$ by (3.2) yields (3.5). $\square$

**Lemma 3.3.** *Let $c \in \Lambda_+$ and $t \in [C, T_0 + C]$, and assume $\tilde{G}(u) \le W(u)$ for all $u \in [C, t]$.*
1. *For all $u \in [C, t]$,*
   $$
   J_c(\tilde{Q}(u), \tilde{G}(u)) = J_c(\tilde{Q}(u), W(u)) - 2\bigl(W(u) - \tilde{G}(u)\bigr) \sum_{i :\, a_i \ge c} \mathbf{1}_{u \ge \tilde{s}_i} h_i.
   \tag{3.6}
   $$
2. *For all $u \in (-\infty, t]$,*
   $$
   J_c(\tilde{Q}(u), W(u)) \le (W(u) - c)_+^2 - \sum_{i :\, a_i \ge c} \mathbf{1}_{u < \tilde{s}_i} \bigl(\min(W(u), b_i) - a_i\bigr)_+^2.
   \tag{3.7}
   $$

*Proof.* Note that since $c \ge 0 = b_0 > a_0$, every index $i \ge 0$ with $a_i \ge c$ satisfies $i \ge 1$. For any $u \le t$, let $k(u) := \max(\{0\} \cup \{i \le P : \tilde{s}_i \le u\})$; then $\{i \ge 1 : \tilde{s}_i \le u\} = \{1, \dots, k(u)\}$ and $\tilde{Q}(u) = b_{k(u)} \in \Lambda_+$.

(1) If $\tilde{Q}(u) \le c$, then $J_c(\tilde{Q}(u), \tilde{G}(u)) = J_c(\tilde{Q}(u), W(u)) = 0$ and the sum in (3.6) is empty. If $\tilde{Q}(u) > c$, then (2.1) gives $J_c(\tilde{Q}(u), W(u)) - J_c(\tilde{Q}(u), \tilde{G}(u)) = 2(\tilde{Q}(u) - c)(W(u) - \tilde{G}(u))$, and since $c \in \Lambda_+$, the cells $[a_i, b_i]$ with $a_i \ge c$ and $i \le k(u)$ partition $[c, \tilde{Q}(u)]$, so $\sum_{i : a_i \ge c} \mathbf{1}_{u \ge \tilde{s}_i} h_i = \tilde{Q}(u) - c$.

(2) Set $q_* := \max(\tilde{Q}(u), c) \in \Lambda_+$. We claim $J_c(\tilde{Q}(u), W(u)) = (W(u) - c)_+^2 - (W(u) - q_*)_+^2$. If $\tilde{Q}(u) \le c$, then $q_* = c$ and both sides are $0$. If $\tilde{Q}(u) > c$, then since $c \ge 0$ and $\tilde{Q} = 0$ on $(-\infty, C)$, we must have $u \in [C, t]$, so $c < q_* = \tilde{Q}(u) \le \tilde{G}(u) \le W(u)$; hence
$$
(W(u) - c)_+^2 - (W(u) - q_*)_+^2 = (W(u) - c)^2 - (W(u) - q_*)^2
= 2(q_* - c)(W(u) - c) - (q_* - c)^2 = J_c(\tilde{Q}(u), W(u)).
$$
Next, $\{i \ge 0 : a_i \ge c \text{ and } u < \tilde{s}_i\} = \{i \ge 1 : a_i \ge q_*\}$, whose intervals $[a_i, b_i)$ partition $[q_*, \infty)$. Integrating $\mathbf{1}_{w < W(u)}$ over $[q_*, \infty)$ gives
$$
(W(u) - q_*)_+ = \sum_{i :\, a_i \ge q_*} \bigl(\min(W(u), b_i) - a_i\bigr)_+,
$$
where only finitely many terms are nonzero (since $a_i \to +\infty$) and all terms are nonnegative. Squaring and dropping the nonnegative cross terms yields $(W(u) - q_*)_+^2 \ge \sum_{i : a_i \ge q_*} (\min(W(u), b_i) - a_i)_+^2$, proving (3.7). $\square$

### 3.3. The second reserve, cut rule, and master inequality

For each $i \ge 1$ and $t \in \mathbb{R}$, define the pre-launch saving
$$
L_i^{\mathrm{pre}}(t) := 3 \int_{-\infty}^{\min(t,\, \tilde{s}_i,\, b_i + \sigma_0)} (t - u) \bigl(\min(W(u), b_i) - a_i\bigr)_+^2\, du.
\tag{3.8}
$$
By (3.3), the integrand vanishes for $u \le a_i - E_{\max}$, so (3.8) is an integral of a bounded continuous nonnegative function over a compact interval (empty when $\min(t, \tilde{s}_i, b_i + \sigma_0) \le a_i - E_{\max}$). In particular, $L_i^{\mathrm{pre}}$ is continuous and nonnegative on $\mathbb{R}$. For $i \ge 1$ and $t \ge b_i + \sigma_0$, define the effective early saving
$$
L_i^{\mathrm{eff}}(t) := L_i^{\mathrm{pre}}(t) + 6 h_i \int_{\min(\tilde{s}_i,\, b_i + \sigma_0)}^{b_i + \sigma_0} (t - u) L_i^{\mathrm{pre}}(u)\, du \ge L_i^{\mathrm{pre}}(t).
\tag{3.9}
$$
For each $i \ge 1$ and $u \in \mathbb{R}$, define the combined inner reserve of cell $i$ by
$$
\tilde{d}_i(u) := \begin{cases}
L_i^{\mathrm{pre}}(u) & \text{if } \tilde{s}_i \le u < b_i + \sigma_0, \\
d_{h_i}(u - b_i) & \text{if } b_i + \sigma_0 \le u < b_i + p_*(h_i), \\
0 & \text{otherwise,}
\end{cases}
\tag{3.10}
$$
and set $\tilde{D}(u) := \sum_{i \ge 1} \tilde{d}_i(u)$. For $u \in [C, T_0 + C]$, define the excess
$$
\eta(u) := \bigl(\tilde{G}(u) - W(u) + \tilde{D}(u)\bigr)_+.
\tag{3.11}
$$
Notice that on $[C, T_0 + C]$, $\tilde{d}_i$ can be nonzero only if $i \le P$ (for the first branch, since $\tilde{s}_i = +\infty$ for $i > P$) or $b_i + \sigma_0 \le T_0 + C$ (for the second branch). Since $b_i \to +\infty$, $\tilde{D}$ is a finite sum of bounded nonnegative Borel-measurable functions on $[C, T_0 + C]$; hence $\tilde{D}$ and $\eta$ are bounded, nonnegative, and Borel-measurable on $[C, T_0 + C]$.

For $\alpha \in \mathbb{R}$ and $r \ge 0$, define the kernel $K_\alpha(r) := 6 r (\alpha - r)_+$. Define the base residual
$$
\beta(m) := \frac{3}{4} - m + \frac{m^4}{4}, \qquad m \in \mathbb{R},
\tag{3.12}
$$
and, for $h \in (0, 3/4]$, $\sigma \in \mathbb{R}$, and $m \in \mathbb{R}$, the per-cell convolution operators
$$
\mathcal{N}_h(\sigma; \alpha) := \int_0^\infty K_\alpha(r) n_h(\sigma - r)\, dr
= \int_{-\infty}^\sigma K_\alpha(\sigma - v) n_h(v)\, dv,
$$
$$
\mathcal{E}_h(\sigma; m) := \int_{-\infty}^\sigma 3(\sigma - v)\Bigl(2 e_h(v)(m - \sigma + v)_+ + e_h(v)^2 \mathbf{1}_{m - \sigma + v > -e_h(v)}\Bigr)\, dv,
$$
$$
\mathcal{D}_h(\sigma) := 6 h \int_{\sigma_0}^\sigma (\sigma - v) d_h(v)\, dv \qquad (\sigma \ge \sigma_0).
$$
Also define the global subsidy for $m \in [N_{\max}/2, m_0]$ by
$$
\mathrm{pay}_0(m) := N_\phi \Bigl(m_{n,0}^3 - \bigl(m - \tfrac{1}{2} N_{\max}\bigr)^3\Bigr),
\tag{3.13}
$$
and set $\mathrm{pay}_0(m) := 0$ for $m > m_0$.

**Cut rule.** Assume $C = p_*(h_0) = p_*(h_{\mathrm{pre}}) \in (1 - h_{\mathrm{pre}}, 1)$. For any $t \ge C$, we have $t - 1 \ge C - 1 > -h_{\mathrm{pre}} = a_0$, so there is a unique *active* index $j = j(t) \ge 0$ such that $t - 1 \in [a_j, b_j)$, equivalently $t - b_j \in [1 - h_j, 1)$. Set
$$
c = c(t) := \begin{cases}
a_j & \text{if } t - b_j < p_*(h_j), \\
b_j & \text{if } t - b_j \ge p_*(h_j),
\end{cases}
\qquad m := t - c, \qquad \bar{m} := \max(m, m_0).
\tag{3.14}
$$
Observe the following:
- If $j = 0$, then $t - b_0 = t \ge C = p_*(h_0)$, so $c = b_0 = 0$. If $j \ge 1$, then $c \ge a_j \ge 0$. Thus always $c \in \Lambda_+$.
- For $i < j$, $b_i \le a_j \le t - 1$, so $t - b_i \ge 1 > p_*(h_i)$ and $a_i < c$. For $i > j$, $a_i \ge b_j > t - 1$, so $t - b_i = (t - a_i) - h_i < 1 - h_i < p_*(h_i)$ and $a_i \ge c$. For $i = j$, $a_j \ge c$ if and only if $t - b_j < p_*(h_j)$ (which forces $j \ge 1$). Therefore
  $$
  \{i \ge 0 : a_i \ge c\} = \{i \ge 1 : t - b_i < p_*(h_i)\}.
  \tag{3.15}
  $$
- If $t - b_j < p_*(h_j)$, then $m = (t - b_j) + h_j \in [1, p_*(h_j) + h_j) \subset [m_0, m_{\max}]$ by (A1), so $\bar{m} = m$. If $t - b_j \ge p_*(h_j)$, then $m = t - b_j \in [p_*(h_j), 1) \subset [N_{\max}/2, 1)$ by (A1), so $\bar{m} \in [m_0, 1] \subset [m_0, m_{\max}]$. In both cases $m \ge N_{\max}/2 > 0$ and $\bar{m} \in [m_0, m_{\max}]$.

**Lemma 3.4 (Master decomposition).** *Assume $C = p_*(h_0)$. Let $t \in [C, T_0 + C]$ and suppose $\tilde{G}(u) \le W(u)$ for all $u \in [C, t]$. With $j, c, m, \bar{m}$ as in (3.14), set $\xi_i := t - b_i$ for each $i \ge 0$ and define the per-cell residual $R_i(t)$ as follows (putting $\bar{m}_n := \bar{m} - N_{\max}/2$):*
- *if $i > j$ and $\xi_i < \sigma_0$: $R_i(t) := 0$;*
- *if $i > j$ and $\sigma_0 \le \xi_i < 1 - h_i$: $R_i(t) := n_{h_i}(\xi_i) + d_{h_i}(\xi_i) - \mathcal{N}_{h_i}(\xi_i; \bar{m}_n) - \mathcal{D}_{h_i}(\xi_i) - L_i^{\mathrm{eff}}(t)$;*
- *if $i = j$ and $1 - h_j \le \xi_j < p_*(h_j)$: $R_j(t) := n_{h_j}(\xi_j) - e_{h_j}(\xi_j) + d_{h_j}(\xi_j) + \mathcal{E}_{h_j}(\xi_j; m) + \beta(m) - \mathcal{N}_{h_j}(\xi_j; m - \frac{1}{2} N_{\max}) - \mathcal{D}_{h_j}(\xi_j) - L_j^{\mathrm{eff}}(t)$;*
- *if $i = j$ and $p_*(h_j) \le \xi_j < 1$: $R_j(t) := n_{h_j}(\xi_j) - e_{h_j}(\xi_j) + \mathcal{E}_{h_j}(\xi_j; m) + \beta(m) + \mathrm{pay}_0(m) - \mathcal{N}_{h_j}(\xi_j; \bar{m}_n)$;*
- *if $i < j$ (so $\xi_i \ge 1$): $R_i(t) := n_{h_i}(\xi_i) + \mathcal{E}_{h_i}(\xi_i; \bar{m}) - \mathcal{N}_{h_i}(\xi_i; \bar{m}_n)$.*

*Then only finitely many $R_i(t)$ are nonzero, and*
$$
\tilde{G}(t) - W(t) + \tilde{D}(t)
\le \sum_{i \ge 0} R_i(t) + 6 \tilde{Q}(t) \int_C^t (t - u) \eta(u)\, du.
\tag{3.16}
$$

*Proof.* Only finitely many $i \ge 0$ satisfy $b_i \le t - \sigma_0$ (i.e., $\xi_i \ge \sigma_0$), so only finitely many $R_i(t)$ are nonzero.

Start from (2.3). For $u < C$, $\tilde{Q}(u) = 0 \le c$, so $J_c(\tilde{Q}(u), W(u)) = 0$. Applying Lemma 3.3(1) on $[C, t]$ and Lemma 3.3(2) on $(-\infty, t]$, and noting that for $u \le c - E_{\max}$ we have $W(u) \le u + E_{\max} \le c$ so every term in (3.7) vanishes (and only finitely many $i$ have $a_i < t + E_{\max}$), we obtain
$$
\tilde{G}(t) \le U + c + 3 \int_{c - E_{\max}}^t (t - u) (W(u) - c)_+^2\, du
- \sum_{i :\, a_i \ge c} S_i(t),
\tag{3.17}
$$
where for each $i$ with $a_i \ge c$ (hence $i \ge 1$),
$$
S_i(t) := 3 \int_{-\infty}^t (t - u) \mathbf{1}_{u < \tilde{s}_i} \bigl(\min(W(u), b_i) - a_i\bigr)_+^2\, du
+ 6 h_i \int_C^t (t - u) \mathbf{1}_{u \ge \tilde{s}_i} \bigl(W(u) - \tilde{G}(u)\bigr)\, du.
$$
By (3.11) and $\tilde{d}_r \ge 0$, for every $u \in [C, t]$ we have $W(u) - \tilde{G}(u) \ge \tilde{D}(u) - \eta(u) \ge \tilde{d}_i(u) - \eta(u)$. Since $\sum_{i : a_i \ge c} \mathbf{1}_{u \ge \tilde{s}_i} h_i \le \tilde{Q}(u) \le \tilde{Q}(t)$ and $\eta(u) \ge 0$,
$$
\sum_{i :\, a_i \ge c} S_i(t) \ge \sum_{i :\, a_i \ge c} \tilde{S}_i(t) - 6 \tilde{Q}(t) \int_C^t (t - u) \eta(u)\, du,
$$
where (since $\tilde{s}_i \ge C$)
$$
\tilde{S}_i(t) := 3 \int_{-\infty}^t (t - u) \mathbf{1}_{u < \tilde{s}_i} \bigl(\min(W(u), b_i) - a_i\bigr)_+^2\, du
+ 6 h_i \int_{-\infty}^t (t - u) \mathbf{1}_{u \ge \tilde{s}_i} \tilde{d}_i(u)\, du.
$$
We bound $\tilde{S}_i(t)$ below for each $i$ with $a_i \ge c$ (so $\xi_i < p_*(h_i)$ by (3.15)):
- If $\xi_i < \sigma_0$ (i.e., $t < b_i + \sigma_0$), dropping the nonnegative second integral gives $\tilde{S}_i(t) \ge L_i^{\mathrm{pre}}(t) \ge \tilde{d}_i(t)$ by (3.8) and (3.10).
- If $\sigma_0 \le \xi_i < p_*(h_i)$ (i.e., $b_i + \sigma_0 \le t < b_i + p_*(h_i)$), split both integrals at $b_i + \sigma_0$. On $(-\infty, b_i + \sigma_0)$, the first integral equals $L_i^{\mathrm{pre}}(t)$ and the second equals $6 h_i \int_{\min(\tilde{s}_i, b_i + \sigma_0)}^{b_i + \sigma_0} (t - u) L_i^{\mathrm{pre}}(u)\, du$ (since $\tilde{d}_i(u) = L_i^{\mathrm{pre}}(u)$ on $[\tilde{s}_i, b_i + \sigma_0)$), summing to $L_i^{\mathrm{eff}}(t)$. On $[b_i + \sigma_0, t)$, we have $u - b_i \in [\sigma_0, p_*(h_i))$: if $u \ge \tilde{s}_i$, the combined integrand is $6 h_i (t - u) d_{h_i}(u - b_i)$; if $u < \tilde{s}_i$, then $W(u) \ge u - N_{\max} \ge b_i + \sigma_0 - N_{\max} = b_i$, so $(\min(W(u), b_i) - a_i)_+ = h_i$, and by (A5) ($d_{h_i} \le h_i/2$) the combined integrand is $3 h_i^2 (t - u) \ge 6 h_i (t - u) d_{h_i}(u - b_i)$. Substituting $v = u - b_i$ gives $\tilde{S}_i(t) \ge L_i^{\mathrm{eff}}(t) + \mathcal{D}_{h_i}(\xi_i)$.

Next, bound the first integral in (3.17). Write $x = u - c = m - (t - u)$. For $u \le c - E_{\max}$, $x \le -E_{\max} \le -e_{h_i}(u - b_i)$ and $x < 0$, so every term on the right-hand side of (3.5) vanishes. On $[c - E_{\max}, t]$, only finitely many $i \ge 0$ contribute to $E$ and $N$. Applying Lemma 3.2 and substituting $r = t - u \ge 0$ gives
$$
3 \int_{c - E_{\max}}^t (t - u) (W(u) - c)_+^2\, du
\le 3 \int_0^m r (m - r)^2\, dr
+ \sum_{i \ge 0} \mathcal{E}_{h_i}(\xi_i; m)
- \int_0^\infty K_{m - N_{\max}/2}(r) N(t - r)\, dr.
$$
Since $m > 0$, $3 \int_0^m r(m - r)^2\, dr = 3\bigl(\frac{m^4}{2} - \frac{2 m^4}{3} + \frac{m^4}{4}\bigr) = \frac{m^4}{4}$, so $U + c + \frac{m^4}{4} - t = \frac{3}{4} - m + \frac{m^4}{4} = \beta(m)$.

For the $N$-integral, set $m_n := m - N_{\max}/2 \ge 0$. If $m \ge m_0$, then $\bar{m}_n = m_n$ and $\mathrm{pay}_0(m) = 0$. If $m < m_0$, then $\bar{m}_n = m_{n,0} > m_n$, so $K_{m_{n,0}}(r) - K_{m_n}(r) \ge 0$ for all $r \ge 0$; using $N(t - r) \le N_\phi$ (Lemma 3.1) and $\int_0^\infty K_\alpha(r)\, dr = \int_0^\alpha 6 r (\alpha - r)\, dr = \alpha^3$ for $\alpha \ge 0$, we obtain
$$
-\int_0^\infty K_{m_n}(r) N(t - r)\, dr
\le -\int_0^\infty K_{m_{n,0}}(r) N(t - r)\, dr + N_\phi (m_{n,0}^3 - m_n^3)
= -\sum_{i \ge 0} \mathcal{N}_{h_i}(\xi_i; \bar{m}_n) + \mathrm{pay}_0(m).
$$
Thus the same bound holds in both cases (the sum is finite since $K_{\bar{m}_n}(r) = 0$ for $r \ge \bar{m}_n$, and when $m < m_0$, necessarily $p_*(h_j) \le \xi_j < 1$).

Finally, subtract $W(t) = t + \sum_{i \ge 0} (e_{h_i}(\xi_i) - n_{h_i}(\xi_i))$ and add $\tilde{D}(t) = \sum_{i \ge 1} \tilde{d}_i(t)$. By (3.10) and (3.15), $\tilde{d}_i(t) = 0$ whenever $a_i < c$, and $\tilde{d}_i(t) = d_{h_i}(\xi_i)$ when $\sigma_0 \le \xi_i < p_*(h_i)$. For $i > j$ ($\xi_i < 1 - h_i$), $e_{h_i}(\xi_i) = 0$ and $\mathcal{E}_{h_i}(\xi_i; m) = 0$; if in addition $\xi_i < \sigma_0$, then $n_{h_i}(\xi_i) = 0$, $\mathcal{N}_{h_i}(\xi_i; \bar{m}_n) = 0$, and $\tilde{d}_i(t) - \tilde{S}_i(t) \le 0 = R_i(t)$. For $i < j$ ($\xi_i \ge 1$), $e_{h_i}(\xi_i) = 0$ and $\mathcal{E}_{h_i}(\xi_i; m) \le \mathcal{E}_{h_i}(\xi_i; \bar{m})$ because $m \le \bar{m}$. Collecting the terms by index $i$ yields (3.16). $\square$

---

## 4. Self-delay and early-reserve lower bounds

Fix $G_{\mathrm{grid}} := 100$ (so $\Delta := 1/G_{\mathrm{grid}} = 1/100$), $U_L := 10^6$, and $Q_{\mathrm{sc}} := 10^{15}$, and let $Z_{\mathrm{it}} := 15$. (In `verify.py`, $G_{\mathrm{grid}}$ is named `G`.)

### 4.1. Exact moments of the two-slope profile

For $h > 0$, $c_0 \ge 0$, and $z \ge 0$, define for $v \ge 0$
$$
\rho(v; c_0) := \min(M v, v + c_0), \qquad
w(v; h, c_0, z) := \min\Bigl(h,\, \bigl(h + z - \rho(v; c_0)\bigr)_+\Bigr),
$$
and set
$$
I_0(h, c_0, z) := 3 \int_0^\infty w(v; h, c_0, z)^2\, dv, \qquad
I_1(h, c_0, z) := 3 \int_0^\infty v\, w(v; h, c_0, z)^2\, dv.
\tag{4.1}
$$

**Lemma 4.1.** *Both $I_0$ and $I_1$ are finite, nonnegative, nondecreasing in $h$ and in $z$, and nonincreasing in $c_0$. Set $v_c := c_0 / (M - 1)$, and for any $y \ge 0$ put $v_*(y) := y / M$ if $y \le M v_c$ and $v_*(y) := y - c_0$ otherwise. With $v_1 := v_*(z)$ and $v_2 := v_*(h + z)$, we have $0 \le v_1 < v_2$ and*
$$
w(v; h, c_0, z) = \begin{cases}
h & \text{if } 0 \le v \le v_1, \\
(h + z) - M v & \text{if } v_1 \le v \le \min(v_2, v_c), \\
(h + z - c_0) - v & \text{if } \max(v_1, v_c) \le v \le v_2, \\
0 & \text{if } v \ge v_2.
\end{cases}
\tag{4.2}
$$
*On any interval $[v_a, v_b]$ where $w(v) = \alpha + \gamma v$, we have*
$$
3 \int_{v_a}^{v_b} (\alpha + \gamma v)^2\, dv = \bigl[3 \alpha^2 v + 3 \alpha \gamma v^2 + \gamma^2 v^3\bigr]_{v_a}^{v_b},
$$
$$
3 \int_{v_a}^{v_b} v (\alpha + \gamma v)^2\, dv = \frac{1}{4}\bigl[6 \alpha^2 v^2 + 8 \alpha \gamma v^3 + 3 \gamma^2 v^4\bigr]_{v_a}^{v_b}.
\tag{4.3}
$$

*Proof.* Since $M > 1$ and $c_0 \ge 0$, we have $M v \le v + c_0$ if and only if $v \le v_c$. Thus $\rho(\cdot; c_0)$ equals $M v$ on $[0, v_c]$ and $v + c_0$ on $[v_c, \infty)$, so it is continuous and strictly increasing from $0$ to $+\infty$ with $\rho(v_c; c_0) = M v_c$ and exact inverse $v_*$. Since $0 \le z < h + z$, we get $0 \le v_1 < v_2$. For $v \le v_1$, $\rho(v; c_0) \le z$, so $w = h$; for $v \ge v_2$, $\rho(v; c_0) \ge h + z$, so $w = 0$; for $v \in [v_1, v_2]$, $w = h + z - \rho(v; c_0)$, which splits at $v_c$ into the two affine branches of (4.2) (either branch being empty when $v_1 \ge v_c$ or $v_2 \le v_c$). Pointwise monotonicity of $w(v; h, c_0, z) \ge 0$ in $h$ (increasing), $z$ (increasing), and $c_0$ (decreasing, since $\rho$ increases in $c_0$) yields the monotonicity of $I_0$ and $I_1$. Differentiating the bracketed polynomials in (4.3) gives $3(\alpha^2 + 2\alpha\gamma v + \gamma^2 v^2) = 3(\alpha + \gamma v)^2$ and $\frac{1}{4}(12\alpha^2 v + 24\alpha\gamma v^2 + 12\gamma^2 v^3) = 3 v (\alpha + \gamma v)^2$. $\square$

### 4.2. Certified concave lower bound $L_{\mathrm{lb}}$

Let $h_a \in (0, 3/4]$ and mesh widths $\delta_y, \delta_z > 0$ be integer multiples of $1/U_L$ (as are $E_{\max}$ and $N_{\max} = \sigma_0$). Define a finite collection $\mathcal{L}_{\mathrm{raw}}(h_a)$ of integer pairs $(A_q, B_q)$ as follows:
1. *(Case 2 line.)* Include $\bigl(\lfloor Q_{\mathrm{sc}} h_a^3 \rfloor,\, \lfloor Q_{\mathrm{sc}} h_a^4 / 4 \rfloor\bigr)$.
2. *(Case 1 boxes.)* Partition $[-E_{\max}, N_{\max}]$ into subintervals $[y_a, y_b]$ of length $\delta_y$ (with the last truncated to $N_{\max}$ if needed). For each $[y_a, y_b]$, put $\bar{c}_0 := N_{\max} - y_a \ge 0$, initialize $z^{(0)} := 0$, and compute for $r = 0, \dots, Z_{\mathrm{it}} - 1$:
   $$
   z^{(r+1)} := \max\Bigl(z^{(r)},\, \frac{1}{U_L}\bigl\lfloor U_L I_1(h_a, \bar{c}_0, z^{(r)}) \bigr\rfloor\Bigr).
   $$
   Put $z_* := z^{(Z_{\mathrm{it}})}$. If $y_a + z_* \le \sigma_0$, partition $[z_*, \sigma_0 - y_a]$ into subintervals $[z_a, z_b]$ of length $\delta_z$ (the last truncated to $\sigma_0 - y_a$; if $z_* = \sigma_0 - y_a$, take the single degenerate interval $[z_*, z_*]$). For each $[z_a, z_b]$, set $\delta_{\mathrm{hi}} := \min(y_b + z_b, \sigma_0)$, $T_{\mathrm{lo}} := \sigma_0 - \delta_{\mathrm{hi}} \ge 0$, $\underline{I}_0 := \lfloor Q_{\mathrm{sc}} I_0(h_a, \bar{c}_0, z_a) \rfloor / Q_{\mathrm{sc}}$, and $\underline{I}_1 := \lfloor Q_{\mathrm{sc}} I_1(h_a, \bar{c}_0, z_a) \rfloor / Q_{\mathrm{sc}}$, and include $(A_q, B_q)$ defined by
   $$
   A_q := Q_{\mathrm{sc}} \underline{I}_0 + \bigl\lfloor Q_{\mathrm{sc}} h_a (6 \underline{I}_1 T_{\mathrm{lo}} + 3 \underline{I}_0 T_{\mathrm{lo}}^2) \bigr\rfloor,
   $$
   $$
   B_q := Q_{\mathrm{sc}} \underline{I}_1 + \bigl\lfloor Q_{\mathrm{sc}} T_{\mathrm{lo}} \underline{I}_0 \bigr\rfloor + \bigl\lfloor Q_{\mathrm{sc}} h_a (3 \underline{I}_1 T_{\mathrm{lo}}^2 + \underline{I}_0 T_{\mathrm{lo}}^3) \bigr\rfloor.
   \tag{4.4}
   $$

Define
$$
L_{\mathrm{lb}}(\sigma; h_a) := \min_{(A_q, B_q) \in \mathcal{L}_{\mathrm{raw}}(h_a)} \frac{A_q (\sigma - \sigma_0) + B_q}{Q_{\mathrm{sc}}}.
\tag{4.5}
$$
In `verify.py` (`compute_l_lines`), a pair $(A_q, B_q)$ is discarded only when a retained reference pair $(A_q', B_q')$ satisfies $B_q' \le B_q$ and $A_q' + B_q' \le A_q + B_q$ (in the second pass, strictly excluding $(B_q, A_q + B_q) = (B_q', A_q' + B_q')$, so two reference lines cannot delete each other, and dominance is transitive). For every $x \in [0, 1]$, $A_q' x + B_q' = (1 - x) B_q' + x (A_q' + B_q') \le (1 - x) B_q + x (A_q + B_q) = A_q x + B_q$, so the pruned list $\mathcal{L}(h_a)$ has the exact same minimum (4.5) for all $\sigma \in [\sigma_0, \sigma_0 + 1]$.

**Lemma 4.2.** *The function $\sigma \mapsto L_{\mathrm{lb}}(\sigma; h_a)$ is concave on $\mathbb{R}$. Let $i \ge 1$ have $h_i \ge h_a$, and let $t \in [C, T_0 + C]$ satisfy $\sigma := t - b_i \ge \sigma_0$. Assume that either $\tilde{s}_i \ge b_i + \sigma_0$, or else $\tilde{s}_i < b_i + \sigma_0$ and $\eta(\tilde{s}_i) = 0$. Then*
$$
L_i^{\mathrm{eff}}(t) \ge L_{\mathrm{lb}}(\sigma; h_a).
\tag{4.6}
$$

*Proof.* As a pointwise minimum of finitely many affine functions, $L_{\mathrm{lb}}(\cdot; h_a)$ is concave on $\mathbb{R}$. Write $h := h_i \ge h_a$.

*Case 2: $\tilde{s}_i \ge b_i + \sigma_0$.* Then $\min(t, \tilde{s}_i, b_i + \sigma_0) = b_i + \sigma_0$. For $v \in [0, h]$, set $u = b_i + \sigma_0 - v$; by (3.3) and $\sigma_0 = N_{\max}$, $W(u) - a_i \ge u - N_{\max} - a_i = h - v \in [0, h]$, so $(\min(W(u), b_i) - a_i)_+ \ge h - v$, and $t - u = (\sigma - \sigma_0) + v \ge 0$. Hence
$$
L_i^{\mathrm{eff}}(t) \ge L_i^{\mathrm{pre}}(t)
\ge 3 \int_0^h (\sigma - \sigma_0 + v)(h - v)^2\, dv
= h^3 (\sigma - \sigma_0) + \frac{h^4}{4}
\ge h_a^3 (\sigma - \sigma_0) + \frac{h_a^4}{4},
$$
since $\int_0^h (h - v)^2\, dv = h^3/3$, $\int_0^h v(h - v)^2\, dv = h^4/12$, and $\sigma - \sigma_0 \ge 0$. This is bounded below by the Case 2 line in $\mathcal{L}_{\mathrm{raw}}(h_a)$.

*Case 1: $\tilde{s}_i < b_i + \sigma_0$ and $\eta(\tilde{s}_i) = 0$.* Since $\tilde{s}_i < +\infty$, we have $1 \le i \le P$ and $\tilde{s}_i \in [C, t)$. By (3.10) and $\eta(\tilde{s}_i) = 0$,
$$
b_i \le \tilde{Q}(\tilde{s}_i) \le \tilde{G}(\tilde{s}_i) \le W(\tilde{s}_i) - \tilde{D}(\tilde{s}_i)
\le W(\tilde{s}_i) - \tilde{d}_i(\tilde{s}_i) = W(\tilde{s}_i) - L_i^{\mathrm{pre}}(\tilde{s}_i).
$$
Set $z := W(\tilde{s}_i) - b_i$, $y_0 := \tilde{s}_i - W(\tilde{s}_i)$, $c_0 := N_{\max} - y_0$, and $\delta := \tilde{s}_i - b_i = y_0 + z$. Then $z \ge L_i^{\mathrm{pre}}(\tilde{s}_i) \ge 0$, $y_0 \in [-E_{\max}, N_{\max}]$ by (3.3), $c_0 \ge 0$, and $\delta < \sigma_0$.

For every $v \ge 0$, (3.4) gives $W(\tilde{s}_i - v) \ge W(\tilde{s}_i) - M v = b_i + z - M v$, and (3.3) gives $W(\tilde{s}_i - v) \ge \tilde{s}_i - v - N_{\max} = W(\tilde{s}_i) + y_0 - v - N_{\max} = b_i + z - (v + c_0)$. Hence $W(\tilde{s}_i - v) - a_i \ge h + z - \rho(v; c_0)$, and therefore
$$
\bigl(\min(W(\tilde{s}_i - v), b_i) - a_i\bigr)_+ \ge w(v; h, c_0, z) \qquad \text{for all } v \ge 0.
$$
Consequently, for every $u \ge \tilde{s}_i$, substituting $v = \tilde{s}_i - u'$ in (3.8) (where $\min(u, \tilde{s}_i, b_i + \sigma_0) = \tilde{s}_i$) yields
$$
L_i^{\mathrm{pre}}(u) \ge 3 \int_0^\infty (u - \tilde{s}_i + v) w(v; h, c_0, z)^2\, dv
= (u - \tilde{s}_i) I_0(h, c_0, z) + I_1(h, c_0, z).
\tag{4.7}
$$
Choose a partition subinterval $[y_a, y_b]$ containing $y_0$, so $c_0 = N_{\max} - y_0 \le N_{\max} - y_a = \bar{c}_0$. At $u = \tilde{s}_i$, (4.7) gives $z \ge L_i^{\mathrm{pre}}(\tilde{s}_i) \ge I_1(h, c_0, z)$. We verify $z \ge z^{(r)}$ by induction on $r$: $z \ge 0 = z^{(0)}$, and if $z \ge z^{(r)}$, then by Lemma 4.1,
$$
z \ge I_1(h, c_0, z) \ge I_1(h_a, \bar{c}_0, z^{(r)}) \ge \frac{1}{U_L}\bigl\lfloor U_L I_1(h_a, \bar{c}_0, z^{(r)}) \bigr\rfloor,
$$
so $z \ge z^{(r+1)}$. Thus $z \ge z_*$. Since $y_a + z \le y_0 + z = \delta < \sigma_0$, we have $y_a + z_* < \sigma_0$ and $z \in [z_*, \sigma_0 - y_a]$, so $z$ lies in some subinterval $[z_a, z_b]$ of the partition.

Put $T := \sigma_0 - \delta > 0$. Since $\delta = y_0 + z \le \min(y_b + z_b, \sigma_0) = \delta_{\mathrm{hi}}$, we have $T \ge T_{\mathrm{lo}} \ge 0$. Write $I_0 := I_0(h, c_0, z)$ and $I_1 := I_1(h, c_0, z)$. By Lemma 4.1, $I_0 \ge \underline{I}_0 \ge 0$ and $I_1 \ge \underline{I}_1 \ge 0$. Applying (4.7) at $u = t$ (where $t - \tilde{s}_i = (\sigma - \sigma_0) + T$) and at $u = \tilde{s}_i + \tau$ for $\tau \in [0, T]$ (where $t - u = (\sigma - \sigma_0) + (T - \tau) \ge 0$) in (3.9) gives
$$
\begin{aligned}
L_i^{\mathrm{eff}}(t)
&\ge (\sigma - \sigma_0 + T) I_0 + I_1 + 6 h \int_0^T (\sigma - \sigma_0 + T - \tau)(I_1 + I_0 \tau)\, d\tau \\
&= (\sigma - \sigma_0)\bigl[I_0 + h(6 I_1 T + 3 I_0 T^2)\bigr]
   + \bigl[I_1 + T I_0 + h(3 I_1 T^2 + I_0 T^3)\bigr],
\end{aligned}
$$
using $\int_0^T (I_1 + I_0 \tau)\, d\tau = I_1 T + \frac{1}{2} I_0 T^2$ and $\int_0^T (T - \tau)(I_1 + I_0 \tau)\, d\tau = \frac{1}{2} I_1 T^2 + \frac{1}{6} I_0 T^3$. Because $\sigma - \sigma_0 \ge 0$ and every coefficient is nonnegative, replacing $(h, I_0, I_1, T)$ by $(h_a, \underline{I}_0, \underline{I}_1, T_{\mathrm{lo}})$ and taking the floors in (4.4) yields $L_i^{\mathrm{eff}}(t) \ge (A_q (\sigma - \sigma_0) + B_q)/Q_{\mathrm{sc}} \ge L_{\mathrm{lb}}(\sigma; h_a)$. $\square$

### 4.3. Small-sheet (scaled-bin) lower bound

**Lemma 4.3.** *Let $i \ge 1$ have $h := h_i \in (h_a, h_b]$ (with $h_a \ge 0$), and let $t \in [C, T_0 + C]$ satisfy $\sigma := t - b_i \ge \sigma_0$. Assume $\tilde{G}(u) \le W(u)$ for all $u \in [C, t]$. Then*
$$
L_i^{\mathrm{eff}}(t) \ge h^3 \Bigl(\frac{\sigma - \sigma_0}{M} + \frac{h_a}{4 M^2}\Bigr).
\tag{4.8}
$$

*Proof.* Set $u_0 := \min(\tilde{s}_i, b_i + \sigma_0) \le b_i + \sigma_0 \le t$. If $\tilde{s}_i \le b_i + \sigma_0$, then $u_0 = \tilde{s}_i \in [C, t]$, so $W(u_0) \ge \tilde{G}(u_0) \ge \tilde{Q}(u_0) \ge b_i$. If $\tilde{s}_i > b_i + \sigma_0$, then $u_0 = b_i + N_{\max}$, so $W(u_0) \ge u_0 - N_{\max} = b_i$ by (3.3). In either case, for every $v \in [0, h/M]$, (3.4) gives $W(u_0 - v) - a_i \ge h - M v \in [0, h]$, and $t - (u_0 - v) \ge (\sigma - \sigma_0) + v \ge 0$. Hence
$$
L_i^{\mathrm{eff}}(t) \ge L_i^{\mathrm{pre}}(t)
\ge 3 \int_0^{h/M} (\sigma - \sigma_0 + v)(h - M v)^2\, dv
= \frac{h^3}{M}(\sigma - \sigma_0) + \frac{h^4}{4 M^2},
$$
via the substitution $y = M v \in [0, h]$. Since $h > h_a$, (4.8) follows. $\square$

---

## 5. Continuous-to-discrete reduction

Set $\tau_k := k \Delta = k / G_{\mathrm{grid}}$ for $k \in \mathbb{Z}$, $S := 10^8$, $Q_\tau := 10$, and let $K > G_{\mathrm{grid}}$ be an integer with $T_{\mathrm{end}} := K \Delta \ge 1 + m_{\max} + E_{\max}$. Assume $N_{\max} = k_0 \Delta$ (with $N_{\max} U_L$ even) and $m_0 = k_{m_0} \Delta$ are grid points, and let $\delta_m > 0$ divide $m_{\max} - m_0$, partitioning $[m_0, m_{\max}]$ into closed subintervals $[m_a, m_b]$ of length $\delta_m$.

The envelopes $\phi$ and $\psi$ are piecewise constant on $[\tau_r, \tau_{r+1})$ for $0 \le r < R := K + 75$ (so $R \Delta = T_{\mathrm{end}} + 3/4$), with values $\phi_r / S, \psi_r / S$ ($\phi_r, \psi_r \in \mathbb{Z}_{\ge 0}$), and $0$ outside $[0, R \Delta)$. Then $N_\phi = \sum_{r=0}^{R-1} \phi_r / (S G_{\mathrm{grid}})$ and $\int_{\mathbb{R}} \psi = \sum_{r=0}^{R-1} \psi_r / (S G_{\mathrm{grid}})$.

### 5.1. Elementary exact-arithmetic lemmas

**Lemma 5.1 (Envelope knots, moments, and kernel bounds).**
1. *Let $g : \mathbb{R} \to [0, \infty)$ be constant on each $[\tau_r, \tau_{r+1})$ ($r \in \mathbb{Z}$), and let $h_{\mathrm{lo}} > 0$. Write $h_{\mathrm{lo}} = q \Delta + \varrho$ with $q \in \mathbb{Z}_{\ge 0}$ and $\varrho \in [0, \Delta)$. On each cell $[\tau_k, \tau_{k+1}]$, the function $\sigma \mapsto \int_\sigma^{\sigma + h_{\mathrm{lo}}} g(r)\, dr$ is continuous and affine if $\varrho = 0$, and continuous and piecewise affine with sole possible interior knot $\tau_k + (\Delta - \varrho)$ if $\varrho > 0$.*
2. *Let $f$ be continuous and affine on each $[\tau_j, \tau_{j+1}]$ with $f(\tau_j) = v_j / S$. Then for $p \in \{0, 1, 2\}$, $M_{j, p} := 12 S \int_j^{j+1} x^p f(x / G_{\mathrm{grid}})\, dx$ satisfies*
   $$
   M_{j, 0} = 6(v_j + v_{j+1}), \quad
   M_{j, 1} = j M_{j, 0} + (2 v_j + 4 v_{j+1}), \quad
   M_{j, 2} = j^2 M_{j, 0} + 2 j (2 v_j + 4 v_{j+1}) + v_j + 3 v_{j+1}.
   $$
   *For integers $j_{\mathrm{lo}} \le k$ and any rational $\sigma_e = s_{e, u} / U_L$ ($s_{e, u} \in \mathbb{Z}$), writing $S_p := \sum_{j = j_{\mathrm{lo}}}^{k - 1} M_{j, p}$ and $m_n = m_{n, u} / U_L$ with $r_m := U_L / G_{\mathrm{grid}} = 10^4$,*
   $$
   \int_{\tau_{j_{\mathrm{lo}}}}^{\tau_k} 6(\sigma_e - v)(m_n - \sigma_e + v) f(v)\, dv
   = \frac{s_{e, u} (m_{n, u} - s_{e, u}) S_0 + r_m (2 s_{e, u} - m_{n, u}) S_1 - r_m^2 S_2}{2 S G_{\mathrm{grid}}^3 r_m^2},
   \tag{5.1}
   $$
   *and for any $h_u \in \mathbb{Z}_{\ge 0}$ ($h = h_u / U_L$),*
   $$
   6 h \int_{\tau_{k_0}}^{\tau_k} (\sigma_e - v) f(v)\, dv
   = \frac{h_u (s_{e, u} S_0' - r_m S_1')}{2 S G_{\mathrm{grid}}^2 U_L r_m},
   \qquad S_p' := \sum_{j = k_0}^{k - 1} M_{j, p}.
   \tag{5.2}
   $$
   *(When $\sigma_e = \tau_{k_e}$, i.e., $s_{e, u} = k_e r_m$, one factor of $r_m$ cancels in both (5.1) and (5.2).)*
   *Also $\int_{\tau_j}^{\tau_{j+1}} f(v)\, dv = \frac{v_j + v_{j+1}}{2 S G_{\mathrm{grid}}}$ and $3 \int_{\tau_j}^{\tau_{j+1}} f(v)^2\, dv = \frac{v_j^2 + v_j v_{j+1} + v_{j+1}^2}{S^2 G_{\mathrm{grid}}}$.*
3. *For $m > 0$ and $0 \le r_1 \le r_2$, $\max_{r \in [r_1, r_2]} K_m(r)$ equals $0$ if $r_2 = 0$ or $r_1 \ge m$; equals $\frac{3}{2} m^2$ if $r_1 \le m/2 \le r_2$; and equals $\max(K_m(r_1), K_m(r_2))$ otherwise.*
4. *For $0 \le a \le b$, $\theta \in [0, 1]$, and $x = (1 - \theta) a + \theta b$,*
   $$
   -x^3 \le (1 - \theta)(-a^3) + \theta(-b^3) + \frac{3}{4} b (b - a)^2.
   \tag{5.3}
   $$

*Proof.* (1) The antiderivative $H(y) := \int_0^y g(r)\, dr$ is continuous and affine on each $[\tau_r, \tau_{r+1}]$. As $\sigma$ traverses $[\tau_k, \tau_{k+1}]$, $H(\sigma)$ is affine, while $\sigma + h_{\mathrm{lo}}$ traverses $[\tau_{k+q} + \varrho, \tau_{k+q+1} + \varrho]$, which meets a grid point in its interior only when $\varrho > 0$, namely $\tau_{k+q+1}$ at $\sigma = \tau_k + (\Delta - \varrho)$.

(2) Substitute $x = j + \theta$ ($\theta \in [0, 1]$) with $S f(x / G_{\mathrm{grid}}) = (1 - \theta) v_j + \theta v_{j+1}$. Direct integration gives $12 \int_0^1 ((1 - \theta) v_j + \theta v_{j+1})\, d\theta = 6(v_j + v_{j+1})$, $12 \int_0^1 \theta ((1 - \theta) v_j + \theta v_{j+1})\, d\theta = 2 v_j + 4 v_{j+1}$, and $12 \int_0^1 \theta^2 ((1 - \theta) v_j + \theta v_{j+1})\, d\theta = v_j + 3 v_{j+1}$; expanding $(j + \theta)^p$ yields $M_{j, p}$. In (5.1), substitute $v = x / G_{\mathrm{grid}}$ ($dv = dx / G_{\mathrm{grid}}$), write $\sigma_e = s_{e, u} / (G_{\mathrm{grid}} r_m)$ and $m_n = m_{n, u} / (G_{\mathrm{grid}} r_m)$, and expand $(s_{e, u} - r_m x)(m_{n, u} - s_{e, u} + r_m x) = s_{e, u}(m_{n, u} - s_{e, u}) + r_m(2 s_{e, u} - m_{n, u}) x - r_m^2 x^2$, then use $6 / (12 S G_{\mathrm{grid}}^3 r_m^2) = 1 / (2 S G_{\mathrm{grid}}^3 r_m^2)$. In (5.2), $6 (h_u / U_L) G_{\mathrm{grid}}^{-2} r_m^{-1} (s_{e, u} S_0' - r_m S_1') / (12 S)$ simplifies to the stated fraction. Finally, $3 \int_0^1 ((1 - \theta) v_j + \theta v_{j+1})^2\, d\theta = v_j^2 + v_j v_{j+1} + v_{j+1}^2$, and $\int_0^1 ((1 - \theta) v_j + \theta v_{j+1})\, d\theta = (v_j + v_{j+1})/2$.

(3) On $[0, m]$, $K_m(r) = 6 r (m - r) = \frac{3}{2} m^2 - 6(r - m/2)^2$ is strictly increasing on $[0, m/2]$ and strictly decreasing on $[m/2, m]$, and $K_m(r) = 0$ for $r \ge m$.

(4) Expanding $(1 - \theta) a^3 + \theta b^3 - x^3$ using $x - a = \theta(b - a)$ and $b - x = (1 - \theta)(b - a)$ gives
$$
\begin{aligned}
(1 - \theta)(a^3 - x^3) + \theta(b^3 - x^3)
&= \theta(1 - \theta)(b - a)\bigl[(b^2 + b x + x^2) - (a^2 + a x + x^2)\bigr] \\
&= \theta(1 - \theta)(b - a)^2 (a + b + x) \le \tfrac{1}{4} (b - a)^2 \cdot 3 b,
\end{aligned}
$$
since $\theta(1 - \theta) \le 1/4$ and $0 \le a \le x \le b$. $\square$

### 5.2. Certificate family of profiles

The certificate partitions $(0, 3/4]$ into contiguous half-open intervals: first *scaled bins* $(h_a, h_b]$ covering $(0, h_{\mathrm{sc}}]$ (with $h_a$ a multiple of $\Delta$ and $h_b$ a multiple of $2\Delta$), followed by *finite bins* $(h_{\mathrm{lo}}, h_{\mathrm{hi}}]$ covering $(h_{\mathrm{sc}}, 3/4]$.

**Scaled bins.** Each scaled bin $(h_a, h_b]$ specifies a rational $c_\beta$ and integers $\bar{n}_k \ge 0$ for $k_0 < k < K$ (with $\bar{n}_k := 0$ for $k \le k_0$ and $k \ge K$), defining the continuous piecewise-affine function $\bar{n}$ with $\bar{n}(\tau_k) = \bar{n}_k / S$ on $[0, T_{\mathrm{end}}]$ and $0$ outside. For every $h \in (h_a, h_b]$, set
$$
p_*(h) := 1 - \frac{h}{2}, \qquad
e_h(\sigma) := c_\beta \min\bigl(\sigma - (1 - h),\, 1 - \sigma\bigr)^2 \mathbf{1}_{(1 - h, 1)}(\sigma), \qquad
n_h(\sigma) := h^3 \bar{n}(\sigma), \qquad
d_h(\sigma) := 0.
$$

**Finite bins.** Each finite bin $(h_{\mathrm{lo}}, h_{\mathrm{hi}}]$ specifies an integer $p_u$ (allowing a sub-grid switch point without adding any knot to $n$, $e$, or $d$), a sub-bin count $q_{\mathrm{sub}} \ge 1$ (named `sub`) dividing $(h_{\mathrm{hi}} - h_{\mathrm{lo}}) U_L$, and nonnegative integer node arrays for $n, e, d$. Set $k_{\mathrm{in}} := \lceil (1 - h_{\mathrm{lo}}) / \Delta \rceil$, $k_{\mathrm{out}} := \lfloor (1 - h_{\mathrm{hi}}) / \Delta \rfloor$, $k_p := \lfloor p_u / r_m \rfloor$, and $p_{\mathrm{rem}} := p_u - k_p r_m \in \{0, \dots, r_m - 1\}$. For every $h \in (h_{\mathrm{lo}}, h_{\mathrm{hi}}]$, set $p_*(h) := p_u / U_L \in [\tau_{k_p}, \tau_{k_p + 1})$, let $n_h = n$ be continuous and piecewise affine with $n(\tau_k) = n_k / S$ ($n_k = 0$ for $k \le k_0$ and $k \ge K$), let $e_h = e$ be continuous and piecewise affine with $e(\tau_k) = e_k / S$ ($e_k = 0$ for $k \le k_{\mathrm{in}}$ and $k \ge G_{\mathrm{grid}}$), and let $d_h = d$ be the affine interpolant of $d_k / S$ ($k_0 \le k \le k_p$) on each $[\tau_k, \tau_{k+1})$ for $k_0 \le k < k_p$, and $0$ outside $[\tau_{k_0}, \tau_{k_p})$. (Since $1 - h < 1 - h_{\mathrm{lo}} \le \tau_{k_{\mathrm{in}}}$, $e_h$ vanishes outside $(1 - h, 1)$; and since $\tau_{k_p} \le p_*(h)$, $d_h$ vanishes on $[\tau_{k_p}, p_*(h))$ and outside $[\sigma_0, p_*(h))$.)

### 5.3. Verification proposition

**Proposition 5.2.** *Suppose `verify.py` accepts `cert.json` and outputs positive rational lower bounds $\varepsilon_{\mathrm{sc}} > 0$ (`min_scaled_active_slack`) and $\varepsilon_{\mathrm{fin}} > 0$ (`min_finite_active_slack`). Then:*
1. *The parameters, envelopes $\phi, \psi$, and profiles $(p_*(h), e_h, n_h, d_h)$ satisfy (3.1) and (A1)–(A5) for every $h \in (0, 3/4]$.*
2. *The selected prepended-cell bin yields $h_{\mathrm{pre}} \in (0, 3/4]$ and $C = p_*(h_{\mathrm{pre}})$ with $C - N_{\max} > 3/4$ and $C + E_{\max} < 1$.*
3. *Let $t \in [C, T_0 + C]$ satisfy $\tilde{G}(u) \le W(u)$ for all $u \in [C, t]$, and let $j, R_i(t)$ be as in Lemma 3.4. For every $i \ge 0$ such that, whenever $i \ge 1$, $h_i > h_{\mathrm{sc}}$, $\sigma_0 \le t - b_i < p_*(h_i)$, and $\tilde{s}_i < b_i + \sigma_0$, we have $\eta(\tilde{s}_i) = 0$:*
   - *if $i \ne j$, then $R_i(t) \le 0$;*
   - *if $i = j$, then $R_j(t) \le -\varepsilon_{\mathrm{sc}} h_j^3 < 0$ when $h_j \le h_{\mathrm{sc}}$, and $R_j(t) \le -\varepsilon_{\mathrm{fin}} < 0$ when $h_j > h_{\mathrm{sc}}$.*

*Proof.* First note the common concavity principle on any grid cell $[\tau_k, \tau_{k+1}]$ ($k_0 \le k < K$). For any fixed $m_n \ge 0$, set $j_{\mathrm{lo}} := \max(k_0, k + 1 - \lfloor m_n / \Delta \rfloor)$. Then $\tau_{k+1} - \tau_{j_{\mathrm{lo}}} \le m_n$, so for all $\sigma \in [\tau_k, \tau_{k+1}]$ and $v \in [\tau_{j_{\mathrm{lo}}}, \tau_k]$, we have $0 \le \sigma - v \le m_n$ and hence $K_{m_n}(\sigma - v) = 6(\sigma - v)(m_n - \sigma + v)$. Since $n_h \ge 0$ and $K_{m_n} \ge 0$,
$$
\mathcal{N}_h(\sigma; m_n) \ge \underline{\mathcal{N}}_k(\sigma; m_n) := \int_{\tau_{j_{\mathrm{lo}}}}^{\tau_k} 6(\sigma - v)(m_n - \sigma + v) n_h(v)\, dv.
$$
As a function of $\sigma$, $\underline{\mathcal{N}}_k(\cdot; m_n)$ has second derivative $-12 \int_{\tau_{j_{\mathrm{lo}}}}^{\tau_k} n_h(v)\, dv \le 0$, so it is concave on $[\tau_k, \tau_{k+1}]$. Similarly, when $m_n(\sigma) = \sigma + \gamma - N_{\max}/2$ with $\gamma \ge 0$ (used below for $\gamma = h_a$ and $\gamma = 0$), every $v \in [\tau_{k_0}, \tau_k]$ satisfies $v \ge \sigma_0 = N_{\max}$, so $m_n(\sigma) - (\sigma - v) = v + \gamma - N_{\max}/2 \ge N_{\max}/2 > 0$; thus
$$
\mathcal{N}_h(\sigma; m_n(\sigma)) \ge \int_{\tau_{k_0}}^{\tau_k} 6(\sigma - v)\bigl(v + \gamma - \tfrac{1}{2} N_{\max}\bigr) n_h(v)\, dv,
$$
which is *affine* in $\sigma$ on $[\tau_k, \tau_{k+1}]$. Likewise, for $h \ge h_a$ and $\sigma \in [\tau_k, \tau_{k+1})$ ($k_0 \le k \le k_p$), $\mathcal{D}_h(\sigma) \ge 6 h_a \int_{\tau_{k_0}}^{\tau_k} (\sigma - v) d_h(v)\, dv$, which is affine in $\sigma$. Note that `verify.py` evaluates these integrals at the endpoints $\sigma_e$ of any subinterval $[\sigma_a, \sigma_b] \subset [\tau_k, \tau_{k+1}]$ via (5.1) and (5.2) (`kn_exact_floor_q` on grid nodes and `kn_exact_u_floor_q` at general $s_{e, u} / U_L$, using $P_p[k] - P_p[k_0]$ in (5.2), which excludes the spurious cell $[k_0 - 1, k_0]$ when $d_{k_0} > 0$; for $k = k_p$, $d_h$ differs from its continuous affine interpolant on $[\tau_{k_0}, \tau_{k_p}]$ only at the single point $\tau_{k_p}$) and rounds downward to a multiple of $1/Q_{\mathrm{sc}}$. Also $\beta''(m) = 3 m^2 \ge 0$, so $-\beta$ is concave on $\mathbb{R}$. Hence whenever a lower bound $\Phi(\sigma)$ on $-R_i(t)$ (for $\sigma \in [\sigma_a, \sigma_b) \subset [\tau_k, \tau_{k+1})$, extending $d_h$ continuously to the right endpoint $\tau_{k+1}$ by $d_{k+1}/S$ when $k = k_p - 1$) is a sum of concave, affine, and constant terms on $[\sigma_a, \sigma_b]$, we have $\Phi(\sigma) \ge \min(\Phi(\sigma_a), \Phi(\sigma_b))$ for all $\sigma \in [\sigma_a, \sigma_b]$.

Also note the far-tail case $\sigma \ge T_{\mathrm{end}}$ (for any $h \in (0, 3/4]$, necessarily $i < j$): $n_h(\sigma) = 0$, and for every $v \in [1 - h, 1]$, $\bar{m} - \sigma + v \le m_{\max} - T_{\mathrm{end}} + 1 \le -E_{\max} \le -e_h(v)$, so $\mathcal{E}_h(\sigma; \bar{m}) = 0$ and $R_i(t) = -\mathcal{N}_h(\sigma; \bar{m}_n) \le 0$. And for $i > j$ with $\sigma < \sigma_0$, $R_i(t) = 0$ by definition. Note also that whenever $\sigma = t - b_i < p_*(h_i)$, we have $i \ge 1$ (since $t - b_0 = t \ge C = p_*(h_0)$), so Lemmas 4.2 and 4.3 apply.

*(1) and (2): Parameters, axioms, and shift.* The program checks the parameter inequalities, exact contiguous coverage of $(0, 3/4]$ (with `H_MAX_U = 750000 = (3/4) U_L`), and (3.1) in exact integer arithmetic. It also checks $h_{\mathrm{pre}} = h_{\mathrm{hi}}$ of `finite_bins[pre_bin_idx]` (so $h_{\mathrm{pre}} \in (h_{\mathrm{lo}}, h_{\mathrm{hi}}]$ and $p_*(h_{\mathrm{pre}}) = p_u / U_L = C$), $C - N_{\max} > 3/4$, and $C + E_{\max} < 1$.

For a *scaled bin* $(h_a, h_b]$ and $h \in (h_a, h_b]$: the program checks $1 - h_b/2 \ge m_0 > N_{\max} > N_{\max}/2$ and $1 + h_b/2 \le m_{\max}$, giving (A1). Since $\max e_h = c_\beta h^2 / 4 \le c_\beta h_b^2 / 4 \le E_{\max}$ (checked in exact `Fraction` arithmetic), (A2) holds; (A5) is immediate from $d_h \equiv 0$. For (A3), if $h_a = 0$, write $k_{h_b} := h_b / \Delta$: for $\sigma \in [\tau_k, \tau_{k+1}]$, $[\sigma, \sigma + h] \subset [\tau_k, \tau_{k + 1 + k_{h_b}}]$, and the program checks $\phi_r / S \ge h_b^2 \max(\bar{n}_k, \bar{n}_{k+1}) / S$ for $k \le r \le k + k_{h_b}$, so $\int_\sigma^{\sigma + h} \phi \ge h \cdot h_b^2 \bar{n}(\sigma) \ge h^3 \bar{n}(\sigma)$. If $h_a > 0$, $h_a = k_{h_a} \Delta$ is a multiple of $\Delta$, so by Lemma 5.1(1) checking $h_b^3 \bar{n}(\tau_k) \le \int_{\tau_k}^{\tau_k + h_a} \phi$ at $k_0 < k < K$ (with $\bar{n}(\tau_{k_0}) = \bar{n}(\tau_K) = 0$) gives $h^3 \bar{n}(\sigma) \le h_b^3 \bar{n}(\sigma) \le \int_\sigma^{\sigma + h_a} \phi \le \int_\sigma^{\sigma + h} \phi$ on $[\sigma_0, T_{\mathrm{end}}]$. For (A4), outside $\{1 - h, 1 - h/2, 1\}$ we have $e_h'(\sigma) \le c_\beta h \mathbf{1}_{(1 - h, 1)}(\sigma) \le c_\beta h_b \mathbf{1}_{(1 - h, 1)}(\sigma)$ (since $e_h'(\sigma) = 2 c_\beta (\sigma - (1 - h)) \le c_\beta h$ on $(1 - h, 1 - h/2)$ and $e_h' \le 0$ elsewhere), and the program checks $c_\beta h_b \le f_{\mathrm{sl}}$. On each $(\tau_k, \tau_{k+1})$, if $\bar{n}_k \le \bar{n}_{k+1}$, then $-n_h' \le 0$, so $f_h' \le e_h' \le f_{\mathrm{sl}} \mathbf{1}_{(1 - h, 1)}$. If $\bar{n}_k > \bar{n}_{k+1}$, put $\delta_k := (\bar{n}_k - \bar{n}_{k+1}) G_{\mathrm{grid}} / S = -\bar{n}'(\sigma) > 0$: when $h_a > 0$ and $\tau_k \ge 1 - h_a$, $\tau_{k+1} \le 1$, we have $(\tau_k, \tau_{k+1}) \subset (1 - h, 1)$ and the program checks $h_b^3 \delta_k \le f_{\mathrm{sl}} - c_\beta h_b$, giving $f_h' \le f_{\mathrm{sl}}$; otherwise it checks $\psi_r / S \ge h_b^2 \delta_k$ for $k \le r \le k + k_{h_b}$ (if $h_a = 0$) or $h_b^3 \delta_k \le \int_{\tau_{k_e}}^{\tau_{k_e} + h_a} \psi$ for $k_e \in \{k, k + 1\}$ (if $h_a > 0$), yielding $-n_h'(\sigma) \le \int_\sigma^{\sigma + h} \psi$ by Lemma 5.1(1) and hence $f_h' \le f_{\mathrm{sl}} \mathbf{1}_{(1 - h, 1)} + \int_\sigma^{\sigma + h} \psi$.

For a *finite bin* $(h_{\mathrm{lo}}, h_{\mathrm{hi}}]$ and $h \in (h_{\mathrm{lo}}, h_{\mathrm{hi}}]$: the program checks $k_0 < k_{\mathrm{out}} \le k_{\mathrm{in}} < k_p < G_{\mathrm{grid}}$, $p_u < U_L$, $p_*(h) \ge N_{\max}/2$, and $p_*(h) + h_{\mathrm{hi}} \le m_{\max}$, giving (A1) (since $1 - h < 1 - h_{\mathrm{lo}} \le \tau_{k_{\mathrm{in}}} < \tau_{k_p} \le p_*(h) < 1$). The node bounds $0 \le e_k / S \le E_{\max}$ and $0 \le d_k / S \le h_{\mathrm{lo}} / 2 < h / 2$ give (A2) and (A5). By Lemma 5.1(1), `check_pwl_env` verifies $n(\sigma) \le \int_\sigma^{\sigma + h_{\mathrm{lo}}} \phi \le \int_\sigma^{\sigma + h} \phi$ at every node and (when $\varrho > 0$) every interior knot $\tau_k + (\Delta - \varrho)$, proving (A3). For (A4): on $(\tau_k, \tau_{k+1})$ with $k_0 \le k < k_{\mathrm{in}}$, $e \equiv 0$ and $n_k \le n_{k+1}$, so $f_h' \le 0$; with $k_{\mathrm{in}} \le k < G_{\mathrm{grid}}$, $(\tau_k, \tau_{k+1}) \subset (1 - h, 1)$ and $(e_{k+1} - n_{k+1}) - (e_k - n_k) \le \lfloor f_{\mathrm{sl}} S / G_{\mathrm{grid}} \rfloor$, so $f_h' \le f_{\mathrm{sl}}$; with $G_{\mathrm{grid}} \le k < K$, $e \equiv 0$ and `check_const_env` verifies $(n_k - n_{k+1}) G_{\mathrm{grid}} / S \le \int_\sigma^{\sigma + h_{\mathrm{lo}}} \psi \le \int_\sigma^{\sigma + h} \psi$ at the $2$ or $3$ knots of Lemma 5.1(1).

*(3a) Residuals for scaled bins.* Let $h = h_i \in (h_a, h_b]$ and $\sigma = t - b_i \in [\tau_k, \tau_{k+1})$ with $k_0 \le k < K$. Put $k_{\mathrm{in}, b} := G_{\mathrm{grid}} - h_b / \Delta$ and $k_{p, b} := G_{\mathrm{grid}} - h_b / (2\Delta)$, so $\tau_{k_{\mathrm{in}, b}} = 1 - h_b \le 1 - h$ and $\tau_{k_{p, b}} = 1 - h_b/2 \le p_*(h)$. Let $e_{\mathrm{own}} := \lceil U_L c_\beta h_b^2 / 4 \rceil / U_L \ge \max e_h$. For any $m' \le m_b$ and $\sigma \in [\tau_k, \tau_{k+1}]$, substituting $v = 1 - \tau h$ ($\tau \in [0, 1]$) in $\mathcal{E}_h(\sigma; m')$ gives $r = \sigma - v = \sigma - 1 + \tau h$ and $e_h(v) = c_\beta h^2 \min(\tau, 1 - \tau)^2$. Splitting $[0, 1]$ into $[q/Q_\tau, (q+1)/Q_\tau]$ ($0 \le q < Q_\tau = 10$; note $Q_\tau$ is even, so $\min(\tau, 1 - \tau)$ is $\tau$ for $q < 5$ and $1 - \tau$ for $q \ge 5$), for $r \ge 0$ we have $r \in [r_1, r_2]$ with $r_1 := \max(0, \tau_k - 1 + q h_a / Q_\tau)$ and $r_2 := \tau_{k+1} - 1 + (q + 1) h_b / Q_\tau$. Since $3 r (2 e_h (m' - r)_+ + e_h^2 \mathbf{1}_{r < m' + e_h}) \le e_h [K_{m_b}(r) + 3 r e_{\mathrm{own}} \mathbf{1}_{r < m_b + e_{\mathrm{own}}}]$, Lemma 5.1(3) shows that $h^{-3} \mathcal{E}_h(\sigma; m') \le \overline{P}_k(m_b)$, the upward-rounded sum `p_q / Q_SC` computed in `verify.py` (with $\overline{P}_k(m_b) = 0$ when $k < k_{\mathrm{in}, b}$).

For $k < k_{p, b}$, $\sigma < p_*(h)$, so Lemma 4.3 gives $h^{-3} L_i^{\mathrm{eff}}(t) \ge (\sigma - \sigma_0)/M + h_a / (4 M^2)$, which is affine in $\sigma$; for $k_{p, b} \le k < G_{\mathrm{grid}}$ and $\sigma < p_*(h)$, we simply use $L_i^{\mathrm{eff}}(t) \ge 0$. Now check the three regimes:
- *Active ($i = j$, $\sigma \in [1 - h, 1)$):* Then $k_{\mathrm{in}, b} \le k < G_{\mathrm{grid}}$. Write $m = 1 + z$: if $\sigma < 1 - h/2$, then $z = \sigma - (1 - h) \in [0, h/2)$; if $\sigma \ge 1 - h/2$, then $z = -(1 - \sigma) \in [-h/2, 0)$. In both cases $|z| = \min(\sigma - (1 - h), 1 - \sigma) \le h_b/2$, $z \le h_b/2$, and $m \in [1 - h/2, 1 + h/2) \subset [m_0, 1 + h_b/2)$ (so $\bar{m} = m$ and $\mathrm{pay}_0(m) = 0$). Using the identity $\beta(1 + z) = z^2(\frac{3}{2} + z + \frac{z^2}{4})$ and the checked bound $c_\beta \ge \frac{3}{2} + \frac{h_b}{2} + \frac{h_b^2}{16}$, we get $\beta(m) \le c_\beta z^2 = e_h(\sigma)$. Pick a subinterval $[m_a, m_b]$ containing $m$ with $m_a < 1 + h_b/2$ (which exists because $m_0 \le m < 1 + h_b/2 \le m_{\max}$). Since $\mathcal{N}_h(\sigma; m - N_{\max}/2) \ge \mathcal{N}_h(\sigma; m_a - N_{\max}/2)$ and $h^{-3} \mathcal{E}_h(\sigma; m) \le \overline{P}_k(m_b)$, the checked endpoint inequalities and concavity give $-h^{-3} R_j(t) \ge \varepsilon_{\mathrm{sc}} > 0$.
- *Pre-active inactive ($i > j$, $\sigma \in [\sigma_0, 1 - h)$):* Here $\mathcal{E}_h(\sigma; \bar{m}) = 0$ and $\bar{m} \ge m_0$, so $\mathcal{N}_h(\sigma; \bar{m}_n) \ge \mathcal{N}_h(\sigma; m_{n,0})$. If $k < k_{\mathrm{in}, b}$, the program checks $(m_a, m_b) = (m_0, m_0)$ with $\overline{P}_k = 0$, giving $-h^{-3} R_i(t) \ge 0$. If $k_{\mathrm{in}, b} \le k < G_{\mathrm{grid}}$ (i.e., $\sigma \in [1 - h_b, 1 - h)$), the first pair $[m_0, m_0 + \delta_m]$ satisfies $m_0 \le 1 < 1 + h_b/2$ and is therefore checked in `act_m_pairs`; since $\overline{P}_k(m_0 + \delta_m) \ge 0$, dropping $-\overline{P}_k$ gives $-h^{-3} R_i(t) \ge \varepsilon_{\mathrm{sc}} > 0$.
- *Post-active inactive ($i < j$, $\sigma \in [1, T_{\mathrm{end}})$):* Pick $[m_a, m_b]$ containing $\bar{m} \in [m_0, m_{\max}]$. The program checks all $[m_a, m_b]$ for $G_{\mathrm{grid}} \le k < K$, giving $-h^{-3} R_i(t) \ge 0$.

*(3b) Residuals for finite bins.* Let $h = h_i \in (h_{\mathrm{lo}}, h_{\mathrm{hi}}]$ and $\sigma = t - b_i \in [\tau_k, \tau_{k+1})$ with $k_0 \le k < K$. First, for any $m' \le m_e$, in $\mathcal{E}_h(\sigma; m')$ only cells $j' \in [k_{\mathrm{in}}, \min(k, G_{\mathrm{grid}} - 1)]$ can contribute. On $v \in [\tau_{j'}, \min(\sigma, \tau_{j'+1})]$, $r = \sigma - v$ lies in $[r_1, r_2]$ with $r_1 := \max(0, k - j' - 1)\Delta$ and $r_2 := (k - j' + 1)\Delta$, and $e(v) \le e_{\mathrm{own}, j'} := \lceil \max(e_{j'}, e_{j'+1}) U_L / S \rceil / U_L$. By Lemma 5.1(2)–(3),
$$
\mathcal{E}_h(\sigma; m') \le \sum_{j' = k_{\mathrm{in}}}^{\min(k, G_{\mathrm{grid}} - 1)}
\Bigl[\Bigl(\max_{r \in [r_1, r_2]} K_{m_e}(r)\Bigr) \frac{e_{j'} + e_{j'+1}}{2 S G_{\mathrm{grid}}}
+ \mathbf{1}_{r_1 < m_e + e_{\mathrm{own}, j'}} \min(r_2, m_e + e_{\mathrm{own}, j'}) \frac{e_{j'}^2 + e_{j'} e_{j'+1} + e_{j'+1}^2}{S^2 G_{\mathrm{grid}}}\Bigr],
$$
whose upward-rounded value is `ke_ceil_q(k, me_u) / Q_SC`. (Also, since $p_*(h) < 1$, we have $p_*(h) - \sigma_0 < 1$, so the pruned list $\mathcal{L}(h_a)$ computes $L_{\mathrm{lb}}(\cdot; h_a)$ accurately on $[\sigma_0, p_*(h)]$, via `eval_l_nodes` at grid nodes and `eval_l_at_u` at $p_*(h)$. When $p_{\mathrm{rem}} > 0$, $(n - e)(p_*(h)) = \bigl((r_m - p_{\mathrm{rem}})(n_{k_p} - e_{k_p}) + p_{\mathrm{rem}}(n_{k_p + 1} - e_{k_p + 1})\bigr)/(r_m S)$, which `verify.py` rounds upward to `ne_p_q / Q_SC`.) Now check the four regimes:
- *Pre-active inactive ($i > j$, $\sigma \in [\sigma_0, 1 - h)$):* Since $1 - h < 1 - h_{\mathrm{lo}} \le \tau_{k_{\mathrm{in}}}$, we have $k_0 \le k < k_{\mathrm{in}}$. Here $\bar{m}_n \ge m_{n,0}$, $h > h_{\mathrm{lo}}$, and Lemma 4.2 gives $L_i^{\mathrm{eff}}(t) \ge L_{\mathrm{lb}}(\sigma; h_{\mathrm{lo}})$ (concave). Using $\underline{\mathcal{N}}_k(\sigma; m_{n,0})$ (concave) and the affine lower bound on $\mathcal{D}_h$ with $h_{\mathrm{lo}}$, the checked endpoint inequalities at $k_e \in \{k, k + 1\}$ yield $R_i(t) \le 0$.
- *Active, $c = a_j$ ($i = j$, $\sigma \in [1 - h, p_*(h))$):* Choose the sub-bin $[h_a, h_b] \subset [h_{\mathrm{lo}}, h_{\mathrm{hi}}]$ (of width $(h_{\mathrm{hi}} - h_{\mathrm{lo}}) / q_{\mathrm{sub}}$) containing $h$. Here $m = \sigma + h \in [1, \sigma + h_b]$; because $\beta'(y) = y^3 - 1 \ge 0$ for all $y \ge 1$, we have $\beta(m) \le \beta(\sigma + h_b)$ (and $-\beta(\sigma + h_b)$ is concave on all of $\mathbb{R}$). Using $m - N_{\max}/2 \ge \sigma + h_a - N_{\max}/2$ (affine lower bound on $\mathcal{N}_h$), $h \ge h_a$ in $\mathcal{D}_h$ (affine), and $L_j^{\mathrm{eff}}(t) \ge L_{\mathrm{lb}}(\sigma; h_a)$ (concave, by Lemma 4.2): if $\sigma < \tau_{k_p}$, then $k_{\mathrm{start}} := \lfloor (1 - h_b)/\Delta \rfloor \le k < k_p$ and $m \le \tau_{k+1} + h_b =: m_e$, and the checked endpoints $\tau_k, \tau_{k+1}$ yield $-R_j(t) \ge \varepsilon_{\mathrm{fin}} > 0$; if $p_{\mathrm{rem}} > 0$ and $\sigma \in [\tau_{k_p}, p_*(h))$, then $k = k_p$, $d_h(\sigma) = 0$, $m \le p_*(h) + h_b =: m_e$ (so $\mathcal{E}_h(\sigma; m) \le$ `ke_ceil_q(k_p, p_u + hb) / Q_SC` since $\sigma \in [\tau_{k_p}, \tau_{k_p + 1}]$), and the checked endpoints $\tau_{k_p}$ and $p_*(h)$ yield $-R_j(t) \ge \varepsilon_{\mathrm{fin}} > 0$.
- *Active, $c = b_j$ ($i = j$, $\sigma \in [p_*(h), 1)$):* Here $k_p \le k < G_{\mathrm{grid}}$, $\sigma \in [\sigma_a, \tau_{k+1})$ with $\sigma_a := p_*(h)$ if $k = k_p$ and $\sigma_a := \tau_k$ otherwise, and $m = \sigma \le \tau_{k+1} =: m_e$. Since $m_0 = \tau_{k_{m_0}}$ is a grid point, if $k < k_{m_0}$, then $m < m_0$, $\bar{m}_n = m_{n,0}$, and applying Lemma 5.1(4) with $a = \sigma_a - N_{\max}/2 \ge 0$ and $b = \tau_{k+1} - N_{\max}/2$ (noting $0 < b - a \le \Delta$) gives, for $\sigma = (1 - \theta)\sigma_a + \theta \tau_{k+1}$,
  $$
  \mathrm{pay}_0(\sigma) \le (1 - \theta)\mathrm{pay}_0(\sigma_a) + \theta \mathrm{pay}_0(\tau_{k+1}) + \frac{3}{4} N_\phi b \Delta^2,
  $$
  which is affine in $\sigma$; combining with $\underline{\mathcal{N}}_k(\sigma; m_{n,0})$ (concave) and $-\beta(\sigma)$ (concave), the checked endpoints $\sigma_a, \tau_{k+1}$ yield $-R_j(t) \ge \varepsilon_{\mathrm{fin}} > 0$. If $k \ge k_{m_0}$, then $m \ge m_0$, $\mathrm{pay}_0(m) = 0$, and $\bar{m}_n = \sigma - N_{\max}/2$ (affine lower bound on $\mathcal{N}_h$); the checked endpoints $\sigma_a, \tau_{k+1}$ again yield $-R_j(t) \ge \varepsilon_{\mathrm{fin}} > 0$.
- *Post-active inactive ($i < j$, $\sigma \in [1, T_{\mathrm{end}})$):* Pick $[m_a, m_b]$ containing $\bar{m} \in [m_0, m_{\max}]$. If $n_k = n_{k+1} = 0$ and `ke_ceil_q(k, mb_u) = 0`, then $n(\sigma) = 0$ and $\mathcal{E}_h(\sigma; \bar{m}) = 0$, so $R_i(t) = -\mathcal{N}_h(\sigma; \bar{m}_n) \le 0$. Otherwise the checked endpoint inequalities with $\underline{\mathcal{N}}_k(\sigma; m_a - N_{\max}/2)$ yield $R_i(t) \le 0$. $\square$

---

## 6. Proofs of Theorem 1.1, Corollary 1.2, and Proposition 1.3

**Lemma 6.1 (Volterra–Gronwall).** *Let $T_1 \ge C$, let $L \ge 0$, and let $\eta : [C, T_1] \to [0, \infty)$ be bounded and Borel-measurable. If*
$$
\eta(t) \le L \int_C^t (t - u) \eta(u)\, du \qquad \text{for all } t \in [C, T_1],
$$
*then $\eta(t) = 0$ for all $t \in [C, T_1]$.*

*Proof.* Let $B := \sup_{t \in [C, T_1]} \eta(t) < \infty$. We show by induction on $r \ge 0$ that $\eta(t) \le B L^r (t - C)^{2r} / (2r)!$ for all $t \in [C, T_1]$. The case $r = 0$ holds by definition of $B$. Assuming the bound for $r$, substituting $v = u - C$ and setting $y = t - C \ge 0$ gives
$$
\eta(t) \le \frac{B L^{r+1}}{(2r)!} \int_0^y (y - v) v^{2r}\, dv
= \frac{B L^{r+1}}{(2r)!} \Bigl(\frac{y^{2r+2}}{2r + 1} - \frac{y^{2r+2}}{2r + 2}\Bigr)
= \frac{B L^{r+1} y^{2r+2}}{(2r + 2)!}.
$$
Letting $r \to \infty$ gives $\eta(t) \le 0$, hence $\eta(t) = 0$, for every $t \in [C, T_1]$. $\square$

*Proof of Theorem 1.1.* Fix any $T_0 \ge 0$ and construct the extended ladder, shifted functions $\tilde{G}, \tilde{Q}$, and certified barrier of Proposition 5.2 (whose verification is reported in Section 7, giving $C = 41/50$, $E_{\max} = 3/50$, $N_{\max} = 3/50$, and $C + E_{\max} = 22/25 < 1$).

We claim that $\tilde{G}(t) < W(t)$ for all $t \in [C, T_0 + C]$. Suppose for contradiction that the set $\mathcal{T} := \{t \in [C, T_0 + C] : \tilde{G}(t) \ge W(t)\}$ is nonempty, and put $t_* := \inf \mathcal{T}$. At $t = C$, Lemma 2.1(2), (3.3), and Proposition 5.2(2) give $\tilde{G}(C) = 3/4 < C - N_{\max} \le W(C)$. Both $\tilde{G}$ and $W$ are continuous on $[C, T_0 + C]$ (Lemmas 2.1 and 3.1), so $t_* > C$, $\tilde{G}(t_*) = W(t_*)$, and $\tilde{G}(u) \le W(u)$ for all $u \in [C, t_*]$.

Let $L := 6 \tilde{Q}(t_*) \ge 0$, and let $P_* := \max(\{0\} \cup \{k \le P : \tilde{s}_k \le t_*\})$, so that $C \le \tilde{s}_1 \le \cdots \le \tilde{s}_{P_*} \le t_*$ and $\tilde{s}_i > t_*$ for all $i > P_*$.

We prove by induction on $k \in \{0, 1, \dots, P_*\}$ that $\eta(\tilde{s}_r) = 0$ for all $1 \le r \le k$. The base case $k = 0$ is vacuous. Assume the claim holds for $k - 1$ (where $1 \le k \le P_*$), and consider any $t \in [C, \tilde{s}_k]$. We verify the hypothesis of Proposition 5.2(3) for every $i \ge 1$ with $\sigma_0 \le t - b_i < p_*(h_i)$ and $\tilde{s}_i < b_i + \sigma_0$:
- if $i \le k - 1$, then $\eta(\tilde{s}_i) = 0$ by the induction hypothesis;
- if $i \ge k$, then $\tilde{s}_i \ge \tilde{s}_k \ge t \ge b_i + \sigma_0$, so $\tilde{s}_i < b_i + \sigma_0$ cannot occur.

Hence Proposition 5.2(3) gives $R_i(t) \le 0$ for all $i \ge 0$. By Lemma 3.4 and $\tilde{Q}(t) \le \tilde{Q}(t_*)$,
$$
\tilde{G}(t) - W(t) + \tilde{D}(t) \le L \int_C^t (t - u) \eta(u)\, du.
$$
Since the right-hand side is nonnegative, taking positive parts yields $\eta(t) \le L \int_C^t (t - u) \eta(u)\, du$ for all $t \in [C, \tilde{s}_k]$. Lemma 6.1 gives $\eta \equiv 0$ on $[C, \tilde{s}_k]$, and in particular $\eta(\tilde{s}_k) = 0$. This completes the induction.

Now consider any $t \in [C, t_*]$. For every $i \ge 1$ with $t \ge b_i + \sigma_0$ and $\tilde{s}_i < b_i + \sigma_0$, we have $\tilde{s}_i < t \le t_*$, so $i \le P_*$ and hence $\eta(\tilde{s}_i) = 0$. Therefore Proposition 5.2(3) applies to all $i \ge 0$ at every $t \in [C, t_*]$. In particular, $\eta(t) \le L \int_C^t (t - u) \eta(u)\, du$ on $[C, t_*]$, so Lemma 6.1 yields $\eta \equiv 0$ on $[C, t_*]$. Applying Lemma 3.4 and Proposition 5.2(3) once more at $t = t_*$ (with active index $j = j(t_*)$) gives
$$
\tilde{G}(t_*) - W(t_*) \le \tilde{G}(t_*) - W(t_*) + \tilde{D}(t_*) \le R_j(t_*) < 0,
$$
since $\tilde{D}(t_*) \ge 0$, $R_i(t_*) \le 0$ for all $i \ne j$, and $R_j(t_*) < 0$. This contradicts $\tilde{G}(t_*) = W(t_*)$.

Thus $\tilde{G}(T_0 + C) < W(T_0 + C)$. By Lemma 2.1(2) and (3.3),
$$
Q(T_0) \le G(T_0) = \tilde{G}(T_0 + C) < W(T_0 + C) \le T_0 + C + E_{\max} = T_0 + 22/25 < T_0 + 1.
$$
Since $T_0 \ge 0$ was arbitrary, (1.4) holds. Dividing by $t > 0$ and letting $t \to \infty$ gives (1.5). $\square$

*Proof of Corollary 1.2.* (1) Fix $t_0 \ge 0$, and put $I_0 := \{i : s_i < t_0\}$ (finite by local finiteness) and $I_1 := \{i : s_i \ge t_0\}$. For $\tau \ge 0$, set
$$
V_{\mathrm{eff}}(\tau) := V(t_0 + \tau) - \sum_{i \in I_0} h_i \bigl(1 - x_i(t_0 + \tau)\bigr)_+.
$$
Then $V_{\mathrm{eff}}$ is Lebesgue measurable, satisfies $V_{\mathrm{eff}}(\tau) \le V(t_0 + \tau) \le 3/4$, and satisfies
$$
V_{\mathrm{eff}}(\tau) = F(t_0 + \tau) + \sum_{i \in I_1 :\, s_i \le t_0 + \tau} h_i \bigl(1 - x_i(t_0 + \tau)\bigr)_+ \ge F(t_0 + \tau) \ge 0.
$$
Re-indexing $I_1$ in increasing order with launch times $s_i - t_0 \ge 0$, charges $h_i$, and trajectories $y_i(\tau) := x_i(t_0 + \tau)$ ($\tau \ge s_i - t_0$), note that for every $i \in I_1$ and every $j > i$ we have $s_j \ge s_i \ge t_0$, so $j \in I_1$. The resulting cathode field at time $\tau$ is $F(t_0 + \tau) \ge 0$, and changing variables by $t_0$ in (1.2) shows that the shifted train is admissible under $V_{\mathrm{eff}}$. Applying Theorem 1.1 at $\tau = t - t_0 \ge 0$ yields $\sum_{t_0 \le s_i \le t} h_i < (t - t_0) + 22/25 < (t - t_0) + 1$.

(2) Fix $t \ge 0$. By Lemma 2.1(1), $x_i(t) \ge 0$ for every $i$ with $s_i \le t$, so $\mathbf{1}_{x_i(t) \ge 1} \le \min(x_i(t), 1)$. Thus $Q_{\mathrm{col}}(t) \le \sum_{s_i \le t} h_i \min(x_i(t), 1) = G(t) - \frac{3}{4} < t + 13/100 < t + 1$ by (1.4). Since $V(0) \ge 0$, Lemma 2.1(2) and (1.4) give $Q_{\mathrm{circ}}(t) = F(t) + Q(t) - V(0) \le G(t) < t + 22/25 < t + 1$.

(3) Divide the bounds in (2) by $t > 0$ and the bound in (1) (with $t = t_0 + \tau$) by $\tau > 0$, take the supremum over $t_0 \ge 0$, and let $t, \tau \to \infty$. $\square$

*Proof of Proposition 1.3.* Fix $\lambda \in (0, 1)$, choose $\tau \in \bigl(0, \frac{1 - \lambda^{2/3}}{2 \lambda}\bigr)$, and set $h := \lambda \tau > 0$, $s_k := (k - 1)\tau$ for $k \ge 1$, and $V \equiv 3/4$. On each interval $[s_k, s_{k+1}]$, writing (1.1) as a first-order system for $(x_1, \dots, x_k, \dot{x}_1, \dots, \dot{x}_k)$ gives an autonomous ODE whose right-hand side is globally Lipschitz (since $x \mapsto (1 - x)_+$ is $1$-Lipschitz). Applying Picard–Lindelöf inductively on $[s_k, s_{k+1}]$ (with $x_k(s_k) = \dot{x}_k(s_k) = 0$ and $(x_i, \dot{x}_i)$ carried continuously across $s_k$ for $i < k$) yields a unique global solution of (1.1)–(1.2) on $[0, \infty)$. The resulting field $F$ is continuous on each $[s_k, s_{k+1})$, hence right-continuous on $[0, \infty)$.

Suppose for contradiction that $\{t \ge 0 : F(t) \le 0\}$ is nonempty, and let $t_*$ be its infimum. By right-continuity, $F(t_*) \le 0$, while $F(u) > 0$ for all $u \in [0, t_*)$. For every $k$ with $s_k \le t_*$ and every $u \in [s_k, t_*)$, put $r := u - s_k \ge 0$. Exactly $\lfloor r / \tau \rfloor$ indices $j > k$ satisfy $s_j \le u$. Since $\lfloor r / \tau \rfloor + \frac{1}{2} > \max(0, r / \tau - \frac{1}{2}) = (r - \tau/2)_+ / \tau$ and $F(u) > 0$, the integrand in (1.2) exceeds $6 \lambda (u - s_k - \tau/2)_+$. Integrating twice from $s_k$ to $t_*$ gives $x_k(t_*) \ge \lambda (t_* - s_k - \tau/2)_+^3$ (which also holds when $s_k = t_*$).

Set $g(r) := \bigl(1 - \lambda (r - \tau/2)_+^3\bigr)_+$ for $r \ge 0$; then $g$ is nonincreasing with $g(0) = 1$. Writing $K_* := \lfloor t_* / \tau \rfloor$ and $\theta := t_* - K_* \tau \in [0, \tau)$, and re-indexing by $q = K_* + 1 - k$,
$$
\sum_{k=1}^{K_* + 1} h (1 - x_k(t_*))_+
\le \lambda \sum_{q=0}^{K_*} \tau g(\theta + q \tau)
\le \lambda \tau g(0) + \lambda \sum_{q=1}^{K_*} \int_{(q-1)\tau}^{q\tau} g(r)\, dr
\le \lambda \tau + \lambda \int_0^\infty g(r)\, dr.
$$
Since $\int_0^\infty g(r)\, dr = \frac{\tau}{2} + \int_0^{\lambda^{-1/3}} (1 - \lambda u^3)\, du = \frac{\tau}{2} + \frac{3}{4} \lambda^{-1/3}$, we obtain
$$
F(t_*) \ge \frac{3}{4} - \frac{3}{4} \lambda^{2/3} - \frac{3}{2} \lambda \tau > 0
$$
by the choice of $\tau$, contradicting $F(t_*) \le 0$. Thus $F(t) > 0$ for all $t \ge 0$. Finally, for all $t > 0$, $\lambda t < Q(t) = \lambda \tau (\lfloor t / \tau \rfloor + 1) \le \lambda (t + \tau)$, so $\lim_{t \to \infty} Q(t)/t = \lambda$. $\square$

---

## 7. Computational verification

The bundled certificate `cert.json` (522,756 bytes, SHA-256 `0d6b44f246eb15a5c80cbeaf8c9aa46e09cb3410158d3cd0a7a7edca4f8e4f79`) was constructed offline by linear programming (SciPy/HiGHS) with monotone pointwise growth of the envelopes $\phi, \psi$ (while reserving the full cap $N_{\max}$ in $\mathrm{pay}_0$ during generation so that earlier bins remain valid). The proof does not rely on the LP solver: the standalone script `verify.py` (Python 3 standard library only) checks every hypothesis of Proposition 5.2 independently in exact arbitrary-precision integer and `fractions.Fraction` arithmetic, with no floating-point literals, no floating-point operations, and no `assert` statements. Its JSON loader (`load_cert`) verifies UTF-8 decoding, rejects duplicate keys, floating-point tokens, and non-finite constants (`NaN`, `Infinity`, `-Infinity`), and checks `type(x) is int` so that booleans are rejected as well.

### 7.1. Certificate parameters and schema

| Parameter | Exact value | Stored / code representation | Notes |
| --- | --- | --- | --- |
| $U$ | $3/4$ | `U_NUM = 3`, `U_DEN = 4`, `H_MAX_U = 750000` | Peak voltage and maximum sheet charge |
| $G_{\mathrm{grid}},\, \Delta$ | $100,\, 1/100$ | `G = 100` | Grid step $\tau_k = k \Delta$ |
| $K,\, T_{\mathrm{end}}$ | $265,\, 53/20$ | `K = 265` | $T_{\mathrm{end}} = 53/20 \ge 1 + m_{\max} + E_{\max} = 13/5$ |
| $R,\, R\Delta$ | $340,\, 17/5$ | `R = K + 75` | Envelope support $[0, T_{\mathrm{end}} + 3/4]$ |
| $S,\, U_L,\, Q_{\mathrm{sc}}$ | $10^8,\, 10^6,\, 10^{15}$ | `S`, `U_L`, `Q_SC` | $r_m = U_L / G_{\mathrm{grid}} = 10^4$ |
| $E_{\max}$ | $3/50$ | `emax_u = 60000` | Excursion bound |
| $N_{\max} = \sigma_0$ | $3/50$ | `nmax_u = 60000` | $k_0 = 6$, $N_{\max}/2 = 3/100$ |
| $M$ | $7/4$ | `m_num = 7`, `m_den = 4` | Upper slope bound on $W$ |
| $s_{\mathrm{out}}$ | $1/25$ | `sout_u = 40000` | Envelope bound on $\int \psi$ |
| $f_{\mathrm{sl}}$ | $71/100$ | $M - 1 - s_{\mathrm{out}}$ | Active-cell slope allowance |
| $m_0$ | $47/50$ | `m0_u = 940000` | $k_{m_0} = 94$, $m_{n,0} = 91/100$ |
| $m_{\max}$ | $77/50$ | `mmax_u = 1540000` | Upper bound on $\bar{m}$ |
| $\delta_m$ | $1/200$ | `dm_u = 5000` | 120 subintervals of $[m_0, m_{\max}]$ |
| $\delta_y,\, \delta_z$ | $1/1000,\, 1/1000$ | `dy_u = 1000`, `dz_u = 1000` | Case 1 box mesh in Section 4.2 |
| $Z_{\mathrm{it}},\, Q_\tau$ | $15,\, 10$ | `Z_ITERS = 15`, `Q_TAU = 10` | Self-delay iterations and $\tau$ slices |
| $h_{\mathrm{sc}}$ | $3/25$ | End of `scaled_bins[5]` | Transition from scaled to finite bins |
| $h_{\mathrm{pre}}$ | $9/20$ | `pre_bin_idx = 98`, bin $(11/25, 9/20]$ | Prepended cell $[a_0, b_0] = [-9/20, 0]$ |
| $C = p_*(h_{\mathrm{pre}})$ | $41/50$ | `p_u = 820000` | Time shift |
| $C - N_{\max}$ | $19/25$ | $41/50 - 3/50$ | Strictly exceeds $U = 3/4$ |
| $C + E_{\max}$ | $22/25$ | $41/50 + 3/50$ | Strictly below $1$; $C + E_{\max} - 3/4 = 13/100$ |

The JSON object uses `schema = "pc90495-barrier-v1"` and `pay_mode = "global"`, with exact top-level key set `schema`, `G`, `S`, `K`, `emax_u`, `nmax_u`, `m0_u`, `mmax_u`, `m_num`, `m_den`, `sout_u`, `dm_u`, `dy_u`, `dz_u`, `pay_mode`, `pre_bin_idx`, `phi`, `psi`, `scaled_bins`, and `finite_bins` (where `phi` and `psi` are integer arrays of length $340$). Each entry of `scaled_bins` has exact keys `h_lo_u`, `h_hi_u`, `cb_u`, and `n_bar` (length $K - 1 - k_0 = 258$). The six scaled bins covering $(0, 3/25]$ are:

| Index | $(h_a, h_b]$ | `cb_u` | $c_\beta$ | $\frac{3}{2} + \frac{h_b}{2} + \frac{h_b^2}{16}$ | $c_\beta h_b^2 / 4$ |
| --- | --- | --- | --- | --- | --- |
| 0 | $(0, 1/50]$ | `1511000` | $1511/1000$ | $60401/40000$ | $1511/10000000$ |
| 1 | $(1/50, 1/25]$ | `1521000` | $1521/1000$ | $15201/10000$ | $1521/2500000$ |
| 2 | $(1/25, 3/50]$ | `1531000` | $1531/1000$ | $61209/40000$ | $13779/10000000$ |
| 3 | $(3/50, 2/25]$ | `1541000` | $1541/1000$ | $3851/2500$ | $1541/625000$ |
| 4 | $(2/25, 1/10]$ | `1551000` | $1551/1000$ | $2481/1600$ | $1551/400000$ |
| 5 | $(1/10, 3/25]$ | `1561000` | $1561/1000$ | $15609/10000$ | $14049/2500000$ |

Each entry of `finite_bins` has exact keys `h_lo_u`, `h_hi_u`, `p_u`, `sub`, `n` (length $258$), `e` (length $G_{\mathrm{grid}} - 1 - k_{\mathrm{in}}$), and `d` (length $k_p - k_0 + 1$). The 260 finite bins partition $(3/25, 3/4]$ with bin widths between $1/1000$ and $1/100$, sub-bin counts `sub` between $2$ and $10$ (totaling 1,226 sub-bins and 1,226 distinct `compute_l_lines` evaluations), and switch points $p_*(h) = p_u / U_L \in [39/50, 47/50]$. Of the 260 finite bins, 75 use a strictly sub-grid switch ($p_{\mathrm{rem}} > 0$) and 185 lie on a grid node ($p_{\mathrm{rem}} = 0$). All 260 finite bins have $d_{k_0} > 0$, exercising the $P_p[k] - P_p[k_0]$ subtraction in (5.2).

### 7.2. Exact integer scaling and rounding

In `make_i01_fn`, write $M = m_{\mathrm{num}} / m_{\mathrm{den}}$ with integers $m_{\mathrm{num}} > m_{\mathrm{den}} > 0$ (here $7$ and $4$), and set $d_m := m_{\mathrm{num}}(m_{\mathrm{num}} - m_{\mathrm{den}})$, $v_s := U_L d_m$, $w_s := v_s m_{\mathrm{den}}$, $\mathrm{den}_0 := w_s^2 v_s$, and $\mathrm{den}_1 := 4\,\mathrm{den}_0 v_s$. For nonnegative integer inputs $(h_u, c_{0, u}, z_u) = U_L (h, c_0, z)$, the scaled breakpoints $\hat{v}_c := v_s v_c = c_{0, u} m_{\mathrm{den}} m_{\mathrm{num}}$ and $\hat{v}_*(y_u) := v_s v_*(y_u / U_L)$—equal to $y_u m_{\mathrm{den}}(m_{\mathrm{num}} - m_{\mathrm{den}})$ when $y_u (m_{\mathrm{num}} - m_{\mathrm{den}}) \le c_{0, u} m_{\mathrm{num}}$ (equivalently $y_u / U_L \le M v_c$) and to $(y_u - c_{0, u}) d_m$ otherwise—are exact integers. Substituting $\hat{v} = v_s v$ in (4.2) gives $w_s w(\hat{v}/v_s) = \hat{a} + \hat{s} \hat{v}$ with integer pairs $(\hat{a}, \hat{s})$ equal to $(h_u d_m m_{\mathrm{den}}, 0)$, $((h_u + z_u) d_m m_{\mathrm{den}}, -m_{\mathrm{num}})$, and $((h_u + z_u - c_{0, u}) d_m m_{\mathrm{den}}, -m_{\mathrm{den}})$ on the three segments. Evaluating the polynomial brackets of (4.3) in $\hat{v}$ yields exact integers $n_0, n_1$ with $I_0 = n_0 / \mathrm{den}_0$ and $I_1 = n_1 / \mathrm{den}_1$.

Every lower bound in `verify.py` is rounded downward using Python's exact integer floor division `a // b` (for $b > 0$), and every upper bound is rounded upward using `cdiv(a, b) = -((-a) // b)`, which equals $\lceil a / b \rceil$ for every integer $a \in \mathbb{Z}$ (including $a < 0$, as can occur in `ne_p_q`) and every integer $b > 0$. The five `/` operations in `verify.py` all act on `fractions.Fraction` objects, and printed decimal bounds use directed integer rounding (`fmt_dec_floor` and `fmt_dec_ceil`).

### 7.3. Certified output

Running `python3 -W error -I -B -O verify.py` (Python 3.13.18) exited with status `0`, empty standard error, and final line `VERIFIED` in 138.335 s (single core, wall time 2:18.66, peak RSS 56,940 KiB, about 55.6 MiB); the complete output is stored in `check_output.txt`. A second run without `-O` (`python3 -W error -I -B verify.py`) also exited with status `0` and empty standard error (177.577 s), producing output identical to `check_output.txt` except for the `Total elapsed:` line.

| Quantity (`check_output.txt`) | Exact certified value | Directed decimal bound | Required condition |
| --- | --- | --- | --- |
| `int_phi` ($N_\phi$) | `588568775/10000000000` | $\le 0.05885688$ | $\le 3/50$ |
| `int_psi` ($\int \psi$) | `398908586/10000000000` | $\le 0.03989086$ | $\le 1/25$ |
| `max_e_finite` | `6000000/100000000` | $\le 0.06000000$ | $\le 3/50$ |
| `max_d_over_h_lo` | `3933291/18625000` | $\le 0.21118341$ | $\le 1/2$ |
| `max_m_used` | `153/100` | exact | $\le 77/50$ |
| `min_scaled_active_slack` ($\varepsilon_{\mathrm{sc}}$) | `99995129017/1000000000000000` | $\ge 0.0000999951$ | $> 0$ |
| `min_scaled_inactive_slack` | `0/1000000000000000` | $\ge 0.0000000000$ | $\ge 0$ |
| `min_finite_active_slack` ($\varepsilon_{\mathrm{fin}}$) | `100002627/1000000000000000` | $\ge 0.0000001000$ | $> 0$ |
| `min_finite_inactive_slack` | `0/1000000000000000` | $\ge 0.0000000000$ | $\ge 0$ |
| `shift` ($h_{\mathrm{pre}}, C, C - N_{\max}, C + E_{\max}$) | `9/20`, `41/50`, `19/25`, `22/25` | exact | $C - N_{\max} > 3/4$, $C + E_{\max} < 1$ |

*Independent offline sanity checks (not part of the proof).* A separate audit script (run without `-O`) checked: (i) AST hygiene of `verify.py` (standard-library imports only, 0 `assert` statements, 0 float/complex literals, 0 negative powers, 0 banned calls, and 5 `Fraction`-only `/` operations); (ii) 12 symbolic identities in SymPy (including (4.3), the kernel expansion, the piecewise-affine cell moments, (5.3), the early-reserve integral, and $\beta(1 + z)$); (iii) 50-digit `mpmath` quadrature and exact-floor checks (40 random $(h, c_0, z)$ triples for $I_0, I_1$ also checked with zero tolerance in independent `Fraction` arithmetic, 1,142 feasible Case 1 points out of 2,100 random draws against $L_{\mathrm{lb}}$, exact integer equality of pruned versus unpruned `compute_l_lines` on 3 values of $h_u$ at mesh $1/250$ across all 101 grid nodes and 5 off-grid offsets, 9 $d$-moment evaluations with $d_{k_0} > 0$ including 1 off-grid point at $k = k_p$, 10 grid and 10 off-grid `kn_exact` evaluations, and 10,000 random samples for Lemma 3.2); (iv) 300 random off-grid continuous per-cell barrier evaluations by fine midpoint quadrature (50 scaled, 50 targeting partial cells with $p_{\mathrm{rem}} > 0$, and 200 finite; minimum normalized active slack `9.235e-05`); (v) 60 random and adversarial ladders on $[-0.2, 6.0]$ (step `0.001`: $\max E = 0.060000 \le 0.06$, $\max N = 0.058785 \le 0.058857 \le 0.06$, maximum discrete slope `1.746948` $\le 1.75$); (vi) 15 rigid-sheet diode ODE simulations (greedy, mixed, random, delayed, and time-varying voltage, up to $t = 6.0$ with RK2 step `0.002`: $\min(W - \tilde{G}) = 0.08311 > 0$, $\min(W - D_{\mathrm{det}} - \tilde{G}) = 0.03390 > 0$ where $D_{\mathrm{det}}$ is the deterministic $d_{h_i}$ part of $\tilde{D}$, and $\max(Q(t) - t) = 0.75000 < 0.8800 < 1$); and (vii) 43 negative tests (5 invalid CLI invocations, 6 malformed-JSON or SHA-256-mismatch inputs, 29 certificate mutations, and 3 source mutations of `verify.py`), all 43 rejected with exit status `1` and `NOT VERIFIED` (plus `--help` returning `0`).

---

## 8. Relation to earlier work

Kang [K] proved the cold-fluid bound $Q(t) - Q(t_0^-) \le t - t_0 + 1$ (in our units, $J_{\mathrm{CL}} = Q_{\mathrm{CL}} = 1$), together with the corresponding collected-charge and circuit-charge bounds (Theorem 1 and Corollary 1), and transient optimality of space-charge-limited emission at constant voltage (Theorem 2). On p. 4 of [K] (after Eq. (9) and in the closing paragraph), Kang showed that Theorem 2 fails for rigid sheets and left open both whether Theorem 1 holds for rigid sheets and whether the long-time bound holds for rigid sheets. We also checked the latest revision v3 of [K] (22 December 2026, DOI `10.5281/zenodo.25528913`), where both questions remain open.

Zhang and Cui [ZC] formulated PC-90495 (issue #3728), introduced the dimensionless units, midpoint labels, and endpoint accounting, proved the sharp unit bound for equal sheets, for trains with every $h_i \ge 0.97 \sup_j h_j$, for all $h_i \ge 23/50 = 0.46$, and for $h_i \to 0$, proved sharpness (their §10), and obtained the unrestricted upper factor $1.177031$ (as well as a finite-block equivalence for counterexamples with $Q(t) > t + 3/2$).

Titov [T1] (issue #4344, accepted partial result) introduced the endpoint-cut integral inequality with $J_c$, extended the charge ladder with artificial cells, and proved $Q(t) + \frac{1}{20} \sum_{s_i \le t} h_i^3 \le t + 3$ when all $h_i \le 1/20$ (using a comparison clock and a quadratic excursion $C \operatorname{dist}(v - 1, \Lambda)^2$), together with the unrestricted bound $(250/231)^{3/2} < 1.12588$. Titov [T2] (issue #4400, accepted partial result) replaced the $V \to U$ reduction with the continuous majorant $G(t) = U + \sum_{s_i \le t} h_i \min(x_i(t), 1)$ of (1.3) and improved the unrestricted bound to $(75/73)^{3/2} < 1.04138$, plus $Q(t) + \frac{1}{20} \sum_{s_i \le t,\, h_i \le 1/20} h_i^3 \le t + 3 + \frac{1001}{20000} N_m(t)$, where $N_m(t)$ counts sheets with $1/20 < h_i < 33/50$.

At the time of writing, an open, unreviewed partial submission by Damböck [D] (issue #5909, posted 23 December 2026, status `needs-review`) reports $\limsup_{t \to \infty} Q(t)/t \le (75/74)^{3/2} < 1.02034$ and $Q(t) \le t + 2.0105 + 0.090945 M(t)$ with $M(t)$ counting sheets in $(0.16, 0.66)$, leaving the unrestricted unit bound open. We read the issue text of #5909; we did not open or rely on its linked repository files, and our proof is independent of it.

**Attribution.** From [K] we borrow the interval-restart reduction $V_{\mathrm{eff}} = V - M_{\mathrm{old}}$, the circuit-charge identity $F(t) + Q(t) - V(0)$, and the factorial Volterra iteration (also used in [T1]). From [ZC], [T1], and [T2] we borrow the dimensionless formulation, the continuous majorant $G$ and endpoint-cut inequality (2.2) ([T2, §2, Eq. (3)]), the artificial-cell ladder extension, and the quadratic excursion shape for small cells (as in [T1, §3]). New in this proof are: (i) the physical-time additive barrier $W = u + E - N$ controlled by the zero-overhang density envelopes $\phi, \psi$ over disjoint intervals $(u - b_i, u - a_i)$; (ii) the asymmetric per-cell switch $p_*(h) < m_0$ paired with the global subsidy $\mathrm{pay}_0(m)$ and the single prepended cell $i = 0$ giving $C + E_{\max} = 22/25 < 1$; (iii) the second additive reserve $\tilde{D}$ (including the early branch $\tilde{d}_i = L_i^{\mathrm{pre}}$ on $[\tilde{s}_i, b_i + \sigma_0)$) exploiting the exact additivity of $(\tilde{Q}(u) - c)_+$ and the monotone self-delay fixed-point bound $L_{\mathrm{lb}}$; (iv) the sequential Volterra–Gronwall closure across launch times; and (v) the exact continuous-to-discrete reduction and integer-certified barrier covering all $h \in (0, 3/4]$. Note that Theorem 1.1 resolves the unrestricted unit bound and improves the finite-time offset to $22/25 < 1$, while it does not retain the separate $-\frac{1}{20} \sum h_i^3$ small-sheet deficit term of [T1] and [T2].

### References (directly opened)

- **[K]** Sungwoo Kang, *Space-charge-limited emission bounds the time-averaged current of a planar diode*, Zenodo preprint v2, 4 December 2026, DOI `10.5281/zenodo.24810603` (https://doi.org/10.5281/zenodo.24810603); also checked v3, 22 December 2026, DOI `10.5281/zenodo.25528913` (https://doi.org/10.5281/zenodo.25528913).
- **[ZC]** Xinglang Zhang and Zhiqing Cui, *Can rigid sheets beat the steady diode limit?*, Physics Commons issue #3728 (19 December 2026, https://github.com/OpenRSI-Foundation/physics-commons/issues/3728) and `proof.md` at `DelicateNorman/rigid-sheet-diode`, commit `d1a252072ec1ee0c82a8bfcd69df4a02bfb632a5` (https://github.com/DelicateNorman/rigid-sheet-diode/blob/d1a252072ec1ee0c82a8bfcd69df4a02bfb632a5/proof.md).
- **[T1]** Denis Titov (`DTitovAI`), *A unit-rate theorem for unequal rigid sheets and a bound for unrestricted trains*, Physics Commons issue #4344 (20 December 2026, accepted partial result, https://github.com/OpenRSI-Foundation/physics-commons/issues/4344) and `pc-90495-rigid-sheets/proof.md` at `DTitovAI/physics-commons-research`, commit `ce0c687ccd871f23ff0cbaeb4f80152381b57698` (https://github.com/DTitovAI/physics-commons-research/blob/ce0c687ccd871f23ff0cbaeb4f80152381b57698/pc-90495-rigid-sheets/proof.md).
- **[T2]** Denis Titov (`DTitovAI`), *Rigid diode sheets with arbitrary charges and a sharp two-range bound*, Physics Commons issue #4400 (20 December 2026, accepted partial result, https://github.com/OpenRSI-Foundation/physics-commons/issues/4400) and `pc-90495-two-cuts/proof.md` at `DTitovAI/physics-commons-research`, commit `d2ce6b90d03d82bbcd8e9ef551d8643b690691e8` (https://github.com/DTitovAI/physics-commons-research/blob/d2ce6b90d03d82bbcd8e9ef551d8643b690691e8/pc-90495-two-cuts/proof.md).
- **[D]** Jacob Damböck (`misterjac`), *[PC-90495] Solution: Universal factor below 1.02034 and the sharp current bound for an expanded range of charges*, Physics Commons issue #5909 (23 December 2026, open, `needs-review`, https://github.com/OpenRSI-Foundation/physics-commons/issues/5909). Only the issue text was opened; the linked repository (`JD-AI-Research-Labs/physics-commons-pc90495`, commit `1653bd1cbc7b538c9d31af07f2fb73b2f641099c`) was not opened or used.

*Note on unopened secondary literature.* Earlier background papers cited inside [K] and [ZC] (including the classical Child and Langmuir papers, Griswold–Fisch–Wurtele (2010, 2012), Griswold–Fisch (2016), and Liu et al. (2015)) were not opened directly and are not relied upon in this proof.
