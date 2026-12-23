# A Rigorous Circuit-Level Threshold $p_{\mathrm{th}} > 1.904 \times 10^{-5}$ for the Union-Find Decoder on the Rotated Surface Code

**Problem:** PC-90635 (Physics Commons).
**Result:** $p_{\mathrm{th}} > 1.904 \times 10^{-5}$ (clearing Milestones 1, $10^{-8}$, and 2, $10^{-6}$), with exponential suppression $p_{\mathrm{L}}(d, p) = O(d^3)(p/p_0)^{\lceil d/3 \rceil}$ as $d \to \infty$ for every $p < p_0$.

---

## 1. Main Theorem and Overview

We prove a lower bound on the circuit-level threshold of the simultaneous half-edge unweighted union-find (UF) decoder on the odd-distance $[[d^2, 1, d]]$ rotated surface code under arbitrary (not necessarily independent) circuit-level local stochastic Pauli noise of rate $p$, in the setting of Yoshida, Lake, and Yamasaki [1].

**Theorem 1 (Main result).**
*Consider the $[[d^2, 1, d]]$ rotated surface code memory experiment (odd $d \ge 3$) with the syndrome-extraction circuit of Section 2 (matching [1, Supplementary Information S1, Eqs. (S6)–(S9)] with the minor notational corrections recorded there), under circuit-level local stochastic Pauli noise of rate $p$ (every gate, reset, measurement, and idle step is a fault location, including optional noisy initial data-qubit resets and noisy final data-qubit $Z$ measurements; $\mathbb{P}[F \supseteq S] \le p^{|S|}$ for every subset $S$ of locations, with arbitrary, possibly correlated and adversarial, Pauli errors acting on $F$), decoded by the simultaneous half-edge unweighted union-find decoder with any erasure decoder inside each final valid cluster. Set*
$$p_0 \coloneqq \left(\frac{256}{3125}\right)^{3/4} \frac{2957^{2957}}{2958^{2958}} \in \left(1.90468 \times 10^{-5},\, 1.90469 \times 10^{-5}\right).$$
*Then for every odd $d \ge 3$ and every $p \in [0, p_0)$,*
$$p_{\mathrm{L}}(d, p) \le \frac{25600\,(2d+3)(d+1)(d+3)}{1 - p/p_0}\left(\frac{p}{p_0}\right)^{\lceil d/3 \rceil}.$$
*In particular, $p_{\mathrm{L}}(d, p) \to 0$ as $d \to \infty$ for every $p < p_0$, so $p_{\mathrm{th}} \ge p_0 > 1.904 \times 10^{-5}$.*

*Remark (Single-qubit-wire location convention).* Under the alternative convention in which each of the two output wires of a CNOT gate is treated as a separate single-qubit fault location (rather than treating the CNOT gate as one location subject to an arbitrary two-qubit Pauli error), the exact same proof (Section 5.4) yields $p_{\mathrm{th}} \ge p_0^{\mathrm{wire}} = (256/3125)^{3/4} \cdot 4031^{4031}/4032^{4032} > 1.397 \times 10^{-5}$.

**Proof overview.** Instead of the hierarchical multiscale clustering of [1], the proof combines three elementary, completely self-contained ingredients:

1. **Exact circuit reduction and FCC embedding (Section 2).** Because the circuit is pure CSS, $Z$-type faults decouple from the $Z$-detectors and logical $Z$. Every finite-circuit fault location injects into an infinite periodic circuit with $14$ nontrivial locations per unit cell ($8$ producing a single edge and $6$ producing a triangle of $3$ edges). The map $(x, y, r) \mapsto (y+r, x, r)$ embeds the $Z$-detector graph into the face-centered cubic (FCC) lattice $\Lambda = \{(X,Y,Z) \in \mathbb{Z}^3 : X+Y+Z \equiv 0 \pmod 2\}$, where every edge has $\ell_1$-length $2$ and $\ell_\infty$-length $1$, and the distance between the left and right boundaries is $d$.
2. **Primal-dual connected witness lemma (Sections 3–4).** A bipartite parity invariant shows that in simultaneous half-edge UF, every edge is crossed by active (invalid) clusters at most twice in total (once per half-edge), with equality for every edge of a growth forest built alongside the clusters. Whenever a logical error can occur, a closure procedure combining connected components of $R \cup E^*$ (where $R$ is the peeled $T$-join inside the growth forest and $E^*$ is the net faulty edge set) with tree paths inside the growth forest produces a *single connected* subgraph $W = W_F \cup W_E$ joining the two opposite boundaries with $W_E \subseteq E^*$ and $|W_F| \le 2|W_E|$. Hence $|E(W)| \le 3|W_E|$ and $k \coloneqq |W_E| \ge \lceil d/3 \rceil$. Because each faulty location contributes at most one edge to $E^*$, $W_E$ is witnessed by $k$ *distinct* faulty circuit locations $L \subseteq F$.
3. **Random-shift cube covering and union bound (Section 5).** Subdividing each FCC edge of a spanning tree of $W$ (after pruning boundary leaves in $W_F \setminus W_E$) into two unit steps in $\mathbb{Z}^3$ and averaging over all $M^3$ shifts of a $\mathbb{Z}^3$ grid of cubes of even side length $M = 8$ yields a shift for which the visited cubes form a $6$-connected subset $\mathcal{A} \subset \mathbb{Z}^3$ of size $c \le 1 + \lfloor 6k/M \rfloor$. Each cube traps at most $L_M = 7M^3 + 6M^2 - 3M$ locations ($L_8 = 3944$), and the number of $6$-connected subsets of size $c$ with a fixed lexicographically smallest cube is at most $\frac{1}{4}(3125/256)^c$. A direct union bound using only $\mathbb{P}[F \supseteq L] \le p^k$ gives Theorem 1.

All numerical inequalities and finite-table checks are verified in exact integer and rational arithmetic (with no floating-point arithmetic) in `verify.py`.

---

## 2. Circuit Specification, Noise Model, and FCC Embedding

### 2.1. Code and syndrome-extraction circuit

Fix an odd integer $d \ge 3$. Following [1, Supplementary Information S1, Eqs. (S1)–(S10)], we record the complete circuit explicitly using $0$-indexed coordinates (noting three minor typographical points in [1, SI S1]: Eq. (S2) uses $0$-indexed $[n] = \{0, \dots, n-1\}$ so data qubits lie in $\{0, \dots, d-1\}^2$, matching Fig. 1 of [1]; Eqs. (S6)–(S9) write $\vec{r}_{f_X}$ in place of $\vec{r}_{f_Z}$ as the target of the $Z$-stabilizer CNOTs; and Fig. S1 of [1] draws a different $Z$-CNOT ordering that does not commute with the $X$-stabilizer CNOTs, whereas Eqs. (S6)–(S9) below commute and give the standard distance-$d$ circuit).

- **Data qubits:** $Q_D \coloneqq \{0, 1, \dots, d-1\}^2$ ($d^2$ qubits).
- **Stabilizer faces and measurement (ancilla) qubits:** With $S(x,y) = \{(x,y),(x+1,y),(x,y+1),(x+1,y+1)\}$, $D_x(x,y) = \{(x,y),(x+1,y)\}$, and $D_y(x,y) = \{(x,y),(x,y+1)\}$:
  - $F_X^{\mathrm{bulk}} = \{S(x,y) : x,y \in \{0,\dots,d-2\},\, x+y \equiv 1 \pmod 2\}$, ancilla at $(x+\tfrac12, y+\tfrac12)$;
  - $F_X^{x=0} = \{D_y(0, 2i) : 0 \le i \le \tfrac{d-3}{2}\}$, ancilla at $(-\tfrac12, 2i+\tfrac12)$;
  - $F_X^{x=d-1} = \{D_y(d-1, 2i+1) : 0 \le i \le \tfrac{d-3}{2}\}$, ancilla at $(d-\tfrac12, 2i+\tfrac32)$;
  - $F_Z^{\mathrm{bulk}} = \{S(x,y) : x,y \in \{0,\dots,d-2\},\, x+y \equiv 0 \pmod 2\}$, ancilla at $(x+\tfrac12, y+\tfrac12)$;
  - $F_Z^{y=0} = \{D_x(2i+1, 0) : 0 \le i \le \tfrac{d-3}{2}\}$, ancilla at $(2i+\tfrac32, -\tfrac12)$;
  - $F_Z^{y=d-1} = \{D_x(2i, d-1) : 0 \le i \le \tfrac{d-3}{2}\}$, ancilla at $(2i+\tfrac12, d-\tfrac12)$.

  Set $F_X = F_X^{\mathrm{bulk}} \sqcup F_X^{x=0} \sqcup F_X^{x=d-1}$ and $F_Z = F_Z^{\mathrm{bulk}} \sqcup F_Z^{y=0} \sqcup F_Z^{y=d-1}$, and identify each face with its ancilla coordinate $\vec{r}_f = (x+\tfrac12, y+\tfrac12)$. Note that $|F_X| = |F_Z| = (d^2-1)/2$, and because $d$ is odd ($d-1$ is even),
  $$F_Z = \left\{(x+\tfrac12, y+\tfrac12) : x \in \{0,\dots,d-2\},\; y \in \{-1,\dots,d-1\},\; x+y \equiv 0 \pmod 2\right\}. \tag{1}$$
  Indeed, for $y = -1$ the even-sum condition forces $x \in \{1, 3, \dots, d-2\}$ ($F_Z^{y=0}$), and for $y = d-1$ it forces $x \in \{0, 2, \dots, d-3\}$ ($F_Z^{y=d-1}$).
- **Logical operators:** Set $Z_L \coloneqq \prod_{y=0}^{d-1} Z_{(0,y)}$ and $X_L \coloneqq \prod_{x=0}^{d-1} X_{(x,0)}$. Every $f_X \in F_X$ contains $0$ or $2$ qubits with first coordinate $0$, so $Z_L$ commutes with all stabilizers; every $f_Z \in F_Z$ contains $0$ or $2$ qubits with second coordinate $0$, so $X_L$ commutes with all stabilizers; and $Z_L, X_L$ share only $(0,0)$, so they anticommute.
- **Memory experiment:** Define the offset vectors [1, Eq. (S10)]
  $$\vec{e}_{LT} = (-\tfrac12, \tfrac12),\quad \vec{e}_{LB} = (-\tfrac12, -\tfrac12),\quad \vec{e}_{RT} = (\tfrac12, \tfrac12),\quad \vec{e}_{RB} = (\tfrac12, -\tfrac12),$$
  and the four-step orderings
  $$(\vec{o}^X_1, \vec{o}^X_2, \vec{o}^X_3, \vec{o}^X_4) = (\vec{e}_{LT}, \vec{e}_{LB}, \vec{e}_{RT}, \vec{e}_{RB}), \qquad (\vec{o}^Z_1, \vec{o}^Z_2, \vec{o}^Z_3, \vec{o}^Z_4) = (\vec{e}_{LT}, \vec{e}_{RT}, \vec{e}_{LB}, \vec{e}_{RB}).$$
  1. *Initialization:* Prepare logical $|0\rangle_L$ — either ideally, or by preparing every data qubit $q \in Q_D$ in $|0\rangle$ (so all $Z_f$ and $Z_L$ have eigenvalue $+1$, and the first round's $X$-stabilizer measurements project onto $|0\rangle_L$ up to a random $Z$-frame that does not affect $Z_f$ or $Z_L$). We allow a noisy single-qubit initialization location `init(q)` on every $q \in Q_D$; ideal $|0\rangle_L$ preparation is the special case where these locations are never faulty.
  2. *Syndrome-extraction rounds $r = 0, 1, \dots, d-1$:* Each round has $6$ time steps:
     - Step $0$ (reset): reset each $f_X \in F_X$ to $|+\rangle$ (`RX`) and each $f_Z \in F_Z$ to $|0\rangle$ (`RZ`); every $q \in Q_D$ idles (`idle0`).
     - Step $s \in \{1, 2, 3, 4\}$ (CNOT): apply $\mathrm{CNOT}_{f_X,\, f_X + \vec{o}^X_s}$ for every $f_X \in F_X$ with $f_X + \vec{o}^X_s \in Q_D$ (`CX_X`), and $\mathrm{CNOT}_{f_Z + \vec{o}^Z_s,\, f_Z}$ for every $f_Z \in F_Z$ with $f_Z + \vec{o}^Z_s \in Q_D$ (`CX_Z`). (These conditions match the exact subsets in [1, Eqs. (S6)–(S9)].) Every qubit not participating in a CNOT at step $s$ idles (`idleD`, `idleX`, or `idleZ`).
     - Step $5$ (measure): measure each $f_X \in F_X$ in the $X$ basis (`MX`) and each $f_Z \in F_Z$ in the $Z$ basis (`MZ`), recording $m_{f_Z, r} \in \{0, 1\}$; every $q \in Q_D$ idles (`idle5`).
  3. *Final measurement:* Measure every $q \in Q_D$ in the $Z$ basis (`finalMZ`), obtaining $z_q \in \{0, 1\}$. For each $f_Z \in F_Z$, set $m_{f_Z, d} \coloneqq \bigoplus_{q \in f_Z} z_q$, and record the raw logical outcome $z_L \coloneqq \bigoplus_{y=0}^{d-1} z_{(0,y)}$. (Ideal final $Z$ measurement is the special case where `finalMZ` locations are never faulty.)

  Let us check that the CNOTs in each step $s$ act on disjoint qubits: for any $q = (q_x, q_y) \in \mathbb{Z}^2$, writing $q - \vec{o}^Z_s = (x_Z + \tfrac12, y_Z + \tfrac12)$ and $q - \vec{o}^X_s = (x_X + \tfrac12, y_X + \tfrac12)$, one checks directly that $(x_Z + y_Z) \equiv (x_X + y_X) \pmod 2$ for every $s \in \{1,2,3,4\}$ (for $s=1,4$, $\vec{o}^X_s = \vec{o}^Z_s$; for $s=2,3$, $\vec{o}^X_s - \vec{o}^Z_s = \pm(1,1)$ has even coordinate sum). Thus, in the infinite lattice, *exactly one* of $q - \vec{o}^Z_s$ (requiring $x_Z+y_Z$ even) and $q - \vec{o}^X_s$ (requiring $x_X+y_X$ odd) is a valid ancilla of that type. Hence no data qubit participates in two CNOTs in the same step.

- **$Z$-detectors:** Set $D \coloneqq \{ (f_Z, r) : f_Z \in F_Z,\, r \in \{0, 1, \dots, d\} \}$, with detector values
  $$\hat{m}_{f_Z, 0} \coloneqq m_{f_Z, 0}, \qquad \hat{m}_{f_Z, r} \coloneqq m_{f_Z, r-1} \oplus m_{f_Z, r} \quad (1 \le r \le d).$$
  (If one instead omits the final inferred layer $r = d$ and assumes round $d-1$ and the final measurement are noiseless, the detectors are restricted to $r \in \{0, \dots, d-1\}$ while the potentially faulty locations are restricted to `init` and rounds $r \in \{0, \dots, d-2\}$, and the same proof and bound apply verbatim.)

### 2.2. Noise model and CSS decoupling

Let $\mathcal{L}_{\mathrm{all}}$ be the set of all circuit locations (`init`, `RX`, `RZ`, `idle0`, `CX_X`, `CX_Z`, `idleD`, `idleX`, `idleZ`, `MX`, `MZ`, `idle5`, `finalMZ`). A noise law of rate $p$ draws a random subset $F \subseteq \mathcal{L}_{\mathrm{all}}$ satisfying $\mathbb{P}[F \supseteq S] \le p^{|S|}$ for every $S \subseteq \mathcal{L}_{\mathrm{all}}$, together with arbitrary Pauli errors at the locations in $F$ (possibly correlated arbitrarily with $F$, with each other, and with the random $X$-measurement outcomes; no independence is assumed):
- at each single-qubit location (`init`, `RX`, `RZ`, `idle*`, `MX`, `MZ`, `finalMZ`), an arbitrary Pauli in $\{I, X, Y, Z\}$ (before and/or after the operation, plus an optional classical outcome flip at a measurement);
- at each two-qubit CNOT location (`CX_X`, `CX_Z`), an arbitrary two-qubit Pauli in $\{I, X, Y, Z\}^{\otimes 2}$ before and/or after the gate.

Since $\mathrm{CNOT}$ is Clifford, any pair of Paulis before and after a CNOT combines into a single two-qubit Pauli after the CNOT. A Pauli before a reset is erased by the reset; a Pauli after `MX`/`MZ` is erased by the next round's reset (or unused after round $d-1$); a Pauli after `finalMZ` is unused; and a classical flip of a $Z$-measurement is equivalent to an $X$ error immediately before that measurement.

Because every operation in the circuit is CSS (`RX`, `RZ`, `CNOT`, `MX`, `MZ`), commuting every Pauli error (up to global phase, writing $Y \propto XZ$) to the end of the circuit separates $X$-parts and $Z$-parts completely: under $\mathrm{CNOT}_{c,t}$, $X$ propagates solely as $X_c \mapsto X_c X_t$ and $X_t \mapsto X_t$, while $Z$ propagates solely as $Z_t \mapsto Z_c Z_t$ and $Z_c \mapsto Z_c$. In particular:
1. $Z$-type errors commute with all $Z$-basis measurements (`MZ`, `finalMZ`) and never affect any $Z$-detector or $z_L$.
2. A single $X$ error on an $X$-ancilla $f_X$ right after `RX` (step $0$) produces zero $Z$-detector flips and zero flip of $z_L$ (verified in Lemma 1 below). In particular, $m_{f_Z, r} = 0$ means that for every pair $(f_X, f_Z) \in F_X \times F_Z$, the number of shared data qubits $q \in f_X \cap f_Z$ on which $\mathrm{CNOT}_{f_X, q}$ precedes $\mathrm{CNOT}_{q, f_Z}$ is even; since $|f_X \cap f_Z| \in \{0, 2\}$ is even, the number on which $\mathrm{CNOT}_{q, f_Z}$ precedes $\mathrm{CNOT}_{f_X, q}$ is also even. Because $\mathrm{CNOT}_{q, f_Z}\mathrm{CNOT}_{f_X, q} = \mathrm{CNOT}_{f_X, f_Z}\mathrm{CNOT}_{f_X, q}\mathrm{CNOT}_{q, f_Z}$ and $\mathrm{CNOT}_{f_X, f_Z}$ commutes with all `CX_X` and `CX_Z` gates and squares to $I$, all pairwise group commutators cancel, so the four-step CNOT layer equals $(\prod \mathrm{CX}_Z)(\prod \mathrm{CX}_X) = (\prod \mathrm{CX}_X)(\prod \mathrm{CX}_Z)$ (in particular, a $Z$ error on $f_Z$ after `RZ` never reaches any $f_X$, and the circuit faithfully implements simultaneous projective measurements of all $X_{f_X}$ and $Z_{f_Z}$).
3. In the noiseless circuit, every $m_{f_Z, r} = 0$ and $z_L = 0$ deterministically (both for ideal $|0\rangle_L$ and for $|0\rangle^{\otimes d^2}$).
4. The $X$-error detector graph (on $Z$-detectors $D$) and the $Z$-error detector graph (on $X$-detectors) share no detectors and no edges; decoding $X$-detectors applies only $Z$-type corrections and never affects $Z_L$. (Even if the two graphs share a boundary vertex, Lemma 2 below shows boundary-containing clusters never grow, so the two graphs still evolve independently.)
5. Faults at `RX` and `MX` never affect any $Z$-detector or $z_L$. Let $\mathcal{L} \subseteq \mathcal{L}_{\mathrm{all}}$ denote all remaining locations.

By $\mathbb{F}_2$-linearity of Pauli-frame propagation, each faulty location $\ell \in F \cap \mathcal{L}$ (with its realized Pauli error, whose $X$-part lies in $\{I, X\}$ for a 1-qubit location or $\{I, X\}^{\otimes 2}$ for a CNOT) contributes a pair $(\sigma(\ell), \lambda(\ell)) \in 2^D \times \mathbb{F}_2$ (flipped $Z$-detectors and flip of $z_L$), and the total active $Z$-detector set and raw logical outcome are
$$T = \bigoplus_{\ell \in F \cap \mathcal{L}} \sigma(\ell), \qquad z_L = \bigoplus_{\ell \in F \cap \mathcal{L}} \lambda(\ell).$$

### 2.3. Infinite-circuit injection and FCC embedding

Consider the infinite periodic version of the same $6$-step circuit on data qubits $\mathbb{Z}^2$, $Z$-ancillas $F_Z^\infty = \{(x+\tfrac12, y+\tfrac12) : x,y \in \mathbb{Z},\, x+y \text{ even}\}$, $X$-ancillas $F_X^\infty = \{(x+\tfrac12, y+\tfrac12) : x,y \in \mathbb{Z},\, x+y \text{ odd}\}$, and rounds $r \in \mathbb{Z}$. Index each $Z$-detector $((x+\tfrac12, y+\tfrac12), r)$ by the integer triple $(x, y, r)$ with $x + y$ even, and define the bijection onto the FCC lattice $\Lambda \coloneqq \{(X,Y,Z) \in \mathbb{Z}^3 : X+Y+Z \equiv 0 \pmod 2\}$ by
$$\phi_\infty(x, y, r) \coloneqq (y + r,\, x,\, r). \tag{2}$$
Indeed, $(y+r) + x + r = x + y + 2r$ is even iff $x+y$ is even, with inverse $(X,Y,Z) \mapsto (Y, X-Z, Z)$.

Partition the nontrivial infinite-circuit locations $\mathcal{L}_\infty$ into $14$ types per unit cell $(x, y, r)$ ($x+y$ even), containing $f_Z = (x+\tfrac12, y+\tfrac12)$, $f_X = (x+\tfrac12, y-\tfrac12)$, $q_0 = (x, y)$, and $q_1 = (x, y-1)$ (this partitions $F_Z^\infty$, $F_X^\infty$, and $\mathbb{Z}^2$ since $(x,y)$ runs over even-sum and $(x,y-1)$ over odd-sum points of $\mathbb{Z}^2$): `RZ`, `MZ`, `idle0_q0`, `idle5_q0`, `idle0_q1`, `idle5_q1`, `CX_Z_1..4`, and `CX_X_1..4`.

Because $X$-ancillas and $Z$-ancillas reset at the start of round $r+1$, an $X$-fault inserted in round $r$ leaves a pure data-$X$ error set $X_D^\infty \subset \mathbb{Z}^2$ at the end of round $r$. Thus $m^\infty_{f, r'} = 0$ for $r' < r$, and $m^\infty_{f, r'} = |f \cap X_D^\infty| \bmod 2$ for all $r' \ge r+1$, so $\hat{m}^\infty_{f, r'}$ can be nonzero only at $r' \in \{r, r+1\}$. By translation invariance in $(x, y, r)$ ($x+y$ even), propagating the $14$ location types at $(x, y, r) = (0, 0, 0)$ yields the complete table below (each row lists the distinct nonempty infinite-circuit detector sets $e_\infty$ in $(x,y,r)$ coordinates, the number of distinct edges, and a *hitting set* $H$ in FCC coordinates relative to $v = \phi_\infty(x, y, r)$ that intersects $\phi_\infty(e_\infty)$ for every nonempty $e_\infty$ of that location):

| Type | $X$-part faults and resulting $e_\infty$ in $(x,y,r)$ at cell $(0,0,0)$ | Distinct | Hitting set $H - v$ in $\Lambda$ |
|---|---|---:|---|
| `RZ` | $X_{f_Z}$: $\{(0,0,0),(0,0,1)\}$ | 1 | $\{(0,0,0)\}$ |
| `MZ` | $X_{f_Z}$: $\{(0,0,0),(0,0,1)\}$ | 1 | $\{(0,0,0)\}$ |
| `idle0_q0` | $X_{(0,0)}$: $\{(-1,-1,0),(0,0,0)\}$ | 1 | $\{(0,0,0)\}$ |
| `idle5_q0` | $X_{(0,0)}$: $\{(-1,-1,1),(0,0,1)\}$ | 1 | $\{(1,0,1)\}$ |
| `idle0_q1` | $X_{(0,-1)}$: $\{(-1,-1,0),(0,-2,0)\}$ | 1 | $\{(-1,-1,0)\}$ |
| `idle5_q1` | $X_{(0,-1)}$: $\{(-1,-1,1),(0,-2,1)\}$ | 1 | $\{(0,-1,1)\}$ |
| `CX_X_1` | $X_{f_X}, X_{(0,0)}$: $\{(-1,-1,0),(0,0,0)\}$; $XX$: $\emptyset$ | 1 | $\{(0,0,0)\}$ |
| `CX_X_4` | $X_{f_X}$: $\emptyset$; $X_{(1,-1)}, XX$: $\{(0,-2,1),(1,-1,1)\}$ | 1 | $\{(-1,0,1)\}$ |
| `CX_Z_1` | $X_{(0,1)}$: $\{(-1,1,0),(0,0,1)\}$; $X_{f_Z}$: $\{(0,0,0),(0,0,1)\}$; $XX$: $\{(-1,1,0),(0,0,0)\}$ | 3 | $\{(0,0,0),(1,0,1)\}$ |
| `CX_Z_2` | $X_{(1,1)}$: $\{(0,0,1),(1,1,0)\}$; $X_{f_Z}$: $\{(0,0,0),(0,0,1)\}$; $XX$: $\{(0,0,0),(1,1,0)\}$ | 3 | $\{(0,0,0),(1,0,1)\}$ |
| `CX_Z_3` | $X_{(0,0)}$: $\{(-1,-1,1),(0,0,1)\}$; $X_{f_Z}$: $\{(0,0,0),(0,0,1)\}$; $XX$: $\{(-1,-1,1),(0,0,0)\}$ | 3 | $\{(0,0,0),(1,0,1)\}$ |
| `CX_Z_4` | $X_{(1,0)}$: $\{(0,0,1),(1,-1,1)\}$; $X_{f_Z}$: $\{(0,0,0),(0,0,1)\}$; $XX$: $\{(0,0,0),(1,-1,1)\}$ | 3 | $\{(0,0,0),(1,0,1)\}$ |
| `CX_X_2` | $X_{f_X}$: $\{(0,-2,1),(0,0,0)\}$; $X_{(0,-1)}$: $\{(-1,-1,0),(0,-2,1)\}$; $XX$: $\{(-1,-1,0),(0,0,0)\}$ | 3 | $\{(0,0,0),(-1,0,1)\}$ |
| `CX_X_3` | $X_{f_X}$: $\{(0,-2,1),(1,-1,1)\}$; $X_{(1,0)}$: $\{(0,0,0),(1,-1,1)\}$; $XX$: $\{(0,-2,1),(0,0,0)\}$ | 3 | $\{(0,0,0),(-1,0,1)\}$ |

(In addition, $X_{f_X}$ after `RX` at step $0$ equals $XX$ after `CX_X_1`, giving $e_\infty = \emptyset$ and $X_D^\infty = \{(0,0),(0,-1),(1,0),(1,-1)\}$. Every single row is verified directly by hand from the four CNOT steps and checked mechanically in `verify.py`, Check 1. Note that the $6$ edge offsets $(\Delta x, \Delta y, \Delta r)$ up to sign are $(0,0,1)$, $(0,2,-1)$, $(1,-1,0)$, $(1,-1,1)$, $(1,1,-1)$, $(1,1,0)$, which map under $\phi_\infty$ to $(1,0,1)$, $(1,0,-1)$, $(-1,1,0)$, $(0,1,1)$, $(0,1,-1)$, $(1,1,0)$ — precisely the $6$ unsigned nearest-neighbor vectors of the FCC lattice $\Lambda$, each of $\ell_1$-norm $2$ and $\ell_\infty$-norm $1$. Note also that the hook edge $(0,2,-1)$ has Euclidean length $\sqrt{5}$ rather than the $\sqrt{3}$ stated in [1, SI S1]; we do not use [1, Lemma S1].)

Define the map $\iota : \mathcal{L} \to \mathcal{L}_\infty$ as follows:
- `init(q)` $\mapsto$ `idle5` on $q$ at round $r = -1$; `finalMZ(q)` $\mapsto$ `idle0` on $q$ at round $r = d$;
- `RZ`, `MZ`, `idle0`, `idle5`, `CX_X`, `CX_Z` in rounds $0 \le r \le d-1$ map to themselves;
- `idleD(r, s, q)` maps to the unique infinite-circuit CNOT at $(r, s)$ incident to $q$;
- `idleX(r, s, f_X)` maps to `CX_X` of $f_X$ at $(r, s)$; `idleZ(r, s, f_Z)` maps to `CX_Z` of $f_Z$ at $(r, s)$.

**Lemma 1 (Exact injection, detector graph, and logical parity).**
*For every odd $d \ge 3$:*
1. *$\iota : \mathcal{L} \to \mathcal{L}_\infty$ is injective.*
2. *For every $\ell \in \mathcal{L}$ and every $X$-part fault at $\ell$, letting $e_\infty$ be the infinite-circuit detector set of the same $X$-part fault at $\iota(\ell)$, the finite-circuit detector set satisfies $\sigma(\ell) = e_\infty \cap D$. Moreover, either $e_\infty = \emptyset$, or $e_\infty = \{u, v\}$ with $\|\phi_\infty(u) - \phi_\infty(v)\|_1 = 2$ and $\|\phi_\infty(u) - \phi_\infty(v)\|_\infty = 1$.*
3. *For every such fault: if $|\sigma(\ell)| = 0$, then $\lambda(\ell) = 0$; if $|\sigma(\ell)| = 2$, then $\lambda(\ell) = 0$; if $|\sigma(\ell)| = 1$, then $e_\infty = \{u, v\}$ has either $\{x(u), x(v)\} = \{-1, 0\}$ (in which case $\sigma(\ell)$ lies at $x = 0$ and $\lambda(\ell) = 1$) or $\{x(u), x(v)\} = \{d-2, d-1\}$ (in which case $\sigma(\ell)$ lies at $x = d-2$ and $\lambda(\ell) = 0$).*
4. *Every edge of the $Z$-detector graph $G$ produced by a two-qubit $XX$ fault on a CNOT is already produced by a single-qubit $X$ fault in the finite circuit (so $G$ is identical under either reading of [1, Definition 2]). Every detector vertex has degree at most $12$, and in the split-boundary graph $\tilde{G}$ (where each single-detector fault set $\{w\}$ at $x = 0$ is joined to a distinct degree-$1$ leaf in $B_L$, and each at $x = d-2$ to a distinct degree-$1$ leaf in $B_R$), we have $\mathrm{dist}_{\tilde{G}}(B_L, B_R) = d$.*

*Proof.*
(1) The rounds $r = -1$ and $r = d$ are disjoint from $\{0, \dots, d-1\}$. Within round $r \in \{0, \dots, d-1\}$ and step $s \in \{1,2,3,4\}$, an infinite-circuit CNOT between a data qubit $q$ and an ancilla $f$ receives `CX_*` iff ($q \in Q_D$ and $f \in F_X \cup F_Z$), `idleD` iff ($q \in Q_D$ and $f \notin F_X \cup F_Z$), and `idleX`/`idleZ` iff ($q \notin Q_D$ and $f \in F_X \cup F_Z$). These three cases are mutually exclusive, so $\iota$ is injective.

(2) In both circuits, $X$ propagates strictly along $X\text{-ancilla} \to \text{data} \to Z\text{-ancilla}$. Every $f_X \in F_X^{\mathrm{bulk}}$ has all four infinite-circuit data neighbors in $Q_D$; every $f_X \in F_X^{x=0}$ has two neighbors in $Q_D$ and two at $q_x = -1$ (with $q_y \in \{0, \dots, d-1\}$); every $f_X \in F_X^{x=d-1}$ has two neighbors in $Q_D$ and two at $q_x = d$ (with $q_y \in \{0, \dots, d-1\}$). Hence, at every step after inserting the fault, the flipped finite-circuit data set equals $X_D^\infty \cap Q_D$, every qubit in $X_D^\infty \setminus Q_D$ has $q_x \in \{-1, d\}$, and every qubit in $X_D^\infty$ has $q_y \in \{0, \dots, d-1\}$. Every $f_Z \in F_Z$ has $x \in \{0, \dots, d-2\}$, so all four of its infinite-circuit data neighbors have $q_x \in \{0, \dots, d-1\}$ and hence none lies in $X_D^\infty \setminus Q_D$. Therefore every $f_Z \in F_Z$ receives the exact same $X$ flips in the finite and infinite circuits at every step, giving $m_{f_Z, r} = m^\infty_{f_Z, r}$ for all $r \in \{0, \dots, d\}$ (for `init(q)` at `idle5(-1, q)`, $m^\infty_{f_Z, -1} = 0$ and $m^\infty_{f_Z, r} = \mathbf{1}[q \in f_Z]$ for $r \ge 0$; for `finalMZ(q)` at `idle0(d, q)`, $m^\infty_{f_Z, r} = 0$ for $r < d$ and $m^\infty_{f_Z, d} = \mathbf{1}[q \in f_Z]$). Thus $\sigma(\ell) = e_\infty \cap D$. The FCC-step property of $e_\infty$ follows directly from the $14$-row table.

(3) Every element $w = ((x+\tfrac12, y+\tfrac12), r') \in e_\infty$ satisfies $r' \in \{0, \dots, d\}$ (for $0 \le r \le d-1$, $r' \in \{r, r+1\}$; for `init`, $r' = 0$; for `finalMZ`, $r' = d$) and $y \in \{-1, \dots, d-1\}$ (since $w$'s ancilla is either in $F_Z$ or adjacent to a qubit in $X_D^\infty$, which has $q_y \in \{0, \dots, d-1\}$). By (1), $w \in D$ iff $0 \le x \le d-2$. Since $|x(u) - x(v)| \le 1$ whenever $e_\infty = \{u, v\}$, having $|\sigma(\ell)| = 1$ forces $\{x(u), x(v)\}$ to be either $\{-1, 0\}$ or $\{d-2, d-1\}$ (disjoint since $d \ge 3$).

For $\lambda(\ell)$, sum $\hat{m}^\infty_{f, r'}$ over all $f \in F_Z^\infty$ with $x(f) < 0$ and all $r' \in \mathbb{Z}$ (a finite sum): telescoping in $r'$ gives
$$|\{w \in e_\infty : x(w) < 0\}| \equiv \sum_{f \in F_Z^\infty,\, x(f) < 0} |f \cap X_D^\infty| \pmod 2.$$
Each data qubit $q = (q_x, q_y) \in \mathbb{Z}^2$ belongs to exactly two faces of $F_Z^\infty$, one with $x = q_x - 1$ and one with $x = q_x$. Thus $q$ contributes $2 \equiv 0$ if $q_x < 0$, $1$ if $q_x = 0$, and $0$ if $q_x > 0$. Since $X_D^\infty \setminus Q_D$ has $q_x \in \{-1, d\}$, we obtain
$$\lambda(\ell) = |X_D^{\mathrm{fin}} \cap \{q_x = 0\}| \bmod 2 = |X_D^\infty \cap \{q_x = 0\}| \bmod 2 = |\{w \in e_\infty : x(w) < 0\}| \bmod 2.$$
Since $|e_\infty| \in \{0, 2\}$ and $|x(u) - x(v)| \le 1$, this equals $1$ iff $e_\infty = \{u, v\}$ with $\{x(u), x(v)\} = \{-1, 0\}$. (The same identity shows `RX` faults have $\sigma = \emptyset$ and $\lambda = 0$.)

(4) For every finite-circuit CNOT with an $XX$ fault: in `CX_Z_1` and `CX_Z_2`, $XX$ gives the same $e_\infty$ as `idle0` on the same data qubit $q \in Q_D$ in round $r$; in `CX_Z_3` (at $(x,y,r)$ on $q=(x,y)$), $XX$ gives the same $e_\infty$ as $X_q$ after step $2$ on $q$ (which is either `CX_Z_2` of $(x-1,y-1)$ or `idleD(r,2,q)`, since $q \in Q_D$); in `CX_Z_4` (on $q=(x+1,y)$), $XX$ gives the same $e_\infty$ as $X_q$ after step $1$ on $q$ (`CX_Z_1` of $(x+1,y-1)$ or `idleD(r,1,q)`); in `CX_X_1`, $XX$ gives $\emptyset$; in `CX_X_2` (on $q=(x,y-1)$ with $f_X = (x+\tfrac12, y-\tfrac12) \in F_X^{\mathrm{bulk}} \sqcup F_X^{x=d-1}$, so $(x,y) \in Q_D$), $XX$ gives the same $e_\infty$ as `idle0` on $(x,y)$; in `CX_X_3` (with $f_X \in F_X^{\mathrm{bulk}} \sqcup F_X^{x=0}$), $XX$ gives the same $e_\infty$ as $X_{f_X}$ after step $2$ (`CX_X_2` or `idleX(r,2,f_X)`); and in `CX_X_4`, $XX$ gives the same $e_\infty$ as $X_q$ in `CX_X_4`. (Note: in all cases, a single-qubit $X$ fault on the control immediately before the CNOT is literally $XX$ after the CNOT.) Each $w \in D$ has at most $12$ FCC neighbors in $\Lambda$; if $w$ has $x = 0$ (resp. $x = d-2$), at least $4$ of those $12$ neighbors have $x = -1$ (resp. $x = d-1$) and are replaced by a single boundary edge, so $\deg_{\tilde{G}}(w) \le 12$. Finally, every edge incident to $B_L$ attaches to $x = 0$, every edge incident to $B_R$ attaches to $x = d-2$, and every interior edge changes $x$ by at most $1$, so any $B_L$-to-$B_R$ path has at least $1 + (d-2) + 1 = d$ edges; conversely, the $d$ data qubits $(0,0), (1,0), \dots, (d-1,0)$ at `idle0` of round $0$ form a path of length $d$ from $B_L$ to $B_R$. $\square$

*(Remark on $Z_L$ decoding and representatives.)* For each $\ell \in F \cap \mathcal{L}$ with $\sigma(\ell) \neq \emptyset$, let $e(\ell) \in E(\tilde{G})$ be the unique edge corresponding to $\sigma(\ell)$ (and $e(\ell) = \emptyset$ if $\sigma(\ell) = \emptyset$). Set $E^* \coloneqq \bigoplus_{\ell \in F \cap \mathcal{L},\, e(\ell) \neq \emptyset} \{e(\ell)\}$ and let $E_{B_L}$ (resp. $E_{B_R}$) be the set of edges incident to $B_L$ (resp. $B_R$). By Lemma 1(3), $T = \{v \in D : \deg_{E^*}(v) \text{ is odd}\}$ and $z_L = |E^* \cap E_{B_L}| \bmod 2$. Every edge $e \in E(\tilde{G})$ has a unique, unambiguous logical-$Z$ parity $\mathbf{1}[e \in E_{B_L}]$. When the decoder returns a correction edge set $R' \subseteq E(\tilde{G})$ matching $T$ (i.e., $\deg_{R'}(v) \equiv \mathbf{1}[v \in T] \pmod 2$ for all $v \in D$), the decoded logical $Z$ outcome is $z_L \oplus (|R' \cap E_{B_L}| \bmod 2)$, which is flipped iff $|(R' \oplus E^*) \cap E_{B_L}|$ is odd. (If another representative $Z'_L = Z_L \prod_{f \in S} Z_f$ is used and each edge $e \in R'$ applies a physical fault realizing $e$, then $R' \oplus E^*$ leaves all $\hat{m}_{f, r} = 0$, hence by telescoping all $m_{f, d} = 0$, so the decoded outcome is identical.)

---

## 3. Union-Find Dynamics, Boundary Splitting, and Parity Invariant

Let $\tilde{G} = (V, E)$ be *any* finite simple undirected graph whose vertex set is partitioned as $V = D \sqcup B$ with $B = B_L \sqcup B_R$, such that every vertex in $B$ has degree $1$ and its unique neighbor lies in $D$. (This holds for the split-boundary $Z$-detector graph of Lemma 1.) Let $G$ be obtained from $\tilde{G}$ by an arbitrary quotient (identification) of vertices within $B$ — covering distinct boundary leaves, two boundary vertices $b_L$ and $b_R$, or even a single shared boundary vertex $b$ (and, if desired, also identifying $B$ with boundary vertices of the disjoint $X$-detector graph).

Recall the formal UF growth rule of [1]: given an active detector set $T \subseteq D$, initialize $\mathcal{K}_0 = \{\{v\} : v \in T\}$ as pairwise disjoint subsets of $V \cup E$. A cluster $c \subseteq V \cup E$ is *valid* if $|c \cap T|$ is even or $c \cap B \neq \emptyset$, and *invalid* (*active*) otherwise. In step $t = 0, 1, 2, \dots$, replace each active cluster $c \in \mathcal{K}_t$ by
$$c' \coloneqq c \cup \{v \in V : \exists e \in c \cap E \text{ incident to } v\} \cup \{e \in E : \exists v \in c \cap V \text{ incident to } e\},$$
leave each valid cluster unchanged ($c' \coloneqq c$), and merge clusters whose sets $c'$ intersect (taking connected components of the intersection relation on $V \cup E$) to obtain $\mathcal{K}_{t+1}$. Stop at the first step $t_{\max}$ when all clusters in $\mathcal{K}_{t_{\max}}$ are valid. (Termination is guaranteed since every active step strictly enlarges $\bigcup_{c \in \mathcal{K}_t} c$ or merges clusters: if $c' = c$ for an active $c$, then $c \cap V$ would be a whole connected component of $\tilde{G}$ disjoint from $B$ with $|c \cap T|$ odd, impossible when $T = \{v \in D : \deg_{E^*}(v) \text{ is odd}\}$ by the handshaking lemma.)

**Lemma 2 (Boundary-splitting equivalence).**
*Let $\mathcal{K}_t$ and $\mathcal{K}_t^G$ be the UF cluster families at step $t$ on $\tilde{G}$ and on the quotient $G$ (identifying $D$ and $E$ in both graphs, and writing $B_G$ for the boundary vertices of $G$). Then for every $t \ge 0$:*
1. *The non-boundary clusters match identically: $\{c \in \mathcal{K}_t : c \cap B = \emptyset\} = \{c \in \mathcal{K}_t^G : c \cap B_G = \emptyset\}$. In particular, the active clusters are identical and both runs stop at the same $t_{\max}$.*
2. *Every boundary-containing cluster $c_G$ of $\mathcal{K}_t^G$ satisfies $c_G \cap (D \cup E) = \bigcup_{c \in \mathcal{S}} (c \cap (D \cup E))$ for some subset $\mathcal{S} \subseteq \{c \in \mathcal{K}_t : c \cap B \neq \emptyset\}$, and these subsets partition $\{c \in \mathcal{K}_t : c \cap B \neq \emptyset\}$.*

*Proof.* By induction on $t$. At $t = 0$, $T \subseteq D$ so there are no boundary-containing clusters and both families are $\{\{v\} : v \in T\}$. Assume (1)–(2) at step $t$. Only active clusters grow; by (1) they are identical subsets of $D \cup E$. For an active $c$, its grown set $c'$ in $G$ is obtained from its grown set in $\tilde{G}$ simply by applying the quotient map $q : B \to B_G$ to $c' \cap B$ (so $c' \cap (D \cup E)$ is identical, and $c'$ meets $B_G$ iff it meets $B$). Valid clusters do not grow, so by (2) the family of grown sets in $G$ is obtained from the family of grown sets in $\tilde{G}$ by applying $q$ to boundary vertices (and pre-merging the boundary-containing blocks $\mathcal{S}$). Two grown sets in $G$ can share an element of $B_G$ only if *both* already contain a boundary vertex; hence any connected component of the intersection graph that contains *no* boundary vertex is identical in $\tilde{G}$ and $G$, proving (1) at $t+1$. Every remaining component in $G$ is a union of boundary-containing components of $\tilde{G}$ (with $q$ applied to $B$), proving (2) at $t+1$. (If a disjoint $X$-detector graph also shares $B_G$, its clusters touch $D \cup E$ nowhere and only merge with boundary-containing clusters across $B_G$: then (1) holds when restricted to non-boundary clusters meeting $D \cup E$, (2) holds allowing $\mathcal{S} = \emptyset$ for purely-$X$ boundary-containing clusters, the combined run stops at some $t_{\max}^G \ge t_{\max}$, and steps $t \in [t_{\max}, t_{\max}^G)$ have no active clusters in $D \cup E$ and can only further merge boundary-containing blocks across $B_G$, keeping (1)–(2) valid at $t_{\max}^G$ with $\mathcal{K}_{t_{\max}^G} \coloneqq \mathcal{K}_{t_{\max}}$.) $\square$

We now work exclusively on $\tilde{G} = (V, E)$. Say a cluster $c \subseteq V \cup E$ has:
- *parity $0$* if every $e \in c \cap E$ has both endpoints in $c \cap V$;
- *parity $1$* if every $v \in c \cap V$ has all incident edges of $E$ in $c \cap E$.

(A cluster spanning a full connected component of $\tilde{G}$ has both parities, and cannot be active.) For each $t \in \{0, \dots, t_{\max}\}$, let $\mathcal{C}_t$ be the partition of $V$ consisting of $c \cap V$ for each $c \in \mathcal{K}_t$ together with $\{v\}$ for each $v \in V$ not in any cluster of $\mathcal{K}_t$. Let $\mathcal{A}_t \subseteq \mathcal{C}_t$ be the set of active vertex sets:
$$\mathcal{A}_t \coloneqq \{S \in \mathcal{C}_t : |S \cap T| \text{ is odd and } S \cap B = \emptyset\}$$
(note that unvisited singletons $\{v\}$ have $v \notin T$, so they are not in $\mathcal{A}_t$). Let $E_t^{\mathrm{full}} \coloneqq \{e = \{u, v\} \in E : \exists c \in \mathcal{K}_t \text{ with } u, v, e \in c\}$. For $S \subseteq V$, write $\delta(S) \coloneqq \{e = \{u, v\} \in E : |\{u, v\} \cap S| = 1\}$.

**Lemma 3 (Parity invariant, dual feasibility, and tightness).**
*Assume $T = \{v \in D : \deg_{E^*}(v) \text{ is odd}\}$ for some $E^* \subseteq E$. Then:*
1. *For every $t \in \{0, \dots, t_{\max}\}$: (a) every $c \in \mathcal{K}_t$ has parity $0$ or parity $1$, and every $e \in c \cap E$ has at least one endpoint in $c \cap V$; (b) every active $c \in \mathcal{K}_t$ has parity $t \bmod 2$; and (c) for every $S \in \mathcal{C}_t$, the subgraph $(S, E_t^{\mathrm{full}}[S])$ is connected.*
2. *For every edge $e \in E$, define $\mathrm{cross}(e) \coloneqq \sum_{t=0}^{t_{\max}-1} |\{A \in \mathcal{A}_t : e \in \delta(A)\}|$. Then $\mathrm{cross}(e) \le 2$ for all $e \in E$.*
3. *If $e = \{u, v\} \in E_{t^*+1}^{\mathrm{full}} \setminus E_{t^*}^{\mathrm{full}}$ and $u, v$ lie in distinct blocks of $\mathcal{C}_{t^*}$, then $\mathrm{cross}(e) = 2$.*
4. *If $e = \{u, v\}$ belongs to $c \cap E$ for some $c \in \mathcal{K}_{t_{\max}}$ and $u, v$ never lie in the same block of $\mathcal{A}_t$ for any $t$, then $\mathrm{cross}(e) \ge 1$.*

*Proof.*
(1) By induction on $t$. At $t = 0$, every $c = \{v\}$ has $c \cap E = \emptyset$ (parity $0$), and every $S \in \mathcal{C}_0$ is a singleton (connected). Assume (a)–(c) at step $t < t_{\max}$.

*Case $t$ even:* Every active $c \in \mathcal{K}_t$ has parity $0$, so growing $c$ adds no new vertices ($c' \cap V = c \cap V$) and adds precisely all edges incident to $c \cap V$; hence $c'$ has parity $1$, and every $e \in c' \cap E$ has an endpoint in $c' \cap V$. Suppose an active $c'$ intersects a valid $c_0 \in \mathcal{K}_t$ of parity $0$. Since $c \cap c_0 = \emptyset$ and $c' \cap V = c \cap V$, there is an edge $e \in (c' \setminus c) \cap (c_0 \cap E)$. Then $e$ is incident to some $u \in c \cap V$; since $c_0$ has parity $0$, $u \in c_0 \cap V$, contradicting $c \cap c_0 = \emptyset$. Thus $c'$ can only intersect other grown active clusters (parity $1$) or valid clusters of parity $1$. A union of parity-$1$ clusters has parity $1$, so every newly formed (and in particular every active) cluster in $\mathcal{K}_{t+1}$ has parity $1 = (t+1) \bmod 2$. Moreover, whenever two distinct grown clusters $c_1', c_2'$ intersect, they share some $e = \{u, v\} \in E$ (as their vertex sets are disjoint); by (a) and disjointness of $c_1' \cap V, c_2' \cap V$, one endpoint lies in $c_1' \cap V$ and the other in $c_2' \cap V$, so $e \in E_{t+1}^{\mathrm{full}}$ links their connected vertex sets. Thus (c) holds at $t+1$.

*Case $t$ odd:* Every active $c \in \mathcal{K}_t$ has parity $1$, so growing $c$ adds no new edges ($c' \cap E = c \cap E$) and adds all endpoints of edges in $c \cap E$; hence $c'$ has parity $0$. Every newly added vertex $v \in c' \setminus c$ is incident to some $e = \{u, v\} \in c \cap E$ with $u \in c \cap V$ (by (a)), so $e \in E_{t+1}^{\mathrm{full}}$ connects $v$ to $c \cap V$; hence $(c' \cap V, E_{t+1}^{\mathrm{full}}[c' \cap V])$ is connected. Suppose an active $c'$ intersects a valid $c_0 \in \mathcal{K}_t$ of parity $1$. Since $c \cap c_0 = \emptyset$ and $c' \cap E = c \cap E$, there is a vertex $v \in (c' \setminus c) \cap (c_0 \cap V)$, incident to some $e \in c \cap E$; since $c_0$ has parity $1$, $e \in c_0 \cap E$, contradicting $c \cap c_0 = \emptyset$. Thus $c'$ can only intersect parity-$0$ clusters, so every merged (and every active) cluster in $\mathcal{K}_{t+1}$ has parity $0 = (t+1) \bmod 2$. Merging clusters that share a vertex preserves connectivity of $E_{t+1}^{\mathrm{full}}[S]$, proving (c).

(2) Fix $e = \{u, v\} \in E$ and consider its two *half-edges* $h_u = (u, e)$ and $h_v = (v, e)$. Say $h_w$ ($w \in \{u, v\}$) is *covered* at step $t$ if some $c \in \mathcal{K}_t$ contains both $w$ and $e$. Once covered, a half-edge stays covered for all later steps (clusters only grow and merge). Consider any pair $(t, A)$ with $A = c \cap V \in \mathcal{A}_t$ and $e \in \delta(A)$; without loss of generality $u \in A$ and $v \notin A$.
- If $t$ is even, $c$ has parity $0$, so $e \notin c$ (else $v \in c$). Thus $h_u$ is *not* covered at step $t$, and becomes covered at step $t+1$ (since $u, e \in c'$). Assign $\psi(t, A) \coloneqq h_u$. Since $c$ is the unique cluster containing $u$ at step $t$, no other $A' \in \mathcal{A}_t$ maps to $h_u$.
- If $t$ is odd, $c$ has parity $1$, so $e \in c$ (as $u \in c$). Since $v \notin c$, $h_v$ is *not* covered at step $t$, and becomes covered at step $t+1$ (since $v, e \in c'$). Assign $\psi(t, A) \coloneqq h_v$. Since $c$ is the unique cluster containing $e$ at step $t$, no other $A' \in \mathcal{A}_t$ maps to $h_v$.

Because $\psi(t, A)$ transitions from uncovered at $t$ to covered at $t+1$, pairs at different steps cannot map to the same half-edge either. Hence $\psi$ is injective into $\{h_u, h_v\}$, so $\mathrm{cross}(e) \le 2$.

(3) Suppose $e = \{u, v\} \in E_{t^*+1}^{\mathrm{full}} \setminus E_{t^*}^{\mathrm{full}}$ and $u, v$ lie in distinct blocks of $\mathcal{C}_{t^*}$ (hence in distinct blocks of $\mathcal{C}_t$ for all $t \le t^*$). At $t = 0$ neither $h_u$ nor $h_v$ is covered; at $t = t^*+1$ both are covered. For each $w \in \{u, v\}$ (let $\bar{w}$ be the other endpoint), let $t \le t^*$ be the unique step at which $h_w$ becomes covered, so at step $t+1$ both $w$ and $e$ lie in a single cluster $\hat{c} \in \mathcal{K}_{t+1}$ that is not an unchanged valid cluster of $\mathcal{K}_t$. Since valid clusters of $\mathcal{K}_t$ are pairwise disjoint and do not grow, $\hat{c}$ contains at least one grown active cluster; by the proof of (1), every grown cluster $c'$ merged into $\hat{c}$ has parity $(t+1) \bmod 2$.
- If $t$ is even, let $c'$ be the grown cluster merged into $\hat{c}$ containing $w$. Then $w \in c \cap V$ (no vertices are added at even $t$) and $c'$ has parity $1$, so $e \in c'$. Since $h_w$ was uncovered at $t$, $e \notin c$, so $c$ was active at step $t$. Since $\bar{w} \notin c \cap V$, $e \in \delta(c \cap V)$ and $\psi(t, c \cap V) = h_w$.
- If $t$ is odd, let $c'$ be the grown cluster merged into $\hat{c}$ containing $e$. Then $e \in c \cap E$ (no edges are added at odd $t$) and $c'$ has parity $0$, so $w \in c'$. Since $h_w$ was uncovered at $t$, $w \notin c$, so $c$ was active at step $t$. By (1a), $\bar{w} \in c \cap V$, so $e \in \delta(c \cap V)$ and $\psi(t, c \cap V) = h_w$.

Thus $\psi$ is surjective onto $\{h_u, h_v\}$, giving $\mathrm{cross}(e) = 2$.

(4) Since $e \notin \bigcup \mathcal{K}_0$ and $e \in \bigcup \mathcal{K}_{t_{\max}}$, let $t$ be the first step with $e \in \bigcup \mathcal{K}_{t+1}$. Then some active $c \in \mathcal{K}_t$ contains at least one endpoint of $e$. By hypothesis $c \cap V$ does not contain both $u$ and $v$, so $e \in \delta(c \cap V)$ and $\mathrm{cross}(e) \ge 1$. $\square$

*(Remark on the half-edge counter formulation.)* Lemma 3(1) also implies that the $V \cup E$ rule of [1] coincides step-for-step with the standard unweighted simultaneous half-edge counter rule of Delfosse and Nickerson [2] (each edge starts at counter $0$, increments by $1$ per endpoint in an active cluster capped at $2$, and merges endpoints when its counter reaches $2$). Indeed, by induction on $t$, an edge $e = \{u, v\}$ has counter equal to its number $\nu_t(e) \in \{0, 1, 2\}$ of covered half-edges: then $\{e : \nu_t(e) = 2\} = E_t^{\mathrm{full}}$, whose connected components on $V$ are precisely $\mathcal{C}_t$ by Lemma 3(1c) (giving the same active vertex sets $\mathcal{A}_t$). At step $t$, let $k \in \{0, 1, 2\}$ be the number of endpoints of $e$ in $\bigcup \mathcal{A}_t$. If $\nu_t(e) = 2$, both stay $2$. If $t$ is even and $\nu_t(e) < 2$, each endpoint $w \in \{u, v\}$ in an active (parity-$0$) cluster has $h_w$ uncovered at $t$ and newly covered at $t+1$ (including a chord with both $u, v$ in the same active cluster, where $\nu_t(e) = 0$, $k = 2$, and $\nu_{t+1}(e) = 2$), while no other half-edge becomes covered, so $\nu_{t+1}(e) = \nu_t(e) + k \le 2$. If $t$ is odd and $\nu_t(e) < 2$, we cannot have $k = 2$ (two distinct parity-$1$ clusters cannot both contain $e$, and if $u, v$ lay in the same parity-$1$ cluster then $e$ would lie in it and $\nu_t(e) = 2$); if $k = 1$ (say $u$ active), then $e$ lies in $u$'s parity-$1$ cluster so $\nu_t(e) = 1$ and $h_v$ becomes covered, giving $\nu_{t+1}(e) = 2$; and if $k = 0$, $\nu_{t+1}(e) = \nu_t(e)$ (also verified with an independent union-find in `verify.py`, Check 5).

---

## 4. The Primal-Dual Connected Witness Lemma

**Lemma 4 (Connected witness).**
*Let $\tilde{G} = (V, E)$ with $V = D \sqcup B_L \sqcup B_R$ and its boundary quotient $G$ be as in Section 3, and let $E^* \subseteq E$ with $T = \{v \in D : \deg_{E^*}(v) \text{ is odd}\}$. Suppose the UF decoder on $G$ terminates at $\mathcal{K}_{t_{\max}}^G$ (or $\mathcal{K}_{t_{\max}^G}^G$ if a disjoint $X$-detector graph shares $B_G$, in which case let $R'$ be the restriction of the combined correction to $E$) and an erasure decoder outputs a correction $R' \subseteq E$ such that:*
- *$\deg_{R'}(v) \equiv \mathbf{1}[v \in T] \pmod 2$ for every $v \in D$;*
- *for every $e \in R'$, there is a final cluster $c_G$ of the UF run on $G$ containing $e$ and both of its endpoints in $G$; and*
- *$|(R' \oplus E^*) \cap E_{B_L}|$ is odd (a logical error).*

*Then there exist edge sets $W_F \subseteq E$ and $W_E \subseteq E^*$ such that the subgraph $W = (V(W), W_F \cup W_E)$ (where $V(W)$ is the set of endpoints of $W_F \cup W_E$) is connected, intersects both $B_L$ and $B_R$, and satisfies*
$$|W_F| \le 2|W_E|. \tag{3}$$

*Proof.*
**Step 1: Boundary-separated growth forest $F$.** (Within this proof, $F$ denotes a forest of $\tilde{G}$, not the random fault set of Section 2.) We inductively build forests $F_0 \subseteq F_1 \subseteq \dots \subseteq F_{t_{\max}} \eqqcolon F$ on $V$, with $F_t \subseteq E_t^{\mathrm{full}}$, maintaining the invariant that:
- (i) no edge of $F_t$ joins distinct blocks of $\mathcal{C}_t$;
- (ii) every $S \in \mathcal{C}_t$ with $S \cap B = \emptyset$ is a single connected component of $(V, F_t)$;
- (iii) every $S \in \mathcal{C}_t$ with $S \cap B \neq \emptyset$ is partitioned into $|S \cap B|$ connected components of $(V, F_t)$, each containing exactly one vertex of $B$.

At $t = 0$, $F_0 = \emptyset$ satisfies (i)–(iii). Given $F_t$, scan the edges $e = \{u, v\} \in E_{t+1}^{\mathrm{full}} \setminus E_t^{\mathrm{full}}$ in any order, adding $e$ to the current forest whenever $u$ and $v$ lie in distinct connected components and *not both* components contain a vertex of $B$. (Equivalently, run Kruskal's algorithm inside each $S' \in \mathcal{C}_{t+1}$ after contracting $S' \cap B$ to a single vertex.) By Lemma 3(1c), $(S', E_{t+1}^{\mathrm{full}}[S'])$ is connected for every $S' \in \mathcal{C}_{t+1}$, and no edge of $E_t^{\mathrm{full}}$ can join a non-boundary component of $(V, F_t)$ to another component by (ii)–(iii) at step $t$, so upon finishing, $F_{t+1}$ satisfies (i)–(iii). Moreover, every edge $e = \{u, v\} \in F_{t+1} \setminus F_t$ had at least one endpoint in a non-boundary component of the current forest, hence in a non-boundary block of $\mathcal{C}_t$; by (ii), $u$ and $v$ could not lie in the same block of $\mathcal{C}_t$. Therefore, by Lemma 3(3), $\mathrm{cross}(e) = 2$ for every $e \in F$.

For each $t \in \{0, \dots, t_{\max}-1\}$, let $\mathcal{F}_t$ be the partition of $V$ into the connected components of $(V, F_t)$. Clearly $\mathcal{F}_s$ refines $\mathcal{F}_t$ whenever $s \le t$. By (ii)–(iii), $\mathcal{F}_t = \mathcal{A}_t \sqcup \mathcal{I}_t \sqcup \mathcal{U}_t$, where:
- $\mathcal{A}_t = \{X \in \mathcal{F}_t : X \cap B = \emptyset,\, |X \cap T| \text{ odd}\}$ (identical to the active blocks of $\mathcal{C}_t$);
- $\mathcal{I}_t = \{X \in \mathcal{F}_t : X \cap B = \emptyset,\, |X \cap T| \text{ even}\}$;
- $\mathcal{U}_t = \{X \in \mathcal{F}_t : |X \cap B| = 1\}$.

**Step 2: Reference $T$-join $R \subseteq F$.** For each connected component $K$ of $(V, F)$: if $K \cap B = \emptyset$, then $K \in \mathcal{C}_{t_{\max}}$ is valid so $|K \cap T|$ is even, and there is a unique subset $R_K \subseteq F[K]$ whose odd-degree vertices are $K \cap T$; if $K \cap B = \{b\}$, there is a unique subset $R_K \subseteq F[K]$ whose odd-degree vertices are $K \cap T$ (when $|K \cap T|$ is even) or $(K \cap T) \cup \{b\}$ (when $|K \cap T|$ is odd). (Both are obtained by standard leaf-to-root peeling of the tree $F[K]$, rooted at $b$ in the second case.) Set $R \coloneqq \bigcup_K R_K \subseteq F$. Then $\deg_R(v) \equiv \mathbf{1}[v \in T] \equiv \deg_{E^*}(v) \pmod 2$ for every $v \in D$.

Let $\mathcal{P}$ be the set of connected components (with at least one edge) of $(V, R \cup E^*)$. For each $S \in \mathcal{P}$, write $R_S \coloneqq E(S) \cap R$ and $E_S \coloneqq E(S) \cap E^*$. Then $\{R_S : S \in \mathcal{P}\}$ disjointly decomposes $R$ (allowing empty parts, e.g., when $S$ is a pure-$E^*$ cycle), $\{E_S : S \in \mathcal{P}\}$ disjointly decomposes $E^*$, and for every $S \in \mathcal{P}$ and every $X \subseteq D$, summing $\deg_{R_S}(v) \equiv \deg_{E_S}(v) \pmod 2$ over $v \in X$ (internal edges count twice) yields
$$|R_S \cap \delta(X)| \equiv |E_S \cap \delta(X)| \pmod 2. \tag{4}$$

**Step 3: Initialization (Case A vs. Case B).** Partition $V = V_L \sqcup V_R \sqcup V_0$, where $V_L$ (resp. $V_R$) is the union of all components of $(V, F)$ meeting $B_L$ (resp. $B_R$), and $V_0$ is the union of all non-boundary components of $(V, F)$.

- *Case A:* There exists an edge $e^* = \{u, v\} \in R'$ with $u \in V_L$ and $v \in V_R$. By hypothesis and Lemma 2, $e^*$ belongs to $c \cap E$ for some $c \in \mathcal{K}_{t_{\max}}$. Since $u$ and $v$ lie in distinct components of $(V, F)$, they never lie in the same block of $\mathcal{A}_t$ (by (ii)), so $\mathrm{cross}(e^*) \ge 1$ by Lemma 3(4). Moreover, $F' \coloneqq F \cup \{e^*\}$ is a forest in which the merged component containing $e^*$ meets $B$ in exactly two vertices, say $b_L \in B_L$ and $b_R \in B_R$, and every other component meets $B$ in at most one vertex. Let $P_0$ be the unique simple path in $F'$ from $b_L$ to $b_R$. Initialize $\mathcal{S} \coloneqq \emptyset$, $W_F \coloneqq P_0$, and $W_E \coloneqq \emptyset$.

- *Case B:* No edge of $R'$ joins $V_L$ to $V_R$. We claim $R' \cap \delta(V_L) = \emptyset$. Indeed, take any $e = \{u, v\} \in R'$ with $u \in V_L$; then the images of $u, v$ in $G$ and $e$ lie in some final cluster $c_G$ of the UF run on $G$. Either $u \in B_L$, or $u \in D$ belongs to a boundary-containing cluster of $\mathcal{K}_{t_{\max}}$; by Lemma 2, in either case $c_G$ contains a boundary vertex of $G$, so $v$ cannot lie in $V_0$ (as $V_0 \subseteq D$ is disjoint from all boundary-containing clusters of $\mathcal{K}_{t_{\max}}$). Since $v \notin V_R$ by assumption, $v \in V_L$. Also $R \cap \delta(V_L) = \emptyset$ because $R \subseteq F$. Hence $(R' \oplus R) \cap \delta(V_L) = \emptyset$. Every vertex $v \in V_L \cap D$ has even degree in $R' \oplus R$, and $V_L \cap B = B_L$ (each of degree $1$ in $\tilde{G}$), so by the handshaking lemma on $(V_L, (R' \oplus R)[V_L])$, $|(R' \oplus R) \cap E_{B_L}|$ is even. Since $|(R' \oplus E^*) \cap E_{B_L}|$ is odd, $|(R \oplus E^*) \cap E_{B_L}|$ is also odd.

  Because $R \oplus E^* = \bigsqcup_{S \in \mathcal{P}} (R_S \oplus E_S)$, some $S_0 \in \mathcal{P}$ has $|(R_{S_0} \oplus E_{S_0}) \cap E_{B_L}|$ odd. Every vertex of $V(S_0) \cap D$ has even degree in $R_{S_0} \oplus E_{S_0}$, so by the handshaking lemma $|(R_{S_0} \oplus E_{S_0}) \cap (E_{B_L} \cup E_{B_R})|$ is even; hence $|(R_{S_0} \oplus E_{S_0}) \cap E_{B_R}|$ is also odd. Thus $S_0$ meets both $B_L$ and $B_R$. Set $F' \coloneqq F$ and initialize $\mathcal{S} \coloneqq \{S_0\}$, $W_F \coloneqq R_{S_0}$, and $W_E \coloneqq E_{S_0}$.

**Step 4: Closure loop.** Write $R_{\mathcal{S}} \coloneqq \bigcup_{S \in \mathcal{S}} R_S$ and $W_E = \bigcup_{S \in \mathcal{S}} E_S$. We maintain the following invariants:
- (I1) $R_{\mathcal{S}} \subseteq W_F \subseteq F'$;
- (I2) $(V(W_F \cup W_E), W_F \cup W_E)$ is connected and meets both $B_L$ and $B_R$;
- (I3) for every $s \in \{0, \dots, t_{\max}-1\}$ and every $J \in \mathcal{I}_s$, if $|W_F \cap \delta(J)| = 1$, then $|R_{\mathcal{S}} \cap \delta(J)| = 1$.

Check initialization: (I1) and (I2) are immediate. For (I3), in Case A, $P_0$ is a simple path with endpoints $b_L, b_R \in B$, and $J \cap B = \emptyset$, so $|P_0 \cap \delta(J)|$ is even (never $1$); in Case B, $W_F = R_{\mathcal{S}}$.

Repeat while either of the following violations exists for some $t \in \{0, \dots, t_{\max}-1\}$:
- *Rule 1 (inactive leaf):* Some $X \in \mathcal{I}_t$ has $|W_F \cap \delta(X)| = 1$. By (I3), $|R_{\mathcal{S}} \cap \delta(X)| = 1$. Since $X \subseteq D$ and $|X \cap T|$ is even, $|R \cap \delta(X)| \equiv |X \cap T| \equiv 0 \pmod 2$. Since $R = \bigsqcup_{S \in \mathcal{P}} R_S$, there exists $S \in \mathcal{P} \setminus \mathcal{S}$ with $|R_S \cap \delta(X)|$ odd, hence $\ge 1$.
- *Rule 2 (unpaid active cluster):* Some $X \in \mathcal{A}_t$ has $|W_F \cap \delta(X)| \ge 1$ and $|W_E \cap \delta(X)| = 0$. Since $X \subseteq D$ and $|X \cap T|$ is odd, $|E^* \cap \delta(X)| \equiv |X \cap T| \equiv 1 \pmod 2$. Since $E^* = \bigsqcup_{S \in \mathcal{P}} E_S$ and $|W_E \cap \delta(X)| = 0$, there exists $S \in \mathcal{P} \setminus \mathcal{S}$ with $|E_S \cap \delta(X)|$ odd. By (4), $|R_S \cap \delta(X)|$ is also odd, hence $\ge 1$.

In either rule, pick $e_1 \in W_F \cap \delta(X)$ with endpoint $x \in X$, and $e_2 \in R_S \cap \delta(X)$ with endpoint $y \in X$. Since $X \in \mathcal{F}_t$, $(X, F_t[X])$ is a tree; let $P_{xy} \subseteq F_t[X]$ be the unique simple path from $x$ to $y$ (empty if $x = y$). Update
$$\mathcal{S}^{\mathrm{new}} \coloneqq \mathcal{S} \cup \{S\}, \qquad W_F^{\mathrm{new}} \coloneqq W_F \cup R_S \cup P_{xy}, \qquad W_E^{\mathrm{new}} \coloneqq W_E \cup E_S.$$

We verify (I1)–(I3) are preserved. (I1) holds since $R_S \subseteq F \subseteq F'$ and $P_{xy} \subseteq F_t \subseteq F'$. (I2) holds since $x \in V(W_F \cup W_E)$, $y \in V(S)$, $S$ is connected, and $P_{xy}$ joins $x$ to $y$. For (I3), suppose for contradiction that some $s \in \{0, \dots, t_{\max}-1\}$ and $J \in \mathcal{I}_s$ satisfy $|W_F^{\mathrm{new}} \cap \delta(J)| = 1$ and $|R_{\mathcal{S}^{\mathrm{new}}} \cap \delta(J)| = 0$. Let $e$ be the unique edge of $W_F^{\mathrm{new}} \cap \delta(J)$. If $e \in W_F$, then $|W_F \cap \delta(J)| = 1$, so (I3) for $W_F$ gives $|R_{\mathcal{S}} \cap \delta(J)| = 1$, contradicting $R_{\mathcal{S}} \subseteq R_{\mathcal{S}^{\mathrm{new}}}$. Since also $e \notin R_S \subseteq R_{\mathcal{S}^{\mathrm{new}}}$, we must have $e \in P_{xy} \cap \delta(J)$ and $|P_{xy} \cap \delta(J)| = 1$. In particular $P_{xy}$ is nonempty and meets both $J$ and $V \setminus J$. Because $P_{xy} \subseteq F_t[X]$, we cannot have $s \ge t$ (then $\mathcal{F}_t$ refines $\mathcal{F}_s$, so either $X \subseteq J$ or $X \cap J = \emptyset$, forcing $P_{xy} \cap \delta(J) = \emptyset$). Hence $s < t$, so $\mathcal{F}_s$ refines $\mathcal{F}_t$, and since $J$ meets $X$ we have $J \subseteq X$. Because $P_{xy}$ is a simple path from $x$ to $y$ crossing $\delta(J)$ once (an odd number of times), exactly one of $x, y$ lies in $J$:
- if $x \in J$, then since $J \subseteq X$ and $e_1 \in W_F \cap \delta(X)$ is incident to $x$, we have $e_1 \in W_F^{\mathrm{new}} \cap \delta(J)$ with $e_1 \neq e$ (as $e_1 \in \delta(X)$ whereas $e \in F_t[X]$);
- if $y \in J$, then similarly $e_2 \in R_S \cap \delta(X)$ satisfies $e_2 \in W_F^{\mathrm{new}} \cap \delta(J)$ with $e_2 \neq e$.

Both contradict $|W_F^{\mathrm{new}} \cap \delta(J)| = 1$. Thus (I3) holds. Since $|\mathcal{S}|$ increases by $1$ each iteration and $|\mathcal{P}| < \infty$, the loop terminates.

**Step 5: Primal-dual counting.** At termination, fix any $t \in \{0, \dots, t_{\max}-1\}$. Since $F_t \subseteq F'$ and $F'$ is a forest, contracting every block of $\mathcal{F}_t$ (i.e., contracting the subforest $F_t$) turns $F'$ into a simple forest. Restricting to the edges of $W_F \setminus F_t$ yields a forest $H_t$ on vertex set $\mathcal{F}_t$ in which $\deg_{H_t}(X) = |W_F \cap \delta(X)|$ for every $X \in \mathcal{F}_t$.

Let $Q$ be any connected component of $H_t$ with at least one edge, and partition $V(Q) = A_Q \sqcup I_Q \sqcup U_Q$ according to $\mathcal{F}_t = \mathcal{A}_t \sqcup \mathcal{I}_t \sqcup \mathcal{U}_t$. Every node in $V(Q)$ has $\deg_{H_t} \ge 1$. Because Rule 1 does not apply, every $X \in I_Q$ has $\deg_{H_t}(X) \ge 2$. Every $X \in U_Q$ contains a distinct vertex of $B$, and all of $V(Q)$ lies inside a single connected component of $(V, F')$; by Step 3, every component of $(V, F')$ contains at most $2$ vertices of $B$, so $|U_Q| \le 2$. Since $Q$ is a tree,
$$\sum_{A \in A_Q} \deg_{H_t}(A) = 2(|A_Q| + |I_Q| + |U_Q| - 1) - \sum_{X \in I_Q} \deg_{H_t}(X) - \sum_{X \in U_Q} \deg_{H_t}(X) \le 2|A_Q| + |U_Q| - 2 \le 2|A_Q|.$$
Let $\mathcal{A}_t^* \coloneqq \{A \in \mathcal{A}_t : |W_F \cap \delta(A)| \ge 1\}$. Summing over all nontrivial components $Q$ of $H_t$ gives
$$\sum_{A \in \mathcal{A}_t^*} |W_F \cap \delta(A)| \le 2|\mathcal{A}_t^*|. \tag{5}$$

On the other hand, every edge of $W_F \cap F$ has $\mathrm{cross}(e) = 2$, and in Case A the single extra edge $e^* \in W_F \setminus F$ has $\mathrm{cross}(e^*) \ge 1$ (in Case B, $W_F \subseteq F$). Therefore $\sum_{e \in W_F} \mathrm{cross}(e) \ge 2|W_F| - 1$. Because Rule 2 does not apply, $|W_E \cap \delta(A)| \ge 1$ for every $A \in \mathcal{A}_t^*$. Combining (5) with Lemma 3(2),
$$2|W_F| - 1 \le \sum_{e \in W_F} \mathrm{cross}(e) = \sum_{t=0}^{t_{\max}-1} \sum_{A \in \mathcal{A}_t^*} |W_F \cap \delta(A)| \le 2 \sum_{t=0}^{t_{\max}-1} |\mathcal{A}_t^*| \le 2 \sum_{t=0}^{t_{\max}-1} \sum_{A \in \mathcal{A}_t^*} |W_E \cap \delta(A)| \le 2 \sum_{e \in W_E} \mathrm{cross}(e) \le 4|W_E|.$$
Hence $2|W_F| \le 4|W_E| + 1$. Since $|W_F|$ and $|W_E|$ are integers, $|W_F| \le 2|W_E|$. $\square$

*(Remark.)* Even if an erasure decoder were permitted to use an edge $e \notin c_G \cap E$ whose two endpoints both lie in $c_G \cap V(G)$, the only change is $\mathrm{cross}(e^*) \ge 0$, giving $|W_F| \le 2|W_E| + 1$; this changes only the constant prefactor in Theorem 1 (and $\lceil d/3 \rceil$ to $\lceil (d-1)/3 \rceil$), leaving $p_0$ unchanged.

---

## 5. Random-Shift Cube Covering and Proof of Theorem 1

### 5.1. Counting $6$-connected subsets of $\mathbb{Z}^3$

Call a finite subset $\mathcal{A} \subset \mathbb{Z}^3$ *$6$-connected* if it is connected in the standard nearest-neighbor graph on $\mathbb{Z}^3$ (edges between points at $\ell_1$-distance $1$).

**Lemma 5 (Lattice-animal bound).**
*For every $C_0 \in \mathbb{Z}^3$ and every integer $c \ge 1$, the number of $6$-connected subsets $\mathcal{A} \subset \mathbb{Z}^3$ of size $c$ whose lexicographically smallest element is $C_0$ is at most $\frac{1}{4}\mu^c$, where $\mu \coloneqq \frac{3125}{256} = \frac{5^5}{4^4}$.*

*Proof.* Order the six unit vectors as $u_1, \dots, u_6 = (+1,0,0), (0,+1,0), (0,0,+1), (-1,0,0), (0,-1,0), (0,0,-1)$. For each $i \in \{1,\dots,6\}$, let $\tau_i : \{1,2,3,4,5\} \to \{u_1,\dots,u_6\} \setminus \{-u_i\}$ be the order-preserving bijection. Given such a set $\mathcal{A}$, take a deterministic breadth-first spanning tree $T_{\mathcal{A}}$ of $\mathcal{A}$ rooted at $C_0$. Assign the root $C_0$ the incoming vector $u_1$ (since $C_0$ is lexicographically smallest in $\mathcal{A}$, $C_0 - u_1 \notin \mathcal{A}$), and assign each non-root node $w$ with parent $p$ the incoming vector $w - p$. At every node $p$ with incoming vector $u_i$, every child $w = p + u_j$ satisfies $u_j \neq -u_i$, so placing $w$ in slot $\tau_i^{-1}(u_j) \in \{1,\dots,5\}$ encodes $T_{\mathcal{A}}$ as a rooted subtree of size $c$ of the infinite labeled $5$-ary tree (where each node has $5$ ordered, distinguishable child slots). From $C_0$ and this $5$-ary subtree, the coordinates of all nodes are recovered uniquely top-down, so $\mathcal{A}$ is recovered uniquely.

Let $a_c$ be the number of rooted subtrees of size $c$ of the infinite labeled $5$-ary tree, and for $h \ge 0$ let $g_h(z) = \sum_{T} z^{|T|}$ summed over all (possibly empty) rooted subtrees of height at most $h$ (where the empty tree has height $0$ and size $0$, and a single root has height $1$). Then $g_0(z) = 1$ and $g_{h+1}(z) = 1 + z\, g_h(z)^5$. At $z = \mu^{-1} = 4^4/5^5$, induction gives $g_h(z) \le 5/4$ for all $h \ge 0$: $g_0(z) = 1 \le 5/4$, and
$$g_{h+1}(z) \le 1 + \frac{4^4}{5^5}\left(\frac{5}{4}\right)^5 = 1 + \frac{1}{4} = \frac{5}{4}.$$
Every subtree of size $c \ge 1$ has height at most $c$, so $1 + a_c z^c \le g_c(z) \le 5/4$, giving $a_c \le \frac{1}{4}\mu^c$. $\square$

### 5.2. Locations trapped by a cube

For an even integer $M \ge 2$ and any cube $Q = [X_0, X_0+M) \times [Y_0, Y_0+M) \times [Z_0, Z_0+M) \subset \mathbb{Z}^3$, define
$$\mathcal{L}_\infty(Q) \coloneqq \{\tilde{\ell} \in \mathcal{L}_\infty : H(\tilde{\ell}) \cap Q \neq \emptyset\},$$
where $H(\tilde{\ell}) \subset \Lambda$ is the hitting set from the table in Section 2.3.

**Lemma 6 (Exact cube location count).**
*For every even integer $M \ge 2$ and every cube $Q$ of side length $M$ in $\mathbb{Z}^3$,*
$$|\mathcal{L}_\infty(Q)| = L_M \coloneqq 7M^3 + 6M^2 - 3M.$$

*Proof.* Each of the $14$ location types is indexed bijectively by $v \in \Lambda$.
- For each of the $8$ single-edge types, $H(v) = \{v + \alpha\}$ for a fixed $\alpha \in \Lambda$. Since $v \mapsto v + \alpha$ is a bijection on $\Lambda$, the count is $|Q \cap \Lambda|$. For each of the $M^2$ pairs $(X, Z) \in [X_0, X_0+M) \times [Z_0, Z_0+M)$, the $M$ consecutive integers $Y \in [Y_0, Y_0+M)$ contain exactly $M/2$ values with $X + Y + Z$ even (as $M$ is even). Thus $|Q \cap \Lambda| = M^3/2$.
- For each of the $6$ triangle types, $H(v) = \{v, v + \delta\}$ with $\delta = (\delta_X, 0, 1)$ and $\delta_X \in \{+1, -1\}$. We have $H(v) \cap Q \neq \emptyset$ iff $v \in Q \cup (Q - \delta)$. Writing $I_X = [X_0, X_0+M)$ and $I_Z = [Z_0, Z_0+M)$, we have $Q \cup (Q - \delta) = \{(X, Y, Z) : (X, Z) \in S_{XZ},\, Y \in [Y_0, Y_0+M)\}$, where $S_{XZ} = (I_X \times I_Z) \cup ((I_X - \delta_X) \times (I_Z - 1))$. Since $|I_X \cap (I_X - \delta_X)| = |I_Z \cap (I_Z - 1)| = M - 1$, inclusion-exclusion gives $|S_{XZ}| = 2M^2 - (M-1)^2 = M^2 + 2M - 1$. Again, for each $(X, Z) \in S_{XZ}$, exactly $M/2$ values of $Y \in [Y_0, Y_0+M)$ satisfy $X + Y + Z \equiv 0 \pmod 2$, so $|(Q \cup (Q - \delta)) \cap \Lambda| = \frac{M}{2}(M^2 + 2M - 1)$.

Summing gives $8 \cdot \frac{M^3}{2} + 6 \cdot \frac{M}{2}(M^2 + 2M - 1) = 7M^3 + 6M^2 - 3M$. $\square$

### 5.3. Proof of Theorem 1

Fix an odd $d \ge 3$ and an even $M \ge 2$ (we will set $M = 8$). For each shift $s = (s_X, s_Y, s_Z) \in \{0, 1, \dots, M-1\}^3$, define $\pi_s : \mathbb{Z}^3 \to \mathbb{Z}^3$ by
$$\pi_s(X, Y, Z) \coloneqq \left(\left\lfloor \frac{X + s_X}{M} \right\rfloor,\, \left\lfloor \frac{Y + s_Y}{M} \right\rfloor,\, \left\lfloor \frac{Z + s_Z}{M} \right\rfloor\right).$$
Each fiber $\pi_s^{-1}(C)$ is a cube of side length $M$ in $\mathbb{Z}^3$. For $\mathcal{A} \subset \mathbb{Z}^3$, let $\mathcal{L}_s(\mathcal{A}) \coloneqq \{\ell \in \mathcal{L} : \iota(\ell) \in \bigcup_{C \in \mathcal{A}} \mathcal{L}_\infty(\pi_s^{-1}(C))\}$. By injectivity of $\iota$ (Lemma 1(1)) and Lemma 6, $|\mathcal{L}_s(\mathcal{A})| \le |\mathcal{A}| \cdot L_M$.

Suppose a realization of $(F, \{P_\ell\}_{\ell \in F})$ (and any randomness in the $X$-measurements or the erasure decoder) causes a logical error. By Lemma 4, there exist $W_F \subseteq E$ and $W_E \subseteq E^*$ such that $W = (V(W), W_F \cup W_E)$ is connected, meets both $B_L$ and $B_R$, and satisfies $|W_F| \le 2|W_E|$. Set $k \coloneqq |W_E|$. By Lemma 1(4), $d = \mathrm{dist}_{\tilde{G}}(B_L, B_R) \le |W_F \cup W_E| \le |W_F| + |W_E| \le 3k$, so $k \ge \lceil d/3 \rceil$.

Because $E^* = \bigoplus_{\ell \in F \cap \mathcal{L},\, e(\ell) \neq \emptyset} \{e(\ell)\}$, for each $e \in W_E$ there exists at least one $\ell_e \in F \cap \mathcal{L}$ with $e(\ell_e) = e$. Since each $\ell$ maps to at most one edge $e(\ell)$, the locations $\ell_e$ ($e \in W_E$) are pairwise distinct, so $L \coloneqq \{\ell_e : e \in W_E\} \subseteq F$ satisfies $|L| = k$.

Delete from $W$ all edges in $W_F \setminus W_E$ incident to $B$ together with their $B$-endpoints, obtaining $W'$. Since every vertex of $B$ has degree $1$ in $\tilde{G}$, $W'$ remains connected, contains all of $W_E$ (hence is nonempty as $k \ge 1$), and satisfies $|E(W')| \le 3k$. Choose a spanning tree $T_W$ of $W'$; then $|E(T_W)| \le 3k$ and $V(T_W) = V(W')$. Define $\phi : V(T_W) \to \Lambda$ by:
- $\phi(w) \coloneqq \phi_\infty(w)$ for $w \in V(T_W) \cap D$;
- for $b \in V(T_W) \cap B$, let $e = \{w, b\} \in W_E$ be the unique edge of $W'$ incident to $b$, let $e_\infty(\ell_e) = \{w, u\}$ be the infinite-circuit detector pair of the realized fault at $\ell_e$ (Lemma 1(2)), and set $\phi(b) \coloneqq \phi_\infty(u)$.

By Lemma 1(2), every edge $e = \{p, q\} \in E(T_W)$ satisfies $\|\phi(p) - \phi(q)\|_1 = 2$ and $\|\phi(p) - \phi(q)\|_\infty = 1$. Moreover, for every $e \in W_E$, both points of $\phi_\infty(e_\infty(\ell_e))$ lie in $\phi(V(T_W))$, so $H(\iota(\ell_e)) \cap \phi(V(T_W)) \neq \emptyset$.

Fix an arbitrary ordering $(p, q)$ of the endpoints of each edge $e \in E(T_W)$ (independent of the shift $s$), and subdivide $e$ by inserting a midpoint mapped to $z_1(e) \in \mathbb{Z}^3$ obtained from $\phi(p)$ by changing the first coordinate (in order $X, Y, Z$) in which $\phi(p)$ and $\phi(q)$ differ to match $\phi(q)$. This gives a tree $\widehat{T}$ with $2|E(T_W)| \le 6k$ edges and a map $\hat{\phi} : V(\widehat{T}) \to \mathbb{Z}^3$ sending every edge of $\widehat{T}$ to a pair of points at $\ell_1$-distance $1$. For each shift $s \in \{0, \dots, M-1\}^3$, let $\mathcal{A}_s \coloneqq \pi_s(\hat{\phi}(V(\widehat{T})))$.
- Every edge $\{a, b\} \in E(\widehat{T})$ satisfies $\|\pi_s(\hat{\phi}(a)) - \pi_s(\hat{\phi}(b))\|_1 \in \{0, 1\}$, so $\mathcal{A}_s$ is $6$-connected.
- Rooting $\widehat{T}$ arbitrarily, each non-root vertex contributes a new element to $\mathcal{A}_s$ only if its $\pi_s$-image differs from its parent's, so $|\mathcal{A}_s| \le 1 + \sum_{\{a,b\} \in E(\widehat{T})} \mathbf{1}[\pi_s(\hat{\phi}(a)) \neq \pi_s(\hat{\phi}(b))]$.
- For any two integers $m$ and $m+1$, $\lfloor (m + t)/M \rfloor \neq \lfloor (m + 1 + t)/M \rfloor$ iff $m + 1 + t \equiv 0 \pmod M$, which holds for exactly $1$ of the $M$ values $t \in \{0, \dots, M-1\}$. Thus each edge of $\widehat{T}$ is separated by $\pi_s$ for exactly $M^2$ of the $M^3$ shifts $s$.

Averaging over all $s \in \{0, \dots, M-1\}^3$ gives
$$\frac{1}{M^3} \sum_{s \in \{0,\dots,M-1\}^3} |\mathcal{A}_s| \le 1 + \frac{|E(\widehat{T})|}{M} \le 1 + \frac{6k}{M}.$$
Hence there exists $s \in \{0, \dots, M-1\}^3$ such that $c \coloneqq |\mathcal{A}_s| \le 1 + \lfloor 6k/M \rfloor$. For this $s$, every $\ell_e \in L$ satisfies $H(\iota(\ell_e)) \cap \phi(V(T_W)) \neq \emptyset$, so $L \subseteq \mathcal{L}_s(\mathcal{A}_s)$. Furthermore, every $w \in D$ has $x \in [0, d-2]$, $y \in [-1, d-1]$, $r \in [0, d]$, hence $\phi_\infty(w) \in [-1, 2d-1] \times [0, d-2] \times [0, d]$. Every point of $\hat{\phi}(V(\widehat{T}))$ lies within $\ell_\infty$-distance $1$ of $\phi_\infty(D)$, hence in the box $\Omega_d \coloneqq [-2, 2d] \times [-1, d-1] \times [-1, d+1]$ of size $|\Omega_d| = (2d+3)(d+1)(d+3)$. Thus the lexicographically smallest element $C_0$ of $\mathcal{A}_s$ lies in $\pi_s(\Omega_d)$, which has at most $|\Omega_d|$ elements.

Therefore, whenever a logical error occurs, there exist $s \in \{0, \dots, M-1\}^3$, $C_0 \in \pi_s(\Omega_d)$, $k \ge \lceil d/3 \rceil$, $c \in \{1, \dots, 1 + \lfloor 6k/M \rfloor\}$, a $6$-connected set $\mathcal{A} \subset \mathbb{Z}^3$ of size $c$ with lexicographically smallest element $C_0$, and a subset $L \subseteq \mathcal{L}_s(\mathcal{A})$ of size $k$ such that $F \supseteq L$. Applying the union bound, $\mathbb{P}[F \supseteq L] \le p^k$, Lemma 5, and $|\mathcal{L}_s(\mathcal{A})| \le c L_M$, we obtain for every $u > 0$ (using $\binom{N}{k} \le (1+u)^N u^{-k}$ from the binomial theorem, with $\binom{N}{k} = 0$ if $k > N$):
$$\mathbb{P}[\text{logical error}] \le M^3 |\Omega_d| \sum_{k = \lceil d/3 \rceil}^{\infty} \left(\frac{p}{u}\right)^k \sum_{c=1}^{1 + \lfloor 6k/M \rfloor} \frac{1}{4} \left(\mu (1+u)^{L_M}\right)^c.$$
Set $R_M \coloneqq \mu (1+u)^{L_M} > \mu = \frac{3125}{256} > 2$. For any integer $C \ge 1$,
$$\sum_{c=1}^{C} \frac{1}{4} R_M^c = \frac{R_M^{C+1} - R_M}{4(R_M - 1)} < \frac{R_M}{4(R_M - 1)} R_M^C < \frac{1}{2} R_M^C < R_M^C.$$
Since $R_M > 1$ and $1 + \lfloor 6k/M \rfloor \le 1 + 6k/M$, this gives
$$\mathbb{P}[\text{logical error}] \le M^3 |\Omega_d| R_M \sum_{k = \lceil d/3 \rceil}^{\infty} \left(\frac{p\, R_M^{6/M}}{u}\right)^k. \tag{6}$$

Now take $M = 8$, so $L_8 = 7 \cdot 8^3 + 6 \cdot 8^2 - 3 \cdot 8 = 3944$ and $\frac{6}{M} L_8 = \frac{3}{4} \cdot 3944 = 2958$. Choose $u = \frac{1}{2957}$, so $1 + u = \frac{2958}{2957}$ and
$$\frac{u}{R_8^{3/4}} = \frac{1}{2957} \left(\frac{256}{3125}\right)^{3/4} \left(\frac{2957}{2958}\right)^{2958} = \left(\frac{256}{3125}\right)^{3/4} \frac{2957^{2957}}{2958^{2958}} = p_0.$$
Exact integer arithmetic (`verify.py`, Check 4) confirms:
- $190468^4 \cdot 3125^3 \cdot 2958^{4 \cdot 2958} < 10^{40} \cdot 256^3 \cdot 2957^{4 \cdot 2957} < 190469^4 \cdot 3125^3 \cdot 2958^{4 \cdot 2958}$, i.e., $1.90468 \times 10^{-5} < p_0 < 1.90469 \times 10^{-5}$;
- $3125 \cdot 2958^{3944} < 50 \cdot 256 \cdot 2957^{3944}$, i.e., $R_8 < 50$, so $M^3 R_8 < 512 \cdot 50 = 25600$.

(For a short hand-checkable verification of $p_0 > 1.904 \times 10^{-5}$: since $1 + x < e^x$ for $x > 0$, we have $2958^{2958}/2957^{2957} = 2958(1 + 1/2957)^{2957} < 2958\,e$, while $e < \sum_{n=0}^{7} \frac{1}{n!} + \frac{1}{7 \cdot 7!} < \frac{27183}{10000}$ and $(1904 \cdot 2958 \cdot 27183)^4 \cdot 3125^3 < 10^{48} \cdot 256^3$, also checked in `verify.py`.)

Since the right-hand side of (6) is independent of the noise law of rate $p$, taking the supremum over all noise laws of rate $p$ and summing the geometric series for $p \in [0, p_0)$ yields Theorem 1. $\square$

### 5.4. Single-qubit-wire location convention

If each CNOT gate is instead split into two separate single-qubit fault locations (one per output wire, each carrying an arbitrary Pauli in $\{I, X, Y, Z\}$), then from the $14$-row table each unit cell of $\mathcal{L}_\infty$ has $6$ non-CNOT single-edge locations plus $2 \cdot 4 = 8$ from `CX_Z_1..4` plus $2 + 2 + 2 + 1 = 7$ nontrivial single-edge locations from `CX_X_1..4` (as $X_{f_X}$ after `CX_X_4` gives $\emptyset$), totaling $21$ single-edge locations per unit cell (each with a $1$-vertex hitting set). In the finite circuit, the $f_X$ output wire of `CX_X_4` and `idleX(r, 4, f_X)` (for $f_X \in F_X^{x=d-1}$) map to the omitted $22$nd wire ($X_{f_X}$ after `CX_X_4`), which produces $e_\infty = \emptyset$ and $\lambda = 0$ by Lemma 1(2)–(3), so they are discarded alongside `RX` and `MX`. Each remaining finite-circuit wire location injects into these $21$ nontrivial types identically to Lemma 1(1) (mapping `idleD`, `idleX`, `idleZ` to the corresponding wire of the missing CNOT). Thus $L_M^{\mathrm{wire}} = 21 M^3 / 2$; at $M = 8$, $L_8^{\mathrm{wire}} = 5376$, $\frac{3}{4} L_8^{\mathrm{wire}} = 4032$, and taking $u = 1/4031$ in (6) gives $p_0^{\mathrm{wire}} = (256/3125)^{3/4} \cdot 4031^{4031}/4032^{4032} \in (1.39727 \times 10^{-5}, 1.39728 \times 10^{-5})$ (`verify.py`, Check 4).

---

## References

1. S. Yoshida, E. Lake, and H. Yamasaki, *Proof of a finite threshold for the union-find decoder*, arXiv:2602.20238v2 (2026), https://arxiv.org/abs/2602.20238. (Opened and checked: full LaTeX source of v2, including Definition 2, Theorem 3, Remark 10, Supplementary Information S1, Eqs. (S1)–(S10), Lemma S1, and Figs. 1 and S1.)
2. N. Delfosse and N. H. Nickerson, *Almost-linear time decoding algorithm for topological codes*, Quantum **5**, 595 (2021), arXiv:1709.06218, https://arxiv.org/abs/1709.06218, DOI: 10.22331/q-2021-12-02-595. (Cited only for background on the half-edge counter formulation; no theorem from [2] is invoked in the proof.)
