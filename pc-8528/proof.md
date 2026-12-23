# Domain-Uniform and Explicit Large-$n$ Exponential Decay of Loop Lengths in the Honeycomb Loop $O(n)$ Model (PC-8528)

**Status:** Partial result on Physics Commons problem PC-8528 (`PC-008528`, [https://openrsi.foundation/openrsi-physics/#commons/p/PC-8528](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8528)).

## 1. Introduction, setup, and main results

### 1.1. Lattice coordinates and the loop $O(n)$ model

Identify the triangular lattice $\mathbb{T}$ with $\mathbb{Z}^2$, embedded in $\mathbb{R}^2$ via $\Phi(i,j) := i e_1 + j e_2$, where $e_1 = (1,0)$ and $e_2 = (1/2, \sqrt{3}/2)$. Its six nearest-neighbor vectors in counterclockwise (CCW) cyclic order are
$$
d_0 = (1,0),\quad d_1 = (0,1),\quad d_2 = (-1,1),\quad d_3 = (-1,0),\quad d_4 = (0,-1),\quad d_5 = (1,-1),
$$
and we write $E_6 := \{d_0, d_1, d_2, d_3, d_4, d_5\}$. Two elements $z, z' \in \mathbb{T}$ are adjacent in $\mathbb{T}$ if and only if $z' - z \in E_6$. Fix the proper $3$-coloring $\operatorname{col}(i,j) := (i - j) \bmod 3 \in \{0,1,2\}$ and set $\mathbb{T}^{\mathsf{c}} := \{z \in \mathbb{T} : \operatorname{col}(z) = \mathsf{c}\}$ for $\mathsf{c} \in \{0,1,2\}$ (every $d_r \in E_6$ changes $i - j$ by $\pm 1 \bmod 3$; in particular, adding $d_0$ sends $\mathbb{T}^{\mathsf{c}}$ to $\mathbb{T}^{\mathsf{c}+1 \bmod 3}$).

The hexagonal (honeycomb) lattice $\mathbb{H} = (V(\mathbb{H}), E(\mathbb{H}))$ is the planar dual of $\mathbb{T}$, with vertex set $V(\mathbb{H}) := \mathbb{Z}^2 \times \{0,1\}$:
- $(i,j,0)$ sits at $\Phi(i,j) + \frac{1}{3}(e_1 + e_2)$, the centroid of the triangle $\{(i,j), (i+1,j), (i,j+1)\}$ of $\mathbb{T}$, and has neighbors $(i,j,1)$, $(i-1,j,1)$, $(i,j-1,1)$ in CCW order (angles $30^\circ, 150^\circ, 270^\circ$);
- $(i,j,1)$ sits at $\Phi(i,j) + \frac{2}{3}(e_1 + e_2)$, the centroid of the triangle $\{(i+1,j), (i,j+1), (i+1,j+1)\}$ of $\mathbb{T}$, and has neighbors $(i,j,0)$, $(i+1,j,0)$, $(i,j+1,0)$ in CCW order (angles $210^\circ, 330^\circ, 90^\circ$).

Each $z = (a,b) \in \mathbb{T}$ represents a hexagonal face of $\mathbb{H}$ (called a *hexagon*), bordered by the six vertices
$$
V(z) := \bigl\{(a,b,0), (a-1,b,1), (a-1,b,0), (a-1,b-1,1), (a,b-1,0), (a,b-1,1)\bigr\}
$$
(listed in CCW order) and the six edges $E(z)$ joining consecutive vertices of $V(z)$. Each edge $e \in E(\mathbb{H})$ crosses a unique dual edge $\{z, z'\}$ of $\mathbb{T}$, written $e = \{z, z'\}^*$. Two hexagons $z, z' \in \mathbb{T}$ satisfy $V(z) \cap V(z') \neq \emptyset$ if and only if $z = z'$ or $z, z'$ are adjacent in $\mathbb{T}$ (in the latter case $V(z) \cap V(z')$ consists of the two endpoints of $\{z, z'\}^*$).

The graph $\mathbb{H}$ is $3$-regular, bipartite (with parts $\mathbb{Z}^2 \times \{0\}$ and $\mathbb{Z}^2 \times \{1\}$), and arc-transitive: translations by $\mathbb{T}$ act transitively on each part, the $60^\circ$ CCW rotation $(i,j) \mapsto (-j, i+j)$ of $\mathbb{T}$ generates the sixfold rotations of $\mathbb{H}$ (including the $180^\circ$ rotation $(i,j,s) \mapsto (-i-1, -j-1, 1-s)$ swapping the two parts, and the $120^\circ$ rotations permuting the three edges at a vertex), and every such Euclidean isometry preserves faces and maps the proper $3$-coloring to a permutation of $\{0,1,2\}$. For $v \in V(\mathbb{H})$ we write $N_{\mathbb{H}}(v)$ for its three neighbors in $\mathbb{H}$; for a subset $S \subset V(\mathbb{H})$ (or a subgraph $L$ with vertex set $V(L)$) we write $N_{\mathbb{H}}(S) := \{w \in V(\mathbb{H}) \setminus S : N_{\mathbb{H}}(w) \cap S \neq \emptyset\}$ and $E(S) := \{\{u,v\} \in E(\mathbb{H}) : u, v \in S\}$.

For a simple cycle (or *loop*) $C$ in $\mathbb{H}$, viewed as a simple closed polygonal curve in $\mathbb{R}^2$, let $D_C$ be the subgraph of $\mathbb{H}$ consisting of all edges of $\mathbb{H}$ lying on $C$ or in the bounded component of $\mathbb{R}^2 \setminus C$, together with their endpoints, and let $F_C \subset \mathbb{T}$ be the set of hexagons whose open faces lie in the bounded component of $\mathbb{R}^2 \setminus C$. A loop is *trivial* if it has length $6$ (so it equals $E(z)$ for a unique $z \in \mathbb{T}$ by Lemma 1.1 below). We consider three classes of finite subgraphs $D$ of $\mathbb{H}$:
1. A *simple-cycle domain* (the class in PC-8528) is a subgraph of the form $D = D_{C_0}$ for some simple cycle $C_0$ of $\mathbb{H}$.
2. A *cycle-filled subgraph* is a finite subgraph $D$ of $\mathbb{H}$ such that $D_C \subset D$ for every simple cycle $C \subset D$.
3. Following [DCPSS, Section 1], a *DCPSS domain* is a non-empty finite connected induced subgraph $D$ of $\mathbb{H}$ such that $V(\mathbb{H}) \setminus V(D)$ induces a connected subgraph of $\mathbb{H}$. For $\mathsf{c} \in \{0,1,2\}$, let $\omega_{\mathrm{gnd}}^{\mathsf{c}} := \bigcup_{z \in \mathbb{T}^{\mathsf{c}}} E(z)$ be the $\mathsf{c}$-phase ground state. A DCPSS domain $D$ is *of type $\mathsf{c}$* if every edge $\{u,v\} \in \omega_{\mathrm{gnd}}^{\mathsf{c}}$ satisfies either $u,v \in V(D)$ or $u,v \notin V(D)$.

Both simple-cycle domains and DCPSS domains are cycle-filled. Indeed, if $D = D_{C_0}$ and $C \subset D$ is a simple cycle, then the unbounded component of $\mathbb{R}^2 \setminus C_0$ is connected, unbounded, and disjoint from $C$, so it lies in the unbounded component of $\mathbb{R}^2 \setminus C$; hence every edge on or inside $C$ lies on or inside $C_0$, giving $D_C \subset D$. If $D$ is a DCPSS domain and $C \subset D$ is a simple cycle, then every vertex $v \in V(D_C) \setminus V(C)$ lies in the bounded component of $\mathbb{R}^2 \setminus C$, so every path in $\mathbb{H}$ from $v$ to the unbounded component meets $V(C) \subset V(D)$; since $V(\mathbb{H}) \setminus V(D)$ is infinite and connected in $\mathbb{H}$, we have $v \in V(D)$, and because $D$ is induced, $E(D_C) \subset E(D)$. (Note that a simple-cycle domain need not be induced, and even an induced simple-cycle domain can have disconnected complement in $\mathbb{H}$ if its boundary pinches a single exterior hexagon; a simple-cycle domain is a DCPSS domain of type $\mathsf{c}$ precisely when it is induced, has connected complement in $\mathbb{H}$, and splits no edge of $\omega_{\mathrm{gnd}}^{\mathsf{c}}$.)

For any finite subgraph $D$ of $\mathbb{H}$, let $\Omega(D)$ denote the set of *loop configurations* in $D$ (with vacant boundary conditions), i.e., edge subsets $\omega \subset E(D)$ in which every vertex of $D$ has degree $0$ or $2$. Equivalently (since $\mathbb{H}$ is $3$-regular), $\omega$ is the edge set of a collection of pairwise vertex-disjoint simple cycles in $D$. Write $L(\omega)$ for the number of cycles in $\omega$, $|\omega|$ for the number of edges in $\omega$, and $V(\omega)$ for the set of vertices of degree $2$ in $\omega$. For real $n > 0$ and finite $x > 0$, define the partition function and loop $O(n)$ probability measure on $\Omega(D)$ by
$$
Z_{D}(n,x) := \sum_{\omega \in \Omega(D)} n^{L(\omega)} x^{|\omega|}, \qquad
\mathbb{P}_{D,n,x}(\omega) := \frac{n^{L(\omega)} x^{|\omega|}}{Z_{D}(n,x)}.
$$
For $x = \infty$, following [DCPSS, Definition 1.3], $\mathbb{P}_{D,n,\infty}(\omega) := \lim_{x \to \infty} \mathbb{P}_{D,n,x}(\omega)$ is supported on $\Omega_{\max}(D) := \{\omega \in \Omega(D) : |\omega| = o_D\}$, where $o_D := \max_{\omega' \in \Omega(D)} |\omega'|$, with $\mathbb{P}_{D,n,\infty}(\omega) \propto n^{L(\omega)}$.

A cycle $C$ in $\mathbb{H}$ *surrounds* a vertex $u \in V(\mathbb{H})$ if every infinite simple path in $\mathbb{H}$ starting at $u$ contains a vertex of $C$ (in particular, if $u \in V(C)$, then $C$ surrounds $u$; note that in PC-8528 "infinite path" means an infinite simple path, and every infinite simple path is an infinite walk, so our upper bounds also hold under the stronger reading requiring every infinite walk to meet $C$). For $u \in V(D)$ and $k \ge 1$, write $\mathcal{S}_k(u)$ for the event that $\omega$ contains a cycle of length at least $k$ surrounding $u$.

### 1.2. Main results

For $n, x > 0$, define the sequence $(Z_m(n,x))_{m \ge 0}$ (the exact loop $O(n)$ partition function of an induced path of $m$ hexagons; see Lemma 2.2) by $Z_0(n,x) := 1$, $Z_1(n,x) := 1 + n x^6$, and
$$
Z_m(n,x) := (1 + x^4) Z_{m-1}(n,x) + (n x^6 - x^4) Z_{m-2}(n,x) \qquad (m \ge 2), \tag{1.1}
$$
and let
$$
\lambda_+(n,x) := \frac{1 + x^4 + \sqrt{(1 - x^4)^2 + 4 n x^6}}{2}. \tag{1.2}
$$
Let $\mu := \sqrt{2 + \sqrt{2}}$ be the connective constant of $\mathbb{H}$ ([DS, Theorem 1]). For $\theta \in (0, 1]$, define (in $(0, \infty]$)
$$
F_\theta(n,x) := \sum_{m=1}^{\infty} \left(\frac{(\mu^{1-\theta} x)^m}{Z_m(n,x)^{1/6}}\right)^{1/\theta}, \qquad F_1(n,x) = \sum_{m=1}^{\infty} \frac{x^m}{Z_m(n,x)^{1/6}}. \tag{1.3}
$$

**Theorem 1 (Domain-uniform exponential decay without sublattice restriction).**
Let $n_0 > 0$ and $x_0 > 0$. Suppose that any one of the following holds:
- *(a)* $F_1(n_0, x_0) < 1$ (proved with no external theorems);
- *(b)* $n_0 > (x_0 + x_0^{1/3} + 1)^6$ (in particular, for every $n_0 \ge 158$, one may take $x_0 = n_0^{1/6} - n_0^{1/18} - 1 > 0$);
- *(c)* $F_\theta(n_0, x_0) < 1$ for some $\theta \in (0, 1]$ (using [DS, Theorem 1] when $\theta < 1$).

Then there exist $c > 0$ and $K > 0$ (depending only on $(n_0, x_0)$ and $\theta$) such that for every $n \ge n_0$, every $x \in (0, x_0]$, every cycle-filled finite subgraph $D$ of $\mathbb{H}$ (in particular, every simple-cycle domain and every DCPSS domain), every $u \in V(D)$, and every integer $k \ge 1$,
$$
\mathbb{P}_{D,n,x}(\mathcal{S}_k(u)) \le K n \, e^{-c k}. \tag{1.4}
$$
In particular, the conclusion holds for every pair $(n_0, x_0) = (n_\theta, x_0)$ (via (c)) and every pair $(n_0, x_0) = (n_1, x_0)$ (via (a)) listed in Table 1.

| $x_0$ | $n_\theta$ | $\theta$ | Certified upper bound on $F_\theta(n_\theta, x_0)$ | $n_1$ | Certified upper bound on $F_1(n_1, x_0)$ |
| :--- | ---: | :---: | :---: | ---: | :---: |
| $1/\sqrt{3}$ | $16$ | $1/50$ | $0.8773079333$ | $54$ | $0.9974385663$ |
| $0.578$ | $16$ | $1/50$ | $0.9900632071$ | $54$ | $0.9986693363$ |
| $0.58$ | $17$ | $1/50$ | $0.9474417580$ | $55$ | $0.9995274519$ |
| $0.6$ | $27$ | $1/25$ | $0.8567922371$ | $68$ | $0.9992462563$ |
| $0.65$ | $52$ | $11/100$ | $0.9689260695$ | $101$ | $0.9990111760$ |
| $1/\sqrt{2}$ | $85$ | $9/50$ | $0.9945061738$ | $142$ | $0.9990496445$ |
| $0.8$ | $155$ | $29/100$ | $0.9976694858$ | $222$ | $0.9996446371$ |
| $1$ | $401$ | $12/25$ | $0.9998231260$ | $481$ | $0.9999704775$ |
| $1.5$ | $1870$ | $83/100$ | $0.9998882907$ | $1908$ | $0.9998973318$ |
| $5/3$ | $2711$ | $91/100$ | $0.9999826256$ | $2724$ | $0.9999732019$ |
| $2$ | $5092$ | $1$ | $0.9999420097$ | $5092$ | $0.9999420097$ |
| $3$ | $22254$ | $1$ | $0.9999852996$ | $22254$ | $0.9999852996$ |
| $5$ | $177850$ | $1$ | $0.9999998034$ | $177850$ | $0.9999998034$ |
| $10$ | $4370155$ | $1$ | $0.9999999090$ | $4370155$ | $0.9999999090$ |

*Table 1: Certified sufficient integer thresholds for Theorem 1 (all upper bounds rounded up to $10$ decimal places; exact rational verification in `verify.py`, Section 1, with truncation $M = 160$). For comparison, the closed form (b) gives $n > 729$ at $x_0 = 1$ and $n > (2 + 2^{1/3} + 1)^6 \in (5975, 5976)$ (so $n \ge 5976$) at $x_0 = 2$.*

**Theorem 2 (Explicit large-$n$ thresholds on type $\mathsf{c}$ domains).**
- *(a) (Large edge weights, $x \in [x_0, \infty]$.)* For each row $(x_0, n_0, \rho)$ of Table 2a, there exists $C > 0$ (depending only on the row) such that with $c := \frac{1}{2}\log \rho > 0$, for every $n \ge n_0$, every $x \in [x_0, \infty]$, every $\mathsf{c} \in \{0,1,2\}$, every DCPSS domain $D$ of type $\mathsf{c}$, every $u \in V(D)$, and every integer $k \ge 1$,
  $$
  \mathbb{P}_{D,n,x}(\mathcal{S}_k(u)) \le C e^{-c k}. \tag{1.5}
  $$
- *(b) (Fully packed limit, $x = \infty$.)* There exists an absolute constant $C > 0$ such that with $c := \frac{1}{2}\log(5001/5000) > 0$, for every $n \ge 160$, every $\mathsf{c} \in \{0,1,2\}$, every DCPSS domain $D$ of type $\mathsf{c}$, every $u \in V(D)$, and every integer $k \ge 1$,
  $$
  \mathbb{P}_{D,n,\infty}(\mathcal{S}_k(u)) \le C e^{-c k}. \tag{1.6}
  $$

| $x_0$ | $n_0$ | $\rho$ | $G_I$ | $G_L$ | $r_*$ | $2w_{\mathrm{iso}}(1+G_I) \le$ | $\mathrm{RHS}_I \le$ | $\mathrm{RHS}_L \le$ | $\mathrm{tail} \le$ |
| :---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $5/3$ | $2724$ | $10001/10000$ | $47/100$ | $4443/10000$ | $6073/2500$ | $0.472072$ | $0.46971548$ | $0.44407240$ | $0.00242935$ |
| $2$ | $1814$ | $10001/10000$ | $839/2000$ | $393/1000$ | $1483/625$ | $0.406512$ | $0.41933463$ | $0.39292185$ | $0.00630471$ |
| $3$ | $1022$ | $50001/50000$ | $3283/10000$ | $741/2500$ | $11329/5000$ | $0.279023$ | $0.32816414$ | $0.29636305$ | $0.01589242$ |
| $5$ | $705$ | $20001/20000$ | $2451/10000$ | $2199/10000$ | $109/50$ | $0.166951$ | $0.24497232$ | $0.21979269$ | $0.02171844$ |
| $10$ | $548$ | $100001/100000$ | $377/2000$ | $839/5000$ | $2121/1000$ | $0.083095$ | $0.18844821$ | $0.16776484$ | $0.02571908$ |
| $100$ | $445$ | $100001/100000$ | $1419/10000$ | $78/625$ | $259/125$ | $0.008266$ | $0.14182196$ | $0.12474518$ | $0.02892717$ |

*Table 2a: Certified sufficient thresholds and exact rational witnesses for Theorem 2(a) ($\ell_{\max} = 28$; upper bounds rounded up; verified in `verify.py`, Section 4). In decimal, $G_I = 0.47, 0.4195, 0.3283, 0.2451, 0.1885, 0.1419$ and $G_L = 0.4443, 0.393, 0.2964, 0.2199, 0.1678, 0.1248$, so $\mathrm{RHS}_I < G_I$ and $\mathrm{RHS}_L < G_L$ in every row. (The integers $n_0$ are certified sufficient thresholds, not claimed to be minimal.)*

| $x$ | $n_0$ | $\rho$ | $G$ | $r_*$ | $C_{\mathrm{fp}} \le$ | $\mathrm{RHS}_{\mathrm{fp}} \le$ | $\mathrm{tail} \le$ |
| :---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\infty$ | $160$ | $5001/5000$ | $9/40$ | $3757/2000$ | $2.04621734$ | $0.22477456$ | $0.02580395$ |

*Table 2b: Certified witness for Theorem 2(b) ($\ell_{\max} = 38$; $G = 9/40 = 0.225 > 0.22477456$; verified in `verify.py`, Section 4).*

Combining Theorem 1(a) on $(0, 5/3]$ (since every DCPSS domain is cycle-filled) with Theorem 2(a) on $[5/3, \infty]$ yields an explicit threshold for all edge weights on type $\mathsf{c}$ domains, without invoking [DS].

**Corollary 3 (All edge weights on type $\mathsf{c}$ domains for $n \ge 2724$).**
Set $c := \frac{1}{2}\log(200001/200000) > 0$. For every $n \ge 2724$, there exists $C = C(n) > 0$ such that for every $x \in (0, \infty]$, every $\mathsf{c} \in \{0,1,2\}$, every DCPSS domain $D$ of type $\mathsf{c}$, every $u \in V(D)$, and every integer $k \ge 1$,
$$
\mathbb{P}_{D,n,x}(\mathcal{S}_k(u)) \le C e^{-c k}.
$$

**Proposition 4 (Failure of $x$-uniformity of the decay rate on unrestricted simple-cycle domains).**
Let $n > 0$ and $x > 0$. Suppose there exist $C, c > 0$ such that $\mathbb{P}_{D,n,x}(\mathcal{S}_k(u)) \le C e^{-ck}$ for every simple-cycle domain $D$, every $u \in V(D)$, and every integer $k \ge 1$. Then
$$
c \le \frac{1}{4}\log\!\left(\frac{\lambda_+(n,x)}{x^4}\right). \tag{1.7}
$$
In particular, $c \le \frac{1}{4}\log(1 + \sqrt{n}/x)$ for all $x \ge 1$, and
$$
c \le \frac{1}{4}\log\!\left(1 + \frac{n x^2}{x^4 - 1}\right) \le \frac{n x^2}{4(x^4 - 1)} \qquad (x > 1).
$$

### 1.3. Relation to prior work and open cases

- **Unrestricted simple-cycle domains.** Taggi [Tag, Theorem 1] proved that on finite induced subgraphs the exponential-decay threshold satisfies $\lambda_c(n) > 1/\mu$ for all $n > 0$, and Glazman and Manolescu [GM, Theorem 1.1] proved exponential decay on all simple-cycle domains for every $n > 1$ and $x < 1/\sqrt{3} + \varepsilon(n)$. (Note: the PC-8528 catalog lists the venue of [GM] as *Commun. Math. Phys.* 381 (2021); the actual published record for `arXiv:1810.11302` is *Progress in Probability*, pp. 455–470 (2021), DOI `10.1007/978-3-030-60754-8_21`.) The FK-Ising enhancement in [GM, Section 4, Lemmas 4.1–4.2] requires $x < 1$ and uses $M := \max\{(n-1)^2, (n-1)^{-2}\} \ge 1$; as verified in `verify.py` (Section 1), its effective weight $\tilde{x}$ is strictly increasing in $M$ and already exceeds $1/\sqrt{3}$ at $x = 1/\sqrt{3} + 4.4 \times 10^{-5}$ for all $n > 1$ and at $x = 1/\sqrt{3} + 2 \times 10^{-7}$ for all $n \ge 16$, so that proof yields $\varepsilon(n) \le 4.4 \times 10^{-5}$ (and $\varepsilon(n) \le 2 \times 10^{-7}$ for $n \ge 16$). Theorem 1 removes the $x < 1$ barrier on all simple-cycle domains (and all cycle-filled subgraphs), establishing exponential decay up to $x = (1 - o(1)) n^{1/6}$ as $n \to \infty$, including $x \le 0.578$ ($> 1/\sqrt{3} + 6.4 \times 10^{-4}$) for $n \ge 16$, $x \le 1/\sqrt{2}$ for $n \ge 85$, $x \le 1$ for $n \ge 401$, and $x \le 2$ for $n \ge 5092$. Conversely, Proposition 4 shows that on unrestricted simple-cycle domains any uniform decay rate $c(n,x)$ must vanish as $x/\sqrt{n} \to \infty$, unlike the $x$-uniform rate in Corollary 3.
- **Type $\mathsf{c}$ domains.** Duminil-Copin, Peled, Samotij, and Spinka [DCPSS, Theorem 1.4] proved exponential decay on DCPSS domains of type $\mathsf{c}$ for all $x \in (0, \infty]$ and all $n \ge n_0$ for a non-explicit constant $n_0$ (see also the surveys/discussions in [PS] and [GHZ]). In the proof of [DCPSS, Lemma 2.20], combining the per-vertex preimage factor $2\sqrt{2}$, the connected-set bound $(5e)^{|V|-1}$ from [DCPSS, Lemma 1.10] on the $6$-regular graph $\mathbb{H}^\times$, and the weight factor $(n \min\{x^6, 1\})^{-|V|/15}$ already requires $n \min\{x^6, 1\} > (10\sqrt{2}\,e)^{15} \in (5.91 \times 10^{23}, 5.92 \times 10^{23})$ (and at $x = 1/\sqrt{3}$, $n > 27(10\sqrt{2}\,e)^{15} \in (1.59 \times 10^{25}, 1.60 \times 10^{25})$), even before the additional circuit- and loop-counting factors and the $n x^6 \ge n^{1/50}$ split in the proof of [DCPSS, Theorem 1.4]. Theorem 2 and Corollary 3 reuse the exact repair map of [DCPSS] and lower the threshold to $n \ge 2724$ for all $x \in (0, \infty]$ and $n \ge 160$ at $x = \infty$ via four ingredients: (i) retaining the exact per-loop weight $n^{1 - |L|/6}$ and isolated-vertex weight $(n^{1/6} x)^{-1}$ from [DCPSS, Lemma 2.17] and recovering $\sigma$ uniquely from $V$ (eliminating the separate sums over $\sigma$ and $L$); (ii) replacing $\mathbb{H}^\times$-connectivity by $\mathbb{H}$ plus deterministic forced jumps (Lemma 3.2); (iii) an inductive atom-level task-queue bound exploiting the excluded-hexagon rule, same-hexagon groups, symmetric conflict pairs, run-based tail bounds, and ten-gon mutual exclusion (Lemmas 3.3–3.5); and (iv) splicing with Theorem 1(a) at $x_0 = 5/3$ instead of $x \le 1/\sqrt{3}$.
- **What remains open.** The full conjecture of PC-8528 is neither proved nor disproved here. On unrestricted simple-cycle domains, the regime $x \ge 1/\sqrt{3} + \varepsilon(n)$ remains open whenever $F_\theta(n,x) \ge 1$ for all $\theta \in (0,1]$—in particular, for $n$ near $2$ (no $n < 16$ is certified in Table 1) and, at large $n$, for $x$ of order $n^{1/6}$ and larger (including whether domain-uniform decay holds at all finite $x > 0$ for fixed large $n$). On DCPSS domains of type $\mathsf{c}$, the regime $2 < n < 2724$ (above the Theorem 1 curve and below the Theorem 2(a) curve) and the regime $2 < n < 160$ at $x = \infty$ remain open. Also, Theorem 2 does not cover non-induced simple-cycle domains or simple-cycle domains with disconnected complement in $\mathbb{H}$, even if they split no edge of $\omega_{\mathrm{gnd}}^{\mathsf{c}}$ (whereas Theorem 1 covers all of them).

### 1.4. Elementary lattice properties

For $v = (i,j,s) \in V(\mathbb{H})$, its Euclidean first coordinate is $\mathrm{x}(v) = i + \frac{j + 1 + s}{2}$, so $2\mathrm{x}(v) = 2i + j + 1 + s \in \mathbb{Z}$. For any $u \in V(\mathbb{H})$, define the infinite path $R_+(u) = (r_0, r_1, r_2, \dots)$ with $r_0 = u$ by stepping $(i,j,0) \mapsto (i,j,1)$ and $(i,j,1) \mapsto (i+1,j,0)$, and define $R_-(u) = (r'_0, r'_1, r'_2, \dots)$ with $r'_0 = u$ by stepping $(i,j,1) \mapsto (i,j,0)$ and $(i,j,0) \mapsto (i-1,j,1)$.

**Lemma 1.1 (Cycle lengths and ray intersection).**
Let $C$ be a simple cycle of length $\ell$ in $\mathbb{H}$.
1. $\ell$ is even and either $\ell = 6$ (in which case $C = E(z)$ for a unique $z \in \mathbb{T}$) or $\ell \ge 10$. In particular, $\mathbb{H}$ has girth $6$.
2. If $C$ surrounds $u \in V(\mathbb{H})$, then $V(C) \cap \{r_0, r_1, \dots, r_{\ell/2}\} \neq \emptyset$.

*Proof.*
(1) Write $v_{\mathrm{int}} := |V(D_C) \setminus V(C)|$, $e_{\mathrm{int}} := |E(D_C) \setminus E(C)|$, $f := |F_C| \ge 1$, and let $r \ge 0$ be the number of vertices of $C$ of degree $3$ in $D_C$. Note that $D_C$ is connected (every face of $\mathbb{H}$ inside $C$ is a hexagon, and $D_C$ contains all vertices and edges of $\mathbb{H}$ in the closed bounded region enclosed by $C$), with $|V(D_C)| = \ell + v_{\mathrm{int}}$, $|E(D_C)| = \ell + e_{\mathrm{int}}$, and $f$ bounded faces (each a hexagon of $\mathbb{H}$). Euler's formula gives $v_{\mathrm{int}} - e_{\mathrm{int}} + f = 1$. Counting edge-face incidences on the $f$ bounded faces yields $6f = \ell + 2 e_{\mathrm{int}}$; counting endpoints of $E(D_C) \setminus E(C)$ yields $2 e_{\mathrm{int}} = 3 v_{\mathrm{int}} + r$ (every vertex in $V(D_C) \setminus V(C)$ has all three of its $\mathbb{H}$-edges in $E(D_C) \setminus E(C)$). Hence
$$
6 = 6 v_{\mathrm{int}} - 6 e_{\mathrm{int}} + 6f = (4 e_{\mathrm{int}} - 2r) - 6 e_{\mathrm{int}} + (\ell + 2 e_{\mathrm{int}}) = \ell - 2r,
$$
so $\ell = 6 + 2r \ge 6$ is even. If $\ell = 6$, then $r = 0$, so by connectedness of $D_C$ we have $v_{\mathrm{int}} = e_{\mathrm{int}} = 0$ and $f = 1$, hence $C = E(z)$ for the unique $z \in F_C$. If $\ell = 8$, then $r = 1$, so seven consecutive vertices of $C$ have degree $2$ in $D_C$; at each such vertex the two incident edges of $C$ border the same bounded face of $D_C$, forcing all eight edges of $C$ to border a single hexagon $z \in F_C$, contradicting $|E(z)| = 6$. Thus $\ell = 6$ or $\ell \ge 10$.

(2) Direct inspection of the three neighbor offsets of $(i,j,0)$ gives $2\mathrm{x}(w) - 2\mathrm{x}(v) \in \{1, -1, 0\}$ for every $\{v,w\} \in E(\mathbb{H})$, while $2\mathrm{x}(r_t) = 2\mathrm{x}(u) + t$ and $2\mathrm{x}(r'_t) = 2\mathrm{x}(u) - t$ for all $t \ge 0$. In particular, $R_+(u)$ and $R_-(u)$ are infinite simple paths in $\mathbb{H}$ starting at $u$. Since $C$ surrounds $u$, there exist $t, s \ge 0$ with $r_t \in V(C)$ and $r'_s \in V(C)$. One of the two arcs of $C$ between $r'_s$ and $r_t$ has at most $\ell/2$ edges, and each edge changes $2\mathrm{x}$ by at most $1$, so
$$
t \le t + s = 2\mathrm{x}(r_t) - 2\mathrm{x}(r'_s) \le \ell/2. \qquad \square
$$

---

## 2. Proof of Theorem 1 and Proposition 4

For a finite set of hexagons $S \subset \mathbb{T}$, define the subgraph $G(S)$ of $\mathbb{H}$ with $V(G(S)) := \bigcup_{z \in S} V(z)$ and $E(G(S)) := \bigcup_{z \in S} E(z)$ (with $Z_{G(\emptyset)}(n,x) = 1$, since $\Omega(G(\emptyset)) = \{\emptyset\}$). For $e = (a,b) \in E_6$, translation by $e$ maps $z \mapsto z + e$ on $\mathbb{T}$ and $(i,j,s) \mapsto (i+a, j+b, s)$ on $V(\mathbb{H})$, and extends to edges and subgraphs of $\mathbb{H}$.

**Lemma 2.1 (Single-cycle shift bound).**
Let $D$ be a cycle-filled finite subgraph of $\mathbb{H}$, let $C \subset D$ be a simple cycle of length $\ell$, and let $n, x > 0$. For each $e \in E_6$, set
$$
S_e(C) := \{z \in F_C : z - e \notin F_C\}.
$$
Then $\mathbb{P}_{D,n,x}(C \subset \omega) \le n x^\ell / Z_{G(S_e(C))}(n,x)$ for every $e \in E_6$, and consequently
$$
\mathbb{P}_{D,n,x}(C \subset \omega) \le \frac{n x^\ell}{\bigl(\prod_{e \in E_6} Z_{G(S_e(C))}(n,x)\bigr)^{1/6}}. \tag{2.1}
$$

*Proof.*
Let $H_{\mathrm{in}}$ be the subgraph of $D_C$ induced by $V_{\mathrm{in}} := V(D_C) \setminus V(C)$, and let $D_{\mathrm{out}}$ be the subgraph of $D$ induced by $V(D) \setminus V(D_C)$. Because $D$ is cycle-filled, $D_C \subset D$. If $\omega \in \Omega(D)$ satisfies $C \subset \omega$, then every other cycle $L$ of $\omega$ is vertex-disjoint from $C$; being connected in $\mathbb{R}^2 \setminus C$, $L$ lies either in the bounded component of $\mathbb{R}^2 \setminus C$ (hence in $H_{\mathrm{in}}$) or in the unbounded component (hence in $D_{\mathrm{out}}$). Thus $\omega \mapsto (\omega \cap E(H_{\mathrm{in}}), \omega \cap E(D_{\mathrm{out}}))$ is a bijection from $\{\omega \in \Omega(D) : C \subset \omega\}$ onto $\Omega(H_{\mathrm{in}}) \times \Omega(D_{\mathrm{out}})$, giving
$$
\sum_{\omega \in \Omega(D) :\, C \subset \omega} n^{L(\omega)} x^{|\omega|} = n x^\ell Z_{H_{\mathrm{in}}}(n,x) Z_{D_{\mathrm{out}}}(n,x).
$$
On the other hand, since $V(D_C) \cap V(D_{\mathrm{out}}) = \emptyset$ and $D_C, D_{\mathrm{out}} \subset D$, the map $(\omega', \omega_{\mathrm{out}}) \mapsto \omega' \cup \omega_{\mathrm{out}}$ injects $\Omega(D_C) \times \Omega(D_{\mathrm{out}})$ into $\Omega(D)$ multiplicatively in weight, so $Z_D(n,x) \ge Z_{D_C}(n,x) Z_{D_{\mathrm{out}}}(n,x)$. Dividing (as $Z_{D_{\mathrm{out}}}(n,x) \ge 1$) yields
$$
\mathbb{P}_{D,n,x}(C \subset \omega) \le n x^\ell \frac{Z_{H_{\mathrm{in}}}(n,x)}{Z_{D_C}(n,x)}.
$$

Now fix $e \in E_6$. First, we claim that $\omega_{\mathrm{in}} + e \in \Omega(D_C)$ for every $\omega_{\mathrm{in}} \in \Omega(H_{\mathrm{in}})$ (even when $D_C$ is not induced in $\mathbb{H}$). Take any cycle $L$ of $\omega_{\mathrm{in}}$ and any edge $f \in E(L)$. Since $L$ lies strictly in the bounded component of $\mathbb{R}^2 \setminus C$, the curve $C$ lies in the unbounded component of $\mathbb{R}^2 \setminus L$, so $V(D_L) \subset V_{\mathrm{in}}$. Let $z \in F_L$ be the hexagon inside $L$ bordered by $f$. Then $V(z) \subset V(D_L) \subset V_{\mathrm{in}}$. Because $z$ and $z + e$ are adjacent in $\mathbb{T}$, they share a vertex $u \in V(z) \cap V(z + e) \subset V_{\mathrm{in}}$, which lies in the open bounded component of $\mathbb{R}^2 \setminus C$. The open face of $z + e$ is connected, disjoint from $C$, and meets every neighborhood of $u$, so $z + e \in F_C$. Therefore $E(z + e) \subset E(D_C)$, and hence $f + e \in E(z + e) \subset E(D_C)$. Since translation by $e$ is a graph automorphism of $\mathbb{H}$, $\omega_{\mathrm{in}} + e \in \Omega(D_C)$ with $L(\omega_{\mathrm{in}} + e) = L(\omega_{\mathrm{in}})$, $|\omega_{\mathrm{in}} + e| = |\omega_{\mathrm{in}}|$, and $V(\omega_{\mathrm{in}} + e) \subset V_{\mathrm{in}} + e$.

Second, since $S_e(C) \subset F_C$, we have $G(S_e(C)) \subset D_C$. Moreover, $V(G(S_e(C))) \cap (V_{\mathrm{in}} + e) = \emptyset$: if $v \in V(z)$ with $z \in S_e(C)$ satisfied $v = u + e$ with $u \in V_{\mathrm{in}}$, then $u \in V(z - e)$ would lie in the open bounded component of $\mathbb{R}^2 \setminus C$, forcing $z - e \in F_C$, contradicting $z \in S_e(C)$. Consequently, $(\omega_{\mathrm{in}}, \omega_S) \mapsto (\omega_{\mathrm{in}} + e) \cup \omega_S$ is an injective map from $\Omega(H_{\mathrm{in}}) \times \Omega(G(S_e(C)))$ into $\Omega(D_C)$ (its inverse on the image restricts to $E(G(S_e(C)))$ to recover $\omega_S$ and shifts the remaining edges by $-e$) that preserves the product of weights. Hence $Z_{D_C}(n,x) \ge Z_{H_{\mathrm{in}}}(n,x) Z_{G(S_e(C))}(n,x)$. Since $Z_{H_{\mathrm{in}}}(n,x) \ge 1$, this gives $\mathbb{P}_{D,n,x}(C \subset \omega) \le n x^\ell / Z_{G(S_e(C))}(n,x)$. Taking the geometric mean over the six vectors $e \in E_6$ gives (2.1). $\square$

**Lemma 2.2 (Induced-path structure and the partition function $Z_m$).**
Let $n, x > 0$.
1. For every simple cycle $C$ in $\mathbb{H}$ and every $e \in E_6$, the induced subgraph $\mathbb{T}[S_e(C)]$ is a finite disjoint union of induced paths $Q_1, \dots, Q_r$ in $\mathbb{T}$, and $Z_{G(S_e(C))}(n,x) = \prod_{a=1}^r Z_{G(Q_a)}(n,x)$.
2. For every induced path $Q = (z_1, \dots, z_m)$ in $\mathbb{T}$ ($m \ge 1$), $C_Q := \bigtriangleup_{j=1}^m E(z_j)$ is a simple cycle of length $4m + 2$ with $V(C_Q) = V(G(Q))$, and $Z_{G(Q)}(n,x) = Z_m(n,x)$ as defined in (1.1).
3. Put $v_2 := (\lambda_+(n,x) - 1)/(n x^6) > 0$, with $\lambda_+(n,x)$ from (1.2). For all $m \ge 0$,
   $$
   \min\{1, v_2^{-1}\}\, \lambda_+(n,x)^m \le Z_m(n,x) \le \max\{1, v_2^{-1}\}\, \lambda_+(n,x)^m. \tag{2.2}
   $$
   Whenever $n x^2 \ge 1$, we have $v_2 \le 1$ and hence $Z_m(n,x) \ge \lambda_+(n,x)^m$ for all $m \ge 0$.
4. For every integer $j \ge 1$, $Z_{2j-1}(n,x) \ge n^j x^{6j}$ and $Z_{2j}(n,x) \ge n^j x^{6j+4}$.
5. For every integer $m \ge 1$, the ratio $x^m / Z_m(n,x)^{1/6}$ is strictly increasing in $x > 0$ and strictly decreasing in $n > 0$.

*Proof.*
(1) By sixfold rotational symmetry, assume $e = d_0 = (1,0)$. Let $z = (i,j) \in S_e(C)$. Among its six $\mathbb{T}$-neighbors, $(i-1,j) = z - e \notin F_C$ so $(i-1,j) \notin S_e(C)$, and $(i+1,j) - e = z \in F_C$ so $(i+1,j) \notin S_e(C)$. The two neighbors $(i, j+1)$ and $(i-1, j+1)$ differ by $e$, so at most one belongs to $S_e(C)$ (if $(i-1,j+1) \in S_e(C) \subset F_C$, then $(i,j+1) \notin S_e(C)$). Likewise, at most one of $(i, j-1)$ and $(i+1, j-1)$ belongs to $S_e(C)$. Thus every vertex of $\mathbb{T}[S_e(C)]$ has at most one neighbor with larger second coordinate, at most one with smaller second coordinate, and none with equal second coordinate. Hence $\mathbb{T}[S_e(C)]$ has maximum degree at most $2$ and contains no cycle (a vertex of a cycle maximizing $j$ would need two neighbors with $j - 1$), so each connected component $Q_a$ is an induced path in $\mathbb{T}$. Distinct components have no $\mathbb{T}$-edge between them, so the subgraphs $G(Q_a)$ are pairwise vertex-disjoint and $Z_{G(S_e(C))}(n,x) = \prod_{a=1}^r Z_{G(Q_a)}(n,x)$.

(2) By induction on $m$, $G(Q)$ is connected with $|V(G(Q))| = 4m + 2$ and $|E(G(Q))| = 5m + 1$, and $C_Q$ is a simple cycle of length $4m + 2$ with $V(C_Q) = V(G(Q))$: for $m = 1$ this is the $6$-cycle $E(z_1)$; for $m \ge 2$, because $Q$ is induced in $\mathbb{T}$, $z_m$ is adjacent only to $z_{m-1}$ among $z_1, \dots, z_{m-1}$, so $V(z_m) \cap V(G(z_1, \dots, z_{m-1}))$ consists solely of the two endpoints of the shared edge $f_m := \{z_{m-1}, z_m\}^*$, which borders only $z_{m-1}$ and $z_m$ and therefore lies in $C_{(z_1, \dots, z_{m-1})}$. Adjoining $z_m$ adds $4$ vertices and $5$ edges, and replacing $f_m$ in $C_{(z_1, \dots, z_{m-1})}$ by the $5$-edge path $E(z_m) \setminus \{f_m\}$ yields a simple cycle $C_Q$ of length $4m + 2$ spanning $V(G(Q))$.

For each subset $A \subset \{1, \dots, m\}$, decompose $A$ into its maximal contiguous intervals $I_1, \dots, I_{t(A)}$ of lengths $s_1, \dots, s_{t(A)}$, and set $\omega_A := \bigtriangleup_{j \in A} E(z_j) = \bigcup_{q=1}^{t(A)} C_{I_q}$. Because $Q$ is induced and distinct intervals are separated by at least one index, the cycles $C_{I_q}$ are pairwise vertex-disjoint, so $\omega_A \in \Omega(G(Q))$ with $L(\omega_A) = t(A)$ and $|\omega_A| = \sum_{q=1}^{t(A)} (4 s_q + 2) = 4|A| + 2 t(A)$. Each $z_j$ has at least $4$ edges belonging to no other $E(z_{j'})$ ($j' \neq j$), so $A \mapsto \omega_A$ is injective. Since $G(Q)$ is connected with maximum degree at most $3$, $\Omega(G(Q))$ is its $\mathbb{F}_2$-cycle space, of dimension $|E(G(Q))| - |V(G(Q))| + 1 = m$, hence $|\Omega(G(Q))| = 2^m$. Thus $A \mapsto \omega_A$ is a bijection and
$$
Z_{G(Q)}(n,x) = \sum_{A \subset \{1, \dots, m\}} n^{t(A)} x^{4|A| + 2 t(A)}. \tag{2.3}
$$
Splitting (2.3) into $Z_m^{(0)}$ ($m \notin A$) and $Z_m^{(1)}$ ($m \in A$), with $(Z_0^{(0)}, Z_0^{(1)}) := (1, 0)$, adding $m$ to $A$ creates a new interval (factor $n x^6$) if $m - 1 \notin A$ and extends an existing interval (factor $x^4$) if $m - 1 \in A$. Hence
$$
(Z_m^{(0)}, Z_m^{(1)}) = (Z_{m-1}^{(0)}, Z_{m-1}^{(1)}) T, \qquad T := \begin{pmatrix} 1 & n x^6 \\ 1 & x^4 \end{pmatrix},
$$
so $Z_{G(Q)}(n,x) = (1, 0) T^m (1, 1)^{\mathsf{T}}$ for all $m \ge 0$. This gives $Z_0 = 1$, $Z_1 = 1 + n x^6$, and by Cayley–Hamilton, $T^2 = (1 + x^4) T + (n x^6 - x^4) I_2$, matching (1.1).

(3) The characteristic polynomial of $T$ is $p(t) := t^2 - (1 + x^4) t + x^4 - n x^6$, whose larger root is $\lambda_+ = \lambda_+(n,x)$. Since $(1 - x^4)^2 + 4 n x^6 > (1 - x^4)^2$, we have $\lambda_+ > \max\{1, x^4\}$, so $v_2 = (\lambda_+ - 1)/(n x^6) > 0$. Setting $v := (1, v_2)^{\mathsf{T}}$, we have $1 + n x^6 v_2 = \lambda_+$ and
$$
1 + x^4 v_2 = \frac{n x^6 + x^4 \lambda_+ - x^4}{n x^6} = \frac{\lambda_+^2 - \lambda_+}{n x^6} = \lambda_+ v_2,
$$
so $T v = \lambda_+ v$. Entrywise, $\min\{1, v_2^{-1}\} v \le (1, 1)^{\mathsf{T}} \le \max\{1, v_2^{-1}\} v$. Because $T$ has positive entries, multiplying on the left by $(1, 0) T^m$ gives (2.2). If $n x^2 \ge 1$, then $1 + n x^6 \ge 1 + x^4 > (1 + x^4)/2$ and
$$
p(1 + n x^6) = (1 + n x^6)(n x^6 - x^4) + x^4 - n x^6 = n x^{10}(n x^2 - 1) \ge 0,
$$
so $\lambda_+ \le 1 + n x^6$, i.e., $v_2 \le 1$, giving $Z_m(n,x) \ge \lambda_+^m$.

(4) Retain a single term in (2.3): for $m = 2j - 1$, take $A = \{1, 3, \dots, 2j - 1\}$ ($|A| = t(A) = j$, weight $n^j x^{6j}$); for $m = 2j$, take $A = \{1, 2, 4, 6, \dots, 2j\}$ ($|A| = j + 1$, $t(A) = j$, weight $n^j x^{6j+4}$).

(5) By (2.3), $Z_m(n,x)/x^{6m} = \sum_{A \subset \{1, \dots, m\}} n^{t(A)} x^{4|A| + 2 t(A) - 6m}$. For every $A$, $t(A) \le |A| \le m$, so $4|A| + 2 t(A) - 6m \le 0$ (strictly negative for $A = \emptyset$), and $t(A) \ge 0$ (strictly positive for $A = \{1\}$). Thus $Z_m(n,x)/x^{6m}$ is strictly decreasing in $x > 0$ and strictly increasing in $n > 0$; raising to the power $-1/6$ yields (5). $\square$

For a simple cycle $C$ of length $\ell = 2h$ ($h \ge 3$), orient $C$ CCW so that $F_C$ lies to the left of each directed edge $f_0, f_1, \dots, f_{\ell-1}$ (indices modulo $\ell$). Let $t_i \in \{\mathrm{L}, \mathrm{R}\}$ be the turn from $f_i$ to $f_{i+1}$ at the head of $f_i$ ($\mathrm{L}$ for $+60^\circ$, $\mathrm{R}$ for $-60^\circ$), and define $b_i := 1$ if $t_i \neq t_{i+1}$ and $b_i := 0$ if $t_i = t_{i+1}$. Set $b_{\mathrm{even}} := (b_0, b_2, \dots, b_{2h-2})$ and $b_{\mathrm{odd}} := (b_1, b_3, \dots, b_{2h-1})$. For a binary word $u = (u_0, \dots, u_{h-1}) \in \{0,1\}^h \setminus \{1^h\}$, its *cyclic run multiset* $\mathcal{R}(u)$ is the multiset of lengths $m_1, \dots, m_r \ge 1$ obtained by cyclically shifting $u$ to end in $0$ and factoring it as $1^{m_1-1}0 \, 1^{m_2-1}0 \cdots 1^{m_r-1}0$ (so $\sum_{a=1}^r m_a = h$; equivalently, the component sizes of the graph on $\mathbb{Z}/h\mathbb{Z}$ with edge set $\{\{q, q+1\} : u_q = 1\}$).

**Lemma 2.3 (Exact cyclic-run identity).**
For every simple cycle $C$ of length $\ell = 2h$ in $\mathbb{H}$, neither $b_{\mathrm{even}}$ nor $b_{\mathrm{odd}}$ is $1^h$, and the multiset $\mathcal{M}(C)$ of vertex-lengths of all connected components of $\bigsqcup_{e \in E_6} \mathbb{T}[S_e(C)]$ equals the multiset union $\mathcal{R}(b_{\mathrm{even}}) \uplus \mathcal{R}(b_{\mathrm{odd}})$.

*Proof.*
An edge of $\mathbb{H}$ belongs to $E(C)$ if and only if it separates a hexagon in $F_C$ from a hexagon in $\mathbb{T} \setminus F_C$. For each $i \in \mathbb{Z}/\ell\mathbb{Z}$, let $z_i \in F_C$ be the hexagon on the left of $f_i$, let $z'_i \in \mathbb{T} \setminus F_C$ be the hexagon on the right of $f_i$, and put $e_i := z_i - z'_i \in E_6$. Then $i \mapsto (e_i, z_i)$ is a bijection from $\mathbb{Z}/\ell\mathbb{Z}$ onto $\{(e, z) : e \in E_6,\, z \in S_e(C)\}$.

For each $e = d_r \in E_6$, orient every edge $\{z, z'\}$ of $\mathbb{T}[S_e(C)]$ as $z \to z'$ whenever $z' - z \in \{d_{r+4}, d_{r+5}\}$ (indices modulo $6$). By the proof of Lemma 2.2(1), for $e = d_0$ every edge of $\mathbb{T}[S_{d_0}(C)]$ joins $(a, b)$ to $(a, b-1) = (a,b) + d_4$ or $(a+1, b-1) = (a,b) + d_5$, so every edge of $\mathbb{T}[S_e(C)]$ receives a unique orientation and every vertex has out-degree at most $1$.

We claim that for every $i \in \mathbb{Z}/\ell\mathbb{Z}$, the vertex $(e_i, z_i)$ has an outgoing arc in $\mathbb{T}[S_{e_i}(C)]$ if and only if $b_i = 1$, in which case that unique outgoing arc goes to $(e_{i+2}, z_{i+2})$. By an orientation-preserving translation and sixfold rotation (which preserves $F_C$ on the left and all turns $t_j$), assume $e_i = d_0 = (1,0)$ and $z_i = (0,0) \in F_C$, so $z'_i = (-1,0) \notin F_C$. Then $f_i$ goes southward from $(-1,0,0)$ to $(-1,-1,1)$, and the two candidate out-neighbors of $z_i$ are $(0,-1)$ and $(1,-1)$. The three hexagons at $(-1,-1,1)$ are $(0,0)$, $(-1,0)$, and $(0,-1)$.
- If $t_i = \mathrm{L}$, then $f_{i+1}$ goes from $(-1,-1,1)$ to $(0,-1,0)$, separating $(0,0) \in F_C$ from $(0,-1)$, so $(0,-1) \notin F_C$ (hence $(0,-1) \notin S_{d_0}(C)$). At $(0,-1,0)$ the third hexagon is $(1,-1)$.
  - If $t_{i+1} = \mathrm{L}$ ($b_i = 0$), $f_{i+2}$ goes to $(0,-1,1)$, separating $(0,0) \in F_C$ from $(1,-1)$, so $(1,-1) \notin F_C$ and neither candidate lies in $S_{d_0}(C)$.
  - If $t_{i+1} = \mathrm{R}$ ($b_i = 1$), $f_{i+2}$ goes to $(0,-2,1)$, separating $(1,-1)$ (left) from $(0,-1) \notin F_C$ (right), so $(1,-1) \in F_C$. Since $(1,-1) - d_0 = (0,-1) \notin F_C$, we have $(1,-1) \in S_{d_0}(C)$ and $(e_{i+2}, z_{i+2}) = (d_0, (1,-1))$.
- If $t_i = \mathrm{R}$, then $f_{i+1}$ goes from $(-1,-1,1)$ to $(-1,-1,0)$, separating $(0,-1)$ from $(-1,0) \notin F_C$, so $(0,-1) \in F_C$. Thus $(1,-1) - d_0 = (0,-1) \in F_C$, excluding $(1,-1)$ from $S_{d_0}(C)$. At $(-1,-1,0)$ the third hexagon is $(-1,-1)$.
  - If $t_{i+1} = \mathrm{R}$ ($b_i = 0$), $f_{i+2}$ goes to $(-2,-1,1)$, separating $(-1,-1)$ from $(-1,0) \notin F_C$, so $(-1,-1) \in F_C$; since $(0,-1) - d_0 = (-1,-1) \in F_C$, $(0,-1) \notin S_{d_0}(C)$.
  - If $t_{i+1} = \mathrm{L}$ ($b_i = 1$), $f_{i+2}$ goes to $(-1,-2,1)$, separating $(0,-1) \in F_C$ (left) from $(-1,-1)$ (right), so $(-1,-1) \notin F_C$. Hence $(0,-1) \in S_{d_0}(C)$ and $(e_{i+2}, z_{i+2}) = (d_0, (0,-1))$.

Thus $i \mapsto (e_i, z_i)$ is a graph isomorphism from $(\mathbb{Z}/\ell\mathbb{Z}, \{\{i, i+2\} : b_i = 1\})$ onto $\bigsqcup_{e \in E_6} \mathbb{T}[S_e(C)]$. Since $\ell = 2h$ with $h \ge 3$, the former splits into the even and odd residue classes, governed by $b_{\mathrm{even}}$ and $b_{\mathrm{odd}}$. Because every $\mathbb{T}[S_e(C)]$ is acyclic (Lemma 2.2(1)), neither word can be $1^h$ (which would produce an $h$-cycle), and $\mathcal{M}(C) = \mathcal{R}(b_{\mathrm{even}}) \uplus \mathcal{R}(b_{\mathrm{odd}})$. $\square$

*Proof of Theorem 1.*
First check that (b) implies (a). If $n_0 > (x_0 + x_0^{1/3} + 1)^6$, then $q := x_0 / n_0^{1/6} < 1$, and Lemma 2.2(4) gives
$$
\frac{x_0^{2j-1}}{Z_{2j-1}(n_0, x_0)^{1/6}} \le \frac{x_0^{2j-1}}{n_0^{j/6} x_0^j} = n_0^{-1/6} q^{j-1}, \qquad
\frac{x_0^{2j}}{Z_{2j}(n_0, x_0)^{1/6}} \le \frac{x_0^{2j}}{n_0^{j/6} x_0^{j + 2/3}} = x_0^{1/3} n_0^{-1/6} q^{j-1}
$$
for all $j \ge 1$. Summing over $j \ge 1$ gives
$$
F_1(n_0, x_0) \le \frac{1 + x_0^{1/3}}{n_0^{1/6}(1 - q)} = \frac{1 + x_0^{1/3}}{n_0^{1/6} - x_0} < 1.
$$
For $n_0 \ge 158$, put $s := n_0^{1/18} > s_0 := 16559/12500$ (since $s_0^{18} < 158$ and $s_0^3 > s_0 + 1$, checked in `verify.py`, Section 1). Because $t \mapsto t^3 - t - 1$ is strictly increasing on $[1, \infty)$ (derivative $3t^2 - 1 \ge 2$), $x_0 := n_0^{1/6} - n_0^{1/18} - 1 = s^3 - s - 1 > 0$. Moreover $x_0 < n_0^{1/6}$, so $x_0^{1/3} < n_0^{1/18}$, giving $x_0 + x_0^{1/3} + 1 < n_0^{1/6}$, i.e., $n_0 > (x_0 + x_0^{1/3} + 1)^6$.

Now assume (c) (which includes (a) at $\theta = 1$): $F_\theta(n_0, x_0) < 1$ in (1.3) for some $\theta \in (0, 1]$. Write $\lambda_+ := \lambda_+(n_0, x_0)$ and $v_2 := (\lambda_+ - 1)/(n_0 x_0^6)$. By the upper bound in (2.2), the $m$-th term of $F_\theta(n_0, x_0)$ is at least $(\max\{1, v_2^{-1}\})^{-1/(6\theta)} q_0^{m/\theta}$, where $q_0 := \mu^{1-\theta} x_0 / \lambda_+^{1/6}$. Convergence of $F_\theta(n_0, x_0)$ therefore forces $q_0 < 1$. By the lower bound in (2.2), for any $\rho_1 \in [1, q_0^{-1})$, the $m$-th term of
$$
g(\rho_1) := \sum_{m=1}^{\infty} \left(\frac{(\rho_1 \mu^{1-\theta} x_0)^m}{Z_m(n_0, x_0)^{1/6}}\right)^{1/\theta}
$$
is bounded by $(\min\{1, v_2^{-1}\})^{-1/(6\theta)} (\rho_1 q_0)^{m/\theta}$. Thus $g$ is continuous on $[1, q_0^{-1})$ (as a power series in $\rho_1^{1/\theta}$ inside its radius of convergence). Since $g(1) = F_\theta(n_0, x_0) < 1$, we can pick $\rho_1 \in (1, q_0^{-1})$ with $g(\rho_1) \le 1$. If $\theta = 1$, set $\rho := \rho_1$ and $\varepsilon := 0$; if $\theta \in (0, 1)$, choose $\rho > 1$ and $\varepsilon > 0$ such that $\rho \bigl((\mu + \varepsilon)/\mu\bigr)^{1-\theta} = \rho_1$.

Set $w_m := \bigl((\rho_1 \mu^{1-\theta} x_0)^m / Z_m(n_0, x_0)^{1/6}\bigr)^{1/\theta}$, so $\sum_{m=1}^\infty w_m = g(\rho_1) \le 1$. For any $h \ge 0$, let $S_h$ be the sum of $\prod_{a=1}^r w_{m_a}$ over all compositions $(m_1, \dots, m_r)$ of $h$ into positive integers (with $S_0 := 1$). By induction on $h$, $S_h = \sum_{m=1}^h w_m S_{h-m} \le \sum_{m=1}^h w_m \le 1$. For each $u \in \{0,1\}^h \setminus \{1^h\}$ ($h \ge 1$), choosing the smallest $s \in \{0, \dots, h-1\}$ with $u_s = 0$ and shifting to $(u_{s+1}, \dots, u_{s+h})$ (indices modulo $h$) injects $\{0,1\}^h \setminus \{1^h\}$ into $\{0, \dots, h-1\} \times \{\text{compositions of } h\}$ while preserving $\mathcal{R}(u)$. Hence
$$
\sum_{u \in \{0,1\}^h \setminus \{1^h\}} \prod_{m \in \mathcal{R}(u)} w_m \le h S_h \le h.
$$
For any fixed $v_0 \in V(\mathbb{H})$ and even $\ell = 2h \ge 6$, let $\mathcal{P}_\ell(v_0)$ be the set of all simple cycles of length $\ell$ in $\mathbb{H}$ containing $v_0$. Orienting $C \in \mathcal{P}_\ell(v_0)$ CCW with $f_0$ starting at $v_0$, the cycle $C$ is uniquely determined by $f_0$ (at most $3$ choices), $t_0 \in \{\mathrm{L}, \mathrm{R}\}$ ($2$ choices), and $(b_{\mathrm{even}}, b_{\mathrm{odd}})$ (since $t_{i+1}$ is determined inductively from $t_i$ and $b_i$). By Lemma 2.3,
$$
\sum_{C \in \mathcal{P}_\ell(v_0)} \prod_{m \in \mathcal{M}(C)} w_m \le 3 \cdot 2 \cdot h^2 = \frac{3}{2}\ell^2. \tag{2.4}
$$

Write $\alpha(C) := \prod_{m \in \mathcal{M}(C)} \bigl(x_0^m / Z_m(n_0, x_0)^{1/6}\bigr)$. Since $\sum_{m \in \mathcal{M}(C)} m = \ell$, we have $\prod_{m \in \mathcal{M}(C)} w_m = \bigl(\rho (\mu + \varepsilon)^{1-\theta}\bigr)^{\ell/\theta} \alpha(C)^{1/\theta}$.
- If $\theta = 1$, (2.4) immediately gives $\sum_{C \in \mathcal{P}_\ell(v_0)} \alpha(C) \le \frac{3}{2}\ell^2 \rho^{-\ell}$ (with $A := 1$, without invoking [DS]).
- If $\theta \in (0, 1)$, deleting the last edge $f_{\ell-1}$ of each CCW-oriented $C \in \mathcal{P}_\ell(v_0)$ injects $\mathcal{P}_\ell(v_0)$ into the $(\ell - 1)$-step self-avoiding walks on $\mathbb{H}$ starting at $v_0$. By vertex-transitivity of $\mathbb{H}$ and [DS, Theorem 1], their count $c_{\ell-1}$ satisfies $\lim_{m \to \infty} c_m^{1/m} = \mu$, so there exists $A_\varepsilon \ge 1$ such that $|\mathcal{P}_\ell(v_0)| \le c_{\ell-1} \le A_\varepsilon (\mu + \varepsilon)^\ell$ for all $\ell \ge 6$. Hölder's inequality with exponents $1/(1-\theta)$ and $1/\theta$, together with (2.4) and $\frac{3}{2}\ell^2 \ge 1$, yields
  $$
  \sum_{C \in \mathcal{P}_\ell(v_0)} \alpha(C) \le |\mathcal{P}_\ell(v_0)|^{1-\theta} \left(\sum_{C \in \mathcal{P}_\ell(v_0)} \alpha(C)^{1/\theta}\right)^{\theta} \le A \cdot \frac{3}{2}\ell^2 \rho^{-\ell},
  $$
  where $A := A_\varepsilon^{1-\theta}$.

Now let $n \ge n_0$, $x \in (0, x_0]$, $D$ be cycle-filled, $u \in V(D)$, and $k \ge 1$. For every simple cycle $C \subset D$ of length $\ell$, Lemmas 2.1, 2.2(1)–(2), and 2.2(5) give $\mathbb{P}_{D,n,x}(C \subset \omega) \le n \alpha(C)$. By Lemma 1.1, any cycle of length $\ell \ge k$ surrounding $u$ has even $\ell \ge \max\{k, 6\}$ and meets $R_+(u)$ at some $r_t$ with $0 \le t \le \ell/2$ (at most $\ell/2 + 1 \le \ell$ vertices). By the union bound, setting $c := \frac{1}{2}\log \rho > 0$ (so $\rho^{-\ell} = e^{-c\ell} \rho^{-\ell/2} \le e^{-ck} \rho^{-\ell/2}$ for all $\ell \ge k$),
$$
\mathbb{P}_{D,n,x}(\mathcal{S}_k(u)) \le \sum_{\substack{\ell \ge \max\{k, 6\} \\ \ell \text{ even}}} \sum_{t=0}^{\ell/2} \sum_{C \in \mathcal{P}_\ell(r_t)} n \alpha(C) \le K n \, e^{-ck},
$$
where $K := \frac{3}{2} A \sum_{\ell=6}^{\infty} \ell^3 \rho^{-\ell/2} < \infty$. This proves (1.4).

Finally, for each row of Table 1, `verify.py` (Section 1) verifies $F_\theta(n_0, \hat{x}) < 1$ in exact rational arithmetic using a rational $\hat{x} \ge x_0$ (exact for rational $x_0$, and satisfying $3\hat{x}^2 \ge 1$ or $2\hat{x}^2 \ge 1$ for $1/\sqrt{3}$ or $1/\sqrt{2}$; by Lemma 2.2(5), $F_\theta(n_0, x_0) \le F_\theta(n_0, \hat{x})$) with $n_0 \hat{x}^2 \ge 1$, a rational $\hat{\mu} \ge \mu$ (verified by $\hat{\mu}^2 > 2$ and $(\hat{\mu}^2 - 2)^2 \ge 2$), and a rational $\underline{\lambda} \in ((1+\hat{x}^4)/2, \lambda_+(n_0, \hat{x})]$ (verified by $(2\underline{\lambda} - 1 - \hat{x}^4)^2 \le (1 - \hat{x}^4)^2 + 4 n_0 \hat{x}^6$). Because $n_0 \hat{x}^6 - \hat{x}^4 \ge 0$, downward-rounded rational iterates $r_0 = 1$, $r_1 \le (1 + n_0 \hat{x}^6)/\underline{\lambda}$, and $r_m \le \underline{a} r_{m-1} + \underline{b} r_{m-2}$ (with $0 \le \underline{a} \le (1+\hat{x}^4)/\underline{\lambda}$ and $0 \le \underline{b} \le (n_0 \hat{x}^6 - \hat{x}^4)/\underline{\lambda}^2$) satisfy $r_m \le Z_m(n_0, \hat{x})/\underline{\lambda}^m$ for $0 \le m \le M = 160$, while for $m > M$ Lemma 2.2(3) gives $Z_m(n_0, \hat{x}) \ge \lambda_+(n_0, \hat{x})^m \ge \underline{\lambda}^m$. With a certified rational $\bar{q} \in \bigl[(\hat{\mu}^{1-\theta} \hat{x}/\underline{\lambda}^{1/6})^{1/\theta}, 1\bigr)$,
$$
F_\theta(n_0, \hat{x}) \le \sum_{m=1}^{M} \frac{\bar{q}^m}{r_m^{1/(6\theta)}} + \frac{\bar{q}^{M+1}}{1 - \bar{q}},
$$
and every root is bounded via exact integer $k$-th roots with explicit power-inequality checks. Every row in Table 1 gives an upper bound strictly less than $1$. Moreover, at $(n_0, x_0) = (2724, 5/3)$ and $\theta = 1$, the same bound with $\rho_1 = 200001/200000$ certifies $g(200001/200000) \le 0.9999883593 < 1$, so (1.4) holds there with $c = \frac{1}{2}\log(200001/200000)$. $\square$

*Proof of Proposition 4.*
For each integer $m \ge 1$, let $Q_m := ((1,0), (2,0), \dots, (m,0))$. Since $(a,0) - (b,0) \in E_6$ if and only if $|a - b| = 1$, $Q_m$ is an induced path in $\mathbb{T}$. By Lemma 2.2(2), $C_m := C_{Q_m}$ is a simple cycle of length $k_m := 4m + 2$ spanning $V(G(Q_m))$, and the union of the closed hexagons $Q_m$ is a simply connected closed strip bounded by $C_m$, so $D_m := D_{C_m} = G(Q_m)$ is a simple-cycle domain with $Z_{D_m}(n,x) = Z_m(n,x)$. Fix any $u \in V(D_m) = V(C_m)$; then $C_m$ passes through (hence surrounds) $u$. By (2.2),
$$
C e^{-c(4m+2)} \ge \mathbb{P}_{D_m, n, x}(\mathcal{S}_{k_m}(u)) \ge \mathbb{P}_{D_m, n, x}(C_m) = \frac{n x^{4m+2}}{Z_m(n,x)} \ge \frac{n x^2}{\max\{1, v_2^{-1}\}} \left(\frac{x^4}{\lambda_+(n,x)}\right)^m.
$$
Taking logarithms, dividing by $m$, and letting $m \to \infty$ gives (1.7). Writing $a := 1 - x^{-4}$ and $b := 4 n x^{-2}$, we have $\lambda_+(n,x)/x^4 = \frac{1}{2}\bigl(1 + x^{-4} + \sqrt{a^2 + b}\bigr)$. For $x \ge 1$, $a \ge 0$, so $\sqrt{a^2 + b} \le a + \sqrt{b}$ yields $\lambda_+(n,x)/x^4 \le 1 + \sqrt{n}/x$. For $x > 1$, $a > 0$, so $\sqrt{a^2 + b} \le a + b/(2a)$ yields $\lambda_+(n,x)/x^4 \le 1 + \frac{n x^{-2}}{1 - x^{-4}} = 1 + \frac{n x^2}{x^4 - 1}$, and $\log(1 + t) \le t$ gives the final inequality. $\square$

---

## 3. Proof of Theorem 2 and Corollary 3

### 3.1. Repair-map bound and defect geometry

We recall the terminology of [DCPSS, Section 2.1] (with our proper $3$-coloring $\mathbb{T} = \mathbb{T}^0 \sqcup \mathbb{T}^1 \sqcup \mathbb{T}^2$). A *circuit* is a simple closed path $\sigma = (\sigma_0, \dots, \sigma_m)$ in $\mathbb{T}$ ($m \ge 3$, $\sigma_m = \sigma_0$), and $\sigma^* := \{\{\sigma_i, \sigma_{i+1}\}^* : 0 \le i < m\} \subset E(\mathbb{H})$. By [DCPSS, Facts 2.1–2.2], deleting $\sigma^*$ splits $\mathbb{H}$ into two connected induced subgraphs, a finite one $\operatorname{Int}\sigma$ and an infinite one $\operatorname{Ext}\sigma$, and $\sigma \leftrightarrow \operatorname{Int}\sigma$ is a bijection between circuits and DCPSS domains; moreover, $\operatorname{Int}\sigma$ is of type $\mathsf{c}$ if and only if $\sigma \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{c}}$. Write $\operatorname{Int}^V\sigma, \operatorname{Int}^E\sigma$ (and $\operatorname{Ext}^V\sigma, \operatorname{Ext}^E\sigma$) for their vertex and edge sets, $\operatorname{Int}^{\mathbb{T}}\sigma := \{z \in \mathbb{T} : V(z) \subset \operatorname{Int}^V\sigma\}$, and for any $U \subset V(\mathbb{H})$ (or $U \subset \mathbb{T}$) write $\partial U$ for its inner vertex boundary, i.e., elements of $U$ having a neighbor outside $U$.

For a loop configuration $\omega$ and $\mathsf{c} \in \{0,1,2\}$ ([DCPSS, Definitions 2.4 and 2.9]): a circuit $\sigma$ is *vacant* in $\omega$ if $\omega \cap \sigma^* = \emptyset$; a hexagon $z \in \mathbb{T}^{\mathsf{c}}$ is a *$\mathsf{c}$-flower* of $\omega$ if $E(z) \subset \omega$; an edge set $E \subset E(\mathbb{H})$ is a *$\mathsf{c}$-garden* of $\omega$ if $E = \operatorname{Int}^E\tau \cup \tau^*$ for a circuit $\tau \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{c}}$ (written $\sigma(E) := \tau$) such that every $z \in \mathbb{T}^{\mathsf{c}} \cap \partial \operatorname{Int}^{\mathbb{T}}\tau$ is a $\mathsf{c}$-flower of $\omega$; and if $\sigma$ is vacant in $\omega$, a *$\mathsf{c}$-cluster of $\omega$ inside $\sigma$* is a $\mathsf{c}$-garden of $\omega \cap \operatorname{Int}^E\sigma$ that is not contained in any other garden (of any color) of $\omega \cap \operatorname{Int}^E\sigma$. Note that for any garden $E$ of $\omega_0 \in \Omega(\operatorname{Int}\sigma)$ with $\tau = \sigma(E) \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{c}}$, every $u \in \partial \operatorname{Int}^V\tau$ borders a $\mathsf{c}$-hexagon $z \in \mathbb{T}^{\mathsf{c}} \cap \partial \operatorname{Int}^{\mathbb{T}}\tau$ (by [DCPSS, Lemma 2.6]), which is a $\mathsf{c}$-flower of $\omega_0$, so $V(z) \subset \operatorname{Int}^V\sigma$; hence $\partial \operatorname{Int}^V\tau \subset \operatorname{Int}^V\sigma$, and since $\operatorname{Ext}^V\sigma$ is infinite and connected and disjoint from $\partial \operatorname{Int}^V\tau$, we have $\operatorname{Int}^V\tau \subset \operatorname{Int}^V\sigma$ and $E \subset \operatorname{Int}^E\sigma \cup \sigma^*$.

For a vacant circuit $\sigma$ in $\omega$, let $V(\omega, \sigma)$ be the set of vertices $v \in \operatorname{Int}^V\sigma$ whose three incident edges in $\mathbb{H}$ are not all contained in a single cluster of $\omega$ inside $\sigma$. Equivalently, if $E_1, \dots, E_r$ are the clusters of $\omega$ inside $\sigma$ with $\sigma_i := \sigma(E_i)$, then $V(\omega, \sigma) = \operatorname{Int}^V\sigma \setminus \bigcup_{i=1}^r \operatorname{Int}^V\sigma_i$ (a vertex has all three incident edges in $E_i$ if and only if it lies in $\operatorname{Int}^V\sigma_i$, since every $v \in \operatorname{Ext}^V\sigma_i$ has at most one incident edge in $\sigma_i^*$ by [DCPSS, Lemma 2.6]).

Call a pair $(V, \eta)$ (with $V \subset V(\mathbb{H})$ finite and non-empty, and $\eta \subset E(V)$) *admissible* if there exist $\mathsf{c}' \in \{0,1,2\}$, a circuit $\sigma \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{c}'}$, and $\omega_0 \in \Omega(\operatorname{Int}\sigma)$ such that $\partial \operatorname{Int}^V\sigma \subset V$, $V = V(\omega_0, \sigma)$, and $\eta = \omega_0 \cap E(V)$. Set $V' := V \setminus V(\eta)$. Call $(V, \eta)$ *FP-admissible* if it is admissible and $V' = \emptyset$.

**Lemma 3.1 (Repair-map bound for a fixed defect pair).**
Let $(V, \eta)$ be admissible, witnessed by $(\mathsf{c}', \sigma, \omega_0)$.
1. The circuit $\sigma = \sigma(V)$ and color $\mathsf{c}' = \mathsf{c}'(V)$ are uniquely determined by $V$. Moreover, $\eta$ is a loop configuration in which every cycle has length at least $10$, and $V'$ is the set of vertices of $V$ isolated in $\omega_0$.
2. Let $\mathsf{c} \in \{0,1,2\}$, let $D$ be a DCPSS domain of type $\mathsf{c}$ with $\operatorname{Int}\sigma(V) \subset D$, and let $\mathcal{A}_D(V, \eta)$ be the event that $\omega \in \Omega(D)$ has $\sigma(V)$ vacant, $V(\omega, \sigma(V)) = V$, and $\omega \cap E(V) = \eta$. Then for all $n > 0$ and all $x \in (0, \infty)$,
   $$
   \mathbb{P}_{D,n,x}(\mathcal{A}_D(V, \eta)) \le (n^{1/6} x)^{-|V'|} \prod_{L \in \eta} n^{1 - |L|/6}, \tag{3.1}
   $$
   where the product ranges over the cycles $L$ of $\eta$. At $x = \infty$, $\mathbb{P}_{D,n,\infty}(\mathcal{A}_D(V, \eta)) = 0$ unless $(V, \eta)$ is FP-admissible, in which case $\mathbb{P}_{D,n,\infty}(\mathcal{A}_D(V, \eta)) \le \prod_{L \in \eta} n^{1 - |L|/6}$.

*Proof.*
(1) By [DCPSS, Fact 2.1], $\operatorname{Ext}^V\sigma$ is infinite and connected in $\mathbb{H}$, and it is disjoint from $V \subset \operatorname{Int}^V\sigma$. Every edge of $\mathbb{H}$ leaving $\operatorname{Ext}^V\sigma$ belongs to $\sigma^*$ and enters $\partial \operatorname{Int}^V\sigma \subset V$. Hence $\operatorname{Ext}^V\sigma$ is the unique infinite connected component of $\mathbb{H} \setminus V$, so $V$ uniquely determines $\operatorname{Int}^V\sigma = V(\mathbb{H}) \setminus \operatorname{Ext}^V\sigma$, the induced subgraph $\operatorname{Int}\sigma$, the circuit $\sigma$ ([DCPSS, Fact 2.2]), and $\sigma^*$. Picking any edge $\{y, z\}^* \in \sigma^*$, $\mathsf{c}'$ is the unique element of $\{0,1,2\} \setminus \{\operatorname{col}(y), \operatorname{col}(z)\}$.

Let $E_1, \dots, E_r$ be the clusters of $\omega_0$ inside $\sigma$, with $\sigma_i = \sigma(E_i) \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{c}_i}$. Every edge of $\mathbb{H}$ between $V$ and $V(\mathbb{H}) \setminus V$ belongs to $\sigma^* \cup \bigcup_{i=1}^r \sigma_i^*$, which is disjoint from $\omega_0$ because $\omega_0 \subset \operatorname{Int}^E\sigma$ and each $\sigma_i$ is vacant in $\omega_0$ ([DCPSS, Lemma 2.5(b)]). Therefore $\eta = \omega_0 \cap E(V)$ equals $\omega_0 \cap E_*(\omega_0)$, where $E_*(\omega_0) := (\operatorname{Int}^E\sigma \cup \sigma^*) \setminus \bigcup_{i=1}^r E_i$; in particular $\eta$ is a loop configuration and $V' = V \setminus V(\eta)$ is the set of vertices of $V$ isolated in $\omega_0$. For any trivial loop $E(z) \subset \omega_0$ with $z \in \mathbb{T}^{\mathsf{a}}$, the six $\mathbb{T}$-neighbors of $z$ form a circuit $\tau \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{a}}$ with $\operatorname{Int}^{\mathbb{T}}\tau = \{z\}$, so $\operatorname{Int}^E\tau \cup \tau^*$ is an $\mathsf{a}$-garden of $\omega_0$; since every garden of $\omega_0$ lies in the finite set $\operatorname{Int}^E\sigma \cup \sigma^*$, it is contained in some cluster $E_i$, so $V(z) \subset \operatorname{Int}^V\sigma_i$ is disjoint from $V$. By Lemma 1.1(1), every cycle of $\eta$ has length at least $10$.

(2) Write $\sigma = \sigma(V)$. By cyclically relabeling the three colors, we may apply the repair map $\mathsf{R}_\sigma : \Omega(\operatorname{Int}\sigma) \to \Omega(\operatorname{Int}\sigma)$ of [DCPSS, Section 2.3] with $\mathsf{c}' = 0$ and shift $\uparrow$ given by translation by $d_0$ (mapping $\mathbb{T}^0 \to \mathbb{T}^1 \to \mathbb{T}^2 \to \mathbb{T}^0$), with inverse $\downarrow$ given by translation by $-d_0$. Namely, for $\omega_0 \in \Omega(\operatorname{Int}\sigma)$, letting $E^{\mathsf{a}}$ be the union of all $\mathsf{a}$-clusters of $\omega_0$ ($\mathsf{a} \in \{0,1,2\}$) and $B := (\operatorname{Int}^E\sigma \cup \sigma^*) \setminus (E^0 \cup (E^1)^{\downarrow} \cup (E^2)^{\uparrow})$,
$$
\mathsf{R}_\sigma(\omega_0) := (\omega_0 \cap E^0) \cup (\omega_0 \cap E^1)^{\downarrow} \cup (\omega_0 \cap E^2)^{\uparrow} \cup (\omega_{\mathrm{gnd}}^0 \cap B).
$$
By [DCPSS, Proposition 2.11 and Lemma 2.5(d)], $\mathsf{R}_\sigma(\omega_0) \in \Omega(\operatorname{Int}\sigma)$. For $\omega \in \mathcal{A}_D(V, \eta)$, put $\omega_0 := \omega \cap \operatorname{Int}^E\sigma \in \Omega(\operatorname{Int}\sigma)$ and $\omega_{\mathrm{ext}} := \omega \cap \operatorname{Ext}^E\sigma \in \Omega(D)$ ([DCPSS, Lemma 2.5(a)]), and define $\mathsf{T}(\omega) := \omega_{\mathrm{ext}} \cup \mathsf{R}_\sigma(\omega_0)$. Since $\operatorname{Int}\sigma \subset D$ and $\operatorname{Int}^V\sigma \cap \operatorname{Ext}^V\sigma = \emptyset$, we have $\mathsf{T}(\omega) \in \Omega(D)$.

Applying [DCPSS, Lemma 2.17] to $\omega_0$ with the $\uparrow$-invariant functionals $\phi_1(L) = |L|$ and $\phi_2(L) = 1$, and noting $\omega_0 \cap E_*(\omega_0) = \eta$ and $|\eta| = |V| - |V'|$, we get
$$
|\mathsf{T}(\omega)| - |\omega| = |V| - |\eta| = |V'|, \qquad
L(\mathsf{T}(\omega)) - L(\omega) = \frac{|V|}{6} - L(\eta).
$$
Since $|V| = |V'| + \sum_{L \in \eta} |L|$, it follows that $n^{L(\omega) - L(\mathsf{T}(\omega))} x^{|\omega| - |\mathsf{T}(\omega)|} = (n^{1/6} x)^{-|V'|} \prod_{L \in \eta} n^{1 - |L|/6}$ for all $x \in (0, \infty)$.

Next we verify that $\mathsf{T}$ is injective on $\mathcal{A}_D(V, \eta)$ (following [DCPSS, proof of Lemma 2.20]). Given $\omega' = \mathsf{T}(\omega)$ and $(V, \eta)$, we recover $\sigma$ and $\mathsf{c}'$ from $V$, then $\omega_{\mathrm{ext}} = \omega' \cap \operatorname{Ext}^E\sigma$, $\omega \cap \sigma^* = \emptyset$, $\omega \cap E(V) = \eta$, and $\tilde{\omega}_0 := \mathsf{R}_\sigma(\omega_0) = \omega' \cap \operatorname{Int}^E\sigma$. For any $e \in \operatorname{Int}^E\sigma \setminus E(V)$, pick an endpoint $u_0 \in \operatorname{Int}^V\sigma \setminus V$; then $u_0 \in \operatorname{Int}^V\sigma_i$ for a unique cluster $E_i$ of $\omega_0$, so $e \in E_i$. Distinct clusters are edge-disjoint ([DCPSS, Lemmas 2.7–2.8]), so no edge of $\mathbb{H}$ connects $\operatorname{Int}^V\sigma_i$ to $\operatorname{Int}^V\sigma_j$ for $j \neq i$. Since $\operatorname{Int}\sigma$ is connected and $V \neq \emptyset$, along any path in $\operatorname{Int}\sigma$ from $u_0$ to $V$ the first edge $\{u, v\}$ with $u \notin V$ and $v \in V$ satisfies $u \in \operatorname{Int}^V\sigma_i$, hence $\{u, v\} \in \sigma_i^*$; thus $\mathsf{c}_i$ is uniquely determined from $V$ as the color missing from the two hexagons bordering $\{u, v\}$. It remains to check that $e \in \omega_0$ if and only if $f \in \tilde{\omega}_0$, where $f := e, e^{\downarrow}, e^{\uparrow}$ for $\mathsf{c}_i = 0, 1, 2$ respectively. The forward implication is immediate from the definition of $\mathsf{R}_\sigma$. For the converse, note $f \notin B$ and $f$ has an endpoint $u$ in $\operatorname{Int}^V\sigma_i$ (if $\mathsf{c}_i = 0$), $(\operatorname{Int}^V\sigma_i)^{\downarrow}$ (if $\mathsf{c}_i = 1$), or $(\operatorname{Int}^V\sigma_i)^{\uparrow}$ (if $\mathsf{c}_i = 2$). By [DCPSS, Lemma 2.12(c)] (and symmetry between colors $1$ and $2$), for every $0$-cluster $E'$, $\operatorname{Int}^V\sigma(E')$ is disjoint from $(\operatorname{Int}^V\sigma_j)^{\downarrow}$ for every $1$-cluster $E_j$ and from $(\operatorname{Int}^V\sigma_j)^{\uparrow}$ for every $2$-cluster $E_j$; since $\omega_0 \cap E_j \subset \operatorname{Int}^E\sigma_j$, this rules out any overlap between $f$ and the $0$-cluster part (when $\mathsf{c}_i \in \{1,2\}$) or the shifted $1,2$-cluster parts (when $\mathsf{c}_i = 0$). Finally, if $\mathsf{c}_i = 1$ and $f \in (\omega_0 \cap E^2)^{\uparrow}$, then $f^{\downarrow} \in \operatorname{Int}^E\sigma_j$ for some $2$-cluster $E_j$, so $u^{\downarrow} \in \operatorname{Int}^V\sigma_j$ while $u^{\uparrow} \in \operatorname{Int}^V\sigma_i$. Let $z \in \mathbb{T}^0$ be the unique $0$-hexagon bordering $u$. By [DCPSS, Lemma 2.6], $z^{\uparrow} \in \operatorname{Int}^{\mathbb{T}}\sigma_i$ and $z^{\downarrow} \in \operatorname{Int}^{\mathbb{T}}\sigma_j$, and by [DCPSS, Lemma 2.12(a)], $z \in \operatorname{Int}^{\mathbb{T}}\sigma$, so $z$ is double-clustered for $\omega_0$. By [DCPSS, Lemma 2.13], $E(z) \subset (\omega_0 \cap E^1)^{\downarrow} \cap (\omega_0 \cap E^2)^{\uparrow}$. Since $u$ already has degree $2$ in $E(z)$ and $(\omega_0 \cap E^2)^{\uparrow}$ is a loop configuration, $f$ must belong to $E(z) \subset (\omega_0 \cap E^1)^{\downarrow}$, so $e = f^{\uparrow} \in \omega_0$. The case $\mathsf{c}_i = 2$ and $f \in (\omega_0 \cap E^1)^{\downarrow}$ is symmetric. Thus $\mathsf{T}$ is injective on $\mathcal{A}_D(V, \eta)$.

For $x \in (0, \infty)$, summing $\mathbb{P}_{D,n,x}(\omega)$ over $\omega \in \mathcal{A}_D(V, \eta)$ and using $\sum_{\omega \in \mathcal{A}_D(V, \eta)} \mathbb{P}_{D,n,x}(\mathsf{T}(\omega)) \le 1$ gives (3.1). For $x = \infty$, since $D$ is of type $\mathsf{c}$, $\omega_{\mathrm{gnd}}^{\mathsf{c}} \cap E(D) \in \Omega(D)$ gives every vertex of $D$ degree $2$, so $o_D = |V(D)|$ and $\Omega_{\max}(D)$ consists precisely of the fully packed configurations (every vertex of $D$ has degree $2$). Hence any $\omega \in \mathcal{A}_D(V, \eta) \cap \Omega_{\max}(D)$ satisfies $V' = \emptyset$ and $|\mathsf{T}(\omega)| = |\omega| = |V(D)|$, so $\mathsf{T}(\omega) \in \Omega_{\max}(D)$ and $\mathbb{P}_{D,n,\infty}(\omega) = \mathbb{P}_{D,n,\infty}(\mathsf{T}(\omega)) \prod_{L \in \eta} n^{1 - |L|/6}$; summing over $\omega$ gives the $x = \infty$ bound. $\square$

For any adjacent $v, w \in V(\mathbb{H})$, let $z(v \to w) \in \mathbb{T}$ denote the unique hexagon bordering $w$ and not $v$ (note that $V(z(v \to w))$ contains $w$ and both neighbors of $w$ other than $v$).

**Lemma 3.2 (Excluded-hexagon rule and forced-jump connectivity).**
Let $(V, \eta)$ be admissible, witnessed by $(\mathsf{c}', \sigma, \omega_0)$ with clusters $E_1, \dots, E_r$ ($\sigma_i = \sigma(E_i) \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{c}_i}$). Set $R_0 := \operatorname{Ext}^V\sigma$, $\sigma_0 := \sigma$, $\mathsf{c}_0 := \mathsf{c}'$, and $R_i := \operatorname{Int}^V\sigma_i$ for $1 \le i \le r$.
1. $R_0, R_1, \dots, R_r$ are pairwise disjoint, partition $V(\mathbb{H}) \setminus V$, and no edge of $\mathbb{H}$ joins $R_i$ to $R_j$ for $i \neq j$.
2. *(Excluded-hexagon rule.)* If $\{v, w\} \in E(\mathbb{H})$ with $v \in V$ and $w \notin V$, and $R_i$ is the region containing $w$, then $\operatorname{col}(z(v \to w)) = \mathsf{c}_i$ and $V(z(v \to w)) \subset R_i \subset V(\mathbb{H}) \setminus V$.
3. *(Two-neighbor rule.)* If $w \in V(\mathbb{H})$ has at least two neighbors in $V$, then $w \in V$. In particular, if $L \in \eta$ and $w \in N_{\mathbb{H}}(L)$ has $|N_{\mathbb{H}}(w) \cap V(L)| \ge 2$, then $w \in V'$.
4. *(Conflict rule.)* Let $L \in \eta$, $v \in V(L)$, $w \in N_{\mathbb{H}}(L)$ with $\{v, w\} \in E(\mathbb{H})$, and $z := z(v \to w)$. Suppose $y \in V(\mathbb{H}) \setminus V(z)$ is adjacent to some $q \in V(z)$ and also to some $v' \in V(L)$ with $\{v', y\} \notin E(L)$. If $w \notin V$, then $y \in V'$.
5. *(Forced-jump rule and connectivity.)* Let $u \in V$ and let $h \in \mathbb{T}$ have vertices $(a, u, b, b', u', a')$ in cyclic order. If $a \notin V$ and $b \notin V$, then $a' \in V(z(u \to a)) \subset V(\mathbb{H}) \setminus V$, $b' \in V(z(u \to b)) \subset V(\mathbb{H}) \setminus V$, and both $u$ and $u'$ lie in $V'$. Define $\mathbb{H}_{\mathrm{jump}}(V)$ on vertex set $V$ by taking all edges of $\mathbb{H}[V]$ together with all such opposite pairs $\{u, u'\}$ (called *forced jumps*) for which $u \in V$ and $a, b \notin V$. Then $\mathbb{H}_{\mathrm{jump}}(V)$ is connected, and no vertex of $V(\eta)$ is incident to a forced jump.

*Proof.*
(1) Each $R_i$ ($i \ge 1$) lies in $\operatorname{Int}^V\sigma = V(\mathbb{H}) \setminus R_0$, and $V = \operatorname{Int}^V\sigma \setminus \bigcup_{i=1}^r R_i$. For distinct $i, j \ge 1$, $E_i$ and $E_j$ are edge-disjoint ([DCPSS, Lemmas 2.7–2.8]); if $u \in R_i$ and $v \in R_j$ were equal or adjacent, an edge incident to $u$ (namely $\{u,v\}$ if $u \neq v$) would lie in $E_i \cap E_j$, impossible. For $i = 0$ and $j \ge 1$, if $u \in R_0$ were adjacent to $v \in R_j$, then $v \in \partial \operatorname{Int}^V\sigma \subset V$, contradicting $v \in R_j$.

(2) Since $w \in R_i$ and $v \in V \subset V(\mathbb{H}) \setminus R_i$, we have $\{v, w\} \in \sigma_i^*$. The two hexagons bordering $\{v, w\}$ lie on $\sigma_i \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{c}_i}$ and hence have the two colors in $\{0,1,2\} \setminus \{\mathsf{c}_i\}$. The three hexagons bordering $w$ form a triangle of $\mathbb{T}$, so the third hexagon $z := z(v \to w)$ has color $\mathsf{c}_i$. By [DCPSS, Lemma 2.6], either $V(z) \subset \operatorname{Int}^V\sigma_i$ or $V(z) \subset \operatorname{Ext}^V\sigma_i$; since $w \in V(z) \cap R_i$, we obtain $V(z) \subset R_i \subset V(\mathbb{H}) \setminus V$.

(3) If $w \notin V$ had distinct neighbors $v_1, v_2 \in V$, then $v_2 \in V(z(v_1 \to w)) \subset V(\mathbb{H}) \setminus V$ by (2), a contradiction. If $w \in N_{\mathbb{H}}(L)$ has at least two neighbors in $V(L)$, then $w \in V$ and both edges to $V(L)$ are absent from $\eta$ (each vertex of $L$ already has degree $2$ in $L \subset \eta$), so $\deg_\eta(w) \le 1$, hence $\deg_\eta(w) = 0$ and $w \in V'$.

(4) Suppose $w \notin V$. By (2), $V(z) \subset R_i \subset V(\mathbb{H}) \setminus V$ for some $i$ with $\mathsf{c}_i = \operatorname{col}(z)$. Since $q \in V(z)$ and $v' \in V(L) \subset V$, we have $q \neq v'$. If $y \notin V$, then $y \in R_j$ for some $j$, and since $y$ is adjacent to $q \in R_i$, part (1) forces $j = i$. Applying (2) to $\{v', y\}$ gives $\operatorname{col}(z(v' \to y)) = \mathsf{c}_i = \operatorname{col}(z)$. Because $q \neq v'$ is adjacent to $y$, we have $q \in V(z(v' \to y)) \cap V(z)$, while $y \in V(z(v' \to y)) \setminus V(z)$ shows $z(v' \to y) \neq z$. Thus $z$ and $z(v' \to y)$ are adjacent in $\mathbb{T}$ yet have the same color, a contradiction. Hence $y \in V$. Now $\{y, q\} \notin \eta$ (as $q \notin V$) and $\{y, v'\} \notin \eta$ (as $\deg_L(v') = 2$ and $\{v', y\} \notin E(L)$). Since $q \neq v'$ and $\deg_{\mathbb{H}}(y) = 3$, $\deg_\eta(y) \le 1$, so $y \in V'$.

(5) Let $h, z_1, z_2$ be the three hexagons bordering $u$, with $\{u, a\}$ bordering $h, z_1$ and $\{u, b\}$ bordering $h, z_2$; their three colors are distinct. Then $\operatorname{col}(z(u \to a)) = \operatorname{col}(z_2) \neq \operatorname{col}(z_1) = \operatorname{col}(z(u \to b))$. If $a, b \notin V$, then by (2), $a' \in V(z(u \to a)) \subset R_i$ and $b' \in V(z(u \to b)) \subset R_j$ with $\mathsf{c}_i \neq \mathsf{c}_j$, so $i \neq j$. If $u' \notin V$, then $u' \in R_k$ would be adjacent to both $a' \in R_i$ and $b' \in R_j$, forcing $i = k = j$ by (1), a contradiction. Thus $u' \in V$. Since $a', b' \notin V$ are two distinct neighbors of $u'$ (and $a, b \notin V$ are two distinct neighbors of $u$), both $u$ and $u'$ have $\eta$-degree at most $1$, hence lie in $V'$. In particular, no vertex of $V(\eta)$ is incident to a forced jump (note also that the relation is symmetric, since $a', b' \notin V$).

Let $\mathbb{H}^\times$ be $\mathbb{H}$ together with an edge between every pair of opposite vertices of every hexagon. By [DCPSS, Lemma 2.19] (and color symmetry), $V$ is connected in $\mathbb{H}^\times$. For any edge $\{u, u'\}$ of $\mathbb{H}^\times[V] \setminus \mathbb{H}[V]$ on a hexagon $h = (a, u, b, b', u', a')$, either $a, b \notin V$ (so $\{u, u'\}$ is a forced jump), or without loss of generality $a \in V$, in which case $a'$ is adjacent to both $a \in V$ and $u' \in V$, so $a' \in V$ by (3) and $(u, a, a', u')$ is a path in $\mathbb{H}[V]$. Therefore $\mathbb{H}_{\mathrm{jump}}(V)$ is connected. $\square$

### 3.2. Task covers, run-based tail bounds, and ten-gon mutual exclusion

Fix parameters $G_I, G_L \in [0, 1]$ and write $y_L := 1 + G_L$. To explore an admissible pair $(V, \eta)$ atom by atom (where the *atoms* of $(V, \eta)$ are the singleton isolated vertices $\{u\}$ for $u \in V'$ and the cycles $L$ of $\eta$), we use six types of pending tasks $q$, each with a *potential* $B(q)$, an integer *rank* $\operatorname{rk}(q)$, and a set of *target vertices*:

| Task $q$ | Potential $B(q)$ | $\operatorname{rk}(q)$ | Targets |
| :--- | :---: | :---: | :--- |
| $\mathsf{Free}(u \to w, t)$ ($t \in \{I, L\}$) | $1 + G_t$ | $1$ | $\{w\}$ |
| $\mathsf{Forced}(u \to w, t)$ ($t \in \{I, L\}$) | $1$ | $1$ | $\{w\}$ |
| $\mathsf{ForcedIso}(w)$ | $1$ | $1$ | $\{w\}$ |
| $\mathsf{Pair}(u_1 \to w_1, u_2 \to w_2)$ | $y_L$ | $2$ | $\{w_1, w_2\}$ |
| $\mathsf{Iso}(x, k)$ ($k \in \{0, 1, 2\}$) | $(1 + G_I)^k$ | $4 + k$ | (expands $x$) |
| $\mathsf{HexGroup}(z, ((u_1 \to w_1), \dots, (u_s \to w_s)))$ ($1 \le s \le 6$) | $y_L$ | $7$ | $\{w_1, \dots, w_s\}$ |

Given a finite tuple of tasks $Q$, write $B(Q) := \prod_{q \in Q} B(q)$ (with $B(\emptyset) := 1$) and $\operatorname{rk}(Q) := \sum_{q \in Q} \operatorname{rk}(q)$. For a simple cycle $L$ in $\mathbb{H}$, call a pair $(u_1 \to w_1, u_2 \to w_2)$ a *symmetric conflict pair* of $L$ if $w_1, w_2 \in N_{\mathbb{H}}(L)$ are distinct, $u_1, u_2 \in V(L)$ satisfy $\{u_1, w_1\}, \{u_2, w_2\} \in E(\mathbb{H})$, $w_2 \in N_{\mathbb{H}}(V(z(u_1 \to w_1)))$, and $w_1 \in N_{\mathbb{H}}(V(z(u_2 \to w_2)))$. (Recall $N_{\mathbb{H}}(S)$ excludes $S$, so $w_2 \notin V(z(u_1 \to w_1))$ and $w_1 \notin V(z(u_2 \to w_2))$.)

Call a simple cycle $L$ *FP-locally valid* if $|N_{\mathbb{H}}(w) \cap V(L)| = 1$ for every $w \in N_{\mathbb{H}}(L)$ (by Lemma 3.2(3), every cycle $L \in \eta$ of an FP-admissible pair $(V, \eta)$ is FP-locally valid). Define
$$
e_{\mathrm{all}}(1) = e_{\mathrm{all}}(2) = e_{\mathrm{all}}(3) := 1, \quad e_{\mathrm{all}}(4) := 2; \qquad
e_{\mathrm{fp}}(1) := 0, \quad e_{\mathrm{fp}}(2) := 1, \quad e_{\mathrm{fp}}(4) := 2.
$$

**Lemma 3.3 (Run-based task cover and weighted tail bounds).**
Let $L$ be a simple cycle of length $\ell \ge 10$ in $\mathbb{H}$, oriented as $(x_0, x_1, \dots, x_{\ell-1})$ (indices modulo $\ell$), with turn $t_i \in \{\mathrm{L}, \mathrm{R}\}$ at $x_i$ from $x_{i-1}$ to $x_{i+1}$.
1. Every maximal cyclic run of equal turns in $(t_0, \dots, t_{\ell-1})$ has length $m \in \{1, 2, 3, 4\}$ (so there are at least two runs). If $L$ is FP-locally valid, every maximal cyclic run has length $m \in \{1, 2, 4\}$.
2. Let $m_1, \dots, m_p$ be the lengths of the maximal cyclic runs of $(t_0, \dots, t_{\ell-1})$, and put $e_{\mathrm{all}}(L) := \sum_{j=1}^p e_{\mathrm{all}}(m_j)$. There is a task list $Q_{\mathrm{run}}(L)$ (depending only on $L$) whose targets cover $N_{\mathbb{H}}(L)$, with $B(Q_{\mathrm{run}}(L)) \le y_L^{e_{\mathrm{all}}(L)}$, such that every task is a valid $\mathsf{Free}(\cdot, L)$, $\mathsf{ForcedIso}(w)$ (with $|N_{\mathbb{H}}(w) \cap V(L)| \ge 2$), symmetric conflict $\mathsf{Pair}$ of $L$, or $\mathsf{HexGroup}(z, ((u_r \to w_r)))$ (with distinct $w_r \in V(z)$, $u_r \in V(L)$, $z(u_r \to w_r) = z$), and for every admissible $(V, \eta)$ with $L \in \eta$, every $\mathsf{ForcedIso}(w)$ satisfies $w \in V'$. If $L$ is FP-locally valid, there is a task list $Q_{\mathrm{run}}^{\mathrm{fp}}(L)$ of $\mathsf{Free}(\cdot, L)$, $\mathsf{Forced}(\cdot, L)$, and $\mathsf{HexGroup}$ tasks covering $N_{\mathbb{H}}(L)$ with $B(Q_{\mathrm{run}}^{\mathrm{fp}}(L)) \le y_L^{e_{\mathrm{fp}}(L)}$, where $e_{\mathrm{fp}}(L) := \sum_{j=1}^p e_{\mathrm{fp}}(m_j)$, such that for every FP-admissible $(V, \eta)$ with $L \in \eta$, every $\mathsf{Forced}(u \to w, L)$ satisfies $w \in V$.
3. Fix $v_0 \in V(\mathbb{H})$ and two distinct neighbors $v_1, v_2 \in N_{\mathbb{H}}(v_0)$, and let $\mathcal{C}_\ell(v_0; v_1, v_2)$ be the set of simple cycles $L$ of length $\ell \ge 10$ with $x_0 = v_0$, $x_1 = v_1$, and $x_{\ell-1} = v_2$ (the third neighbor of $v_0$ is allowed to lie in $V(L)$), and $\mathcal{C}_\ell^{\mathrm{fp}}(v_0; v_1, v_2)$ its FP-locally valid subset. If $r_* > 1$ satisfies $r_*^4 \ge y_L(r_*^3 + r_*^2 + r_*) + y_L^2$, then
   $$
   \sum_{L \in \mathcal{C}_\ell(v_0; v_1, v_2)} y_L^{e_{\mathrm{all}}(L)} \le y_L^3 r_*^{\ell - 3}. \tag{3.2}
   $$
   If $r_* > 1$ satisfies $r_*^4 \ge r_*^3 + y_L r_*^2 + y_L^2$, then
   $$
   \sum_{L \in \mathcal{C}_\ell^{\mathrm{fp}}(v_0; v_1, v_2)} y_L^{e_{\mathrm{fp}}(L)} \le C_{\mathrm{fp}}(y_L, r_*)\, r_*^{\ell - 3}, \qquad
   C_{\mathrm{fp}}(y_L, r_*) := \sum_{a_1=1}^4 \sum_{a_r=1}^4 \frac{y_L^{\lfloor (a_1 + a_r + 3)/2 \rfloor}}{r_*^{a_1 + a_r}}. \tag{3.3}
   $$

*Proof.*
(1)–(2) If five consecutive turns $t_{a+1}, \dots, t_{a+5}$ were all $\mathrm{L}$ (or all $\mathrm{R}$), then $x_a, x_{a+1}, \dots, x_{a+5}$ would traverse all six vertices of a single hexagon $h$ and $x_{a+6} = x_a$, contradicting $\ell \ge 10$. Hence every maximal cyclic run has length $m \in \{1, 2, 3, 4\}$. For each $i$, let $w_i$ be the unique neighbor of $x_i$ outside $\{x_{i-1}, x_{i+1}\}$, so $\{x_i, w_i\} \notin E(L)$ and $N_{\mathbb{H}}(L) = \{w_i : 0 \le i < \ell\} \setminus V(L)$.

Consider a maximal cyclic run $(t_{a+1}, \dots, t_{a+m})$ of $\mathrm{L}$'s (the case of $\mathrm{R}$'s is obtained by reflection), so $t_a = t_{a+m+1} = \mathrm{R}$ and $x_a \neq x_{a+m+1}$ (as $m + 1 \le 5 < \ell$). The vertices $x_a, x_{a+1}, \dots, x_{a+m+1}$ are $m + 2$ consecutive vertices of the hexagon $h$ on the left of the run, and because $t_a = t_{a+m+1} = \mathrm{R}$, the vertices $w_a$ and $w_{a+m+1}$ are the vertices of $h$ immediately preceding $x_a$ and immediately following $x_{a+m+1}$ along $h$. We append tasks for this run as follows (noting $y_L \ge 1$):
- $m = 1$: $h = (w_a, x_a, x_{a+1}, x_{a+2}, w_{a+2}, q)$ in cyclic order (six distinct vertices). The hexagon $z_a := z(x_a \to w_a)$ is distinct from $h$ and shares the edge $\{w_a, q\}$ with $h$, so $V(z_a) \cap V(h) = \{w_a, q\}$; hence $q \in V(z_a)$ is adjacent to $w_{a+2}$ and $w_{a+2} \notin V(z_a)$. Symmetrically, $w_a \in N_{\mathbb{H}}(V(z(x_{a+2} \to w_{a+2})))$. For $Q_{\mathrm{run}}(L)$: if $w_a, w_{a+2} \notin V(L)$, append $\mathsf{Pair}(x_a \to w_a, x_{a+2} \to w_{a+2})$; if exactly one of $w_a, w_{a+2}$ lies outside $V(L)$, append $\mathsf{Free}$ for it; if both lie in $V(L)$, append nothing. The potential is at most $y_L = y_L^{e_{\mathrm{all}}(1)}$. For $Q_{\mathrm{run}}^{\mathrm{fp}}(L)$: if $w_a \notin V(L)$ and $w_a \notin V$, Lemma 3.2(4) (applied to $y = w_{a+2}$ and $v' = x_{a+2}$, since $\{x_{a+2}, w_{a+2}\} \notin E(L)$) gives $w_{a+2} \in V'$, contradicting $V' = \emptyset$; symmetrically for $w_{a+2}$. Append $\mathsf{Forced}$ for whichever of $w_a, w_{a+2}$ lies outside $V(L)$ (potential $1 = y_L^{e_{\mathrm{fp}}(1)}$).
- $m = 2$: $h = (w_a, x_a, x_{a+1}, x_{a+2}, x_{a+3}, w_{a+3})$, so $w_a \neq w_{a+3}$ and $\{w_a, w_{a+3}\} \in E(\mathbb{H})$. Let $z \neq h$ be the other hexagon bordering $\{w_a, w_{a+3}\}$. Since $V(z) \cap V(h) = \{w_a, w_{a+3}\}$, neither $x_a$ nor $x_{a+3}$ lies in $V(z)$, so $z(x_a \to w_a) = z(x_{a+3} \to w_{a+3}) = z$. Restrict $(x_a \to w_a, x_{a+3} \to w_{a+3})$ to the entries with target outside $V(L)$; if non-empty, append $\mathsf{HexGroup}(z, \cdot)$ (potential at most $y_L = y_L^{e_{\mathrm{all}}(2)} = y_L^{e_{\mathrm{fp}}(2)}$).
- $m = 3$: $h = (q, x_a, x_{a+1}, x_{a+2}, x_{a+3}, x_{a+4})$, so $w_a = w_{a+4} = q$. Because $\{x_a, q\}, \{x_{a+4}, q\} \notin E(L)$ are two distinct edges incident to $q$ and $\deg_{\mathbb{H}}(q) = 3$, $q$ cannot have degree $2$ in $L$; thus $q \in N_{\mathbb{H}}(L)$ with $|N_{\mathbb{H}}(q) \cap V(L)| \ge 2$. This rules out $m = 3$ when $L$ is FP-locally valid. For $Q_{\mathrm{run}}(L)$, Lemma 3.2(3) gives $q \in V'$; append $\mathsf{ForcedIso}(q)$ (potential $1$), and if $w_{a+2} \notin V(L)$ append $\mathsf{Free}(x_{a+2} \to w_{a+2}, L)$ (total potential at most $y_L = y_L^{e_{\mathrm{all}}(3)}$).
- $m = 4$: $h = (x_a, x_{a+1}, x_{a+2}, x_{a+3}, x_{a+4}, x_{a+5})$, so $w_a = x_{a+5} \in V(L)$ and $w_{a+5} = x_a \in V(L)$. For each $i \in \{a+2, a+3\}$ with $w_i \notin V(L)$, append $\mathsf{Free}(x_i \to w_i, L)$ (total potential at most $y_L^2 = y_L^{e_{\mathrm{all}}(4)} = y_L^{e_{\mathrm{fp}}(4)}$).

Every index $i \in \mathbb{Z}/\ell\mathbb{Z}$ either satisfies $t_{i-1} = t_i = t_{i+1}$ (so $x_i$ is an interior vertex of a run of length $3$ or $4$, and $w_i$ is covered above) or satisfies $t_i \neq t_{i+1}$ or $t_{i-1} \neq t_i$ (so $x_i$ immediately precedes or follows an opposite run, and $w_i$ is covered above). Thus every vertex of $N_{\mathbb{H}}(L)$ is covered.

(3) For $L \in \mathcal{C}_\ell(v_0; v_1, v_2)$, the turn $t_0$ is fixed by $(v_2, v_0, v_1)$, and $t_1, \dots, t_{\ell-4}$ uniquely determine $x_2, \dots, x_{\ell-3}$. The vertex $x_{\ell-2}$ is a common neighbor of the distinct vertices $x_{\ell-3}$ and $x_{\ell-1} = v_2$; since $\mathbb{H}$ has girth $6$ (Lemma 1.1(1)), at most one such $x_{\ell-2}$ exists. Hence $L \mapsto W(L) := (t_0, t_1, \dots, t_{\ell-4})$ is injective. Let $P_1, \dots, P_r$ be the maximal runs of $W(L)$, of lengths $a_1, \dots, a_r$ summing to $\ell - 3 \ge 7$. Since $t_0$ is fixed, $W(L)$ is uniquely determined by $(a_1, \dots, a_r)$. Each $a_j \in \{1, 2, 3, 4\}$, so $r \ge 2$ (as $\ell - 3 \ge 7 > 4$). The interior runs $P_2, \dots, P_{r-1}$ are complete maximal cyclic runs of $L$ (so $a_j \in \{1, 2, 4\}$ if $L$ is FP-locally valid). Because $P_r$ is preceded by $P_{r-1}$ of the opposite letter and $P_1$ is followed by $P_2$ of the opposite letter (including when $r = 2$), the remaining maximal cyclic runs of $L$ are precisely the maximal runs $S_1, \dots, S_q$ of the linear word $P_r t_{\ell-3} t_{\ell-2} t_{\ell-1} P_1$, of total length $a_1 + a_r + 3 \ge 5$.

Since every $|S_i| \le 4$, we have $q \ge 2$, with $|S_1| = a_r + d_1 \le 4$, $|S_q| = a_1 + d_2 \le 4$ ($d_1, d_2 \ge 0$), and $\sum_{i=2}^{q-1} |S_i| = 3 - d_1 - d_2$. Because $e_{\mathrm{all}}(a + d) \le e_{\mathrm{all}}(a) + d$ and $e_{\mathrm{all}}(b) \le b$ on $\{1,2,3,4\}$,
$$
\sum_{i=1}^q e_{\mathrm{all}}(|S_i|) \le (e_{\mathrm{all}}(a_r) + d_1) + (3 - d_1 - d_2) + (e_{\mathrm{all}}(a_1) + d_2) = e_{\mathrm{all}}(a_1) + e_{\mathrm{all}}(a_r) + 3.
$$
If $r_*^4 \ge y_L(r_*^3 + r_*^2 + r_*) + y_L^2$, then $\sum_{a=1}^4 y_L^{e_{\mathrm{all}}(a)} r_*^{-a} \le 1$, so by induction on $M \ge 0$ (as in the proof of Theorem 1) the sum of $\prod_{j=2}^{r-1} y_L^{e_{\mathrm{all}}(a_j)}$ over all compositions of $M$ into $\{1,2,3,4\}$ is at most $r_*^M$. Summing over $a_1, a_r \in \{1,2,3,4\}$ with $a_1 + a_r \le \ell - 3$ and $M = \ell - 3 - a_1 - a_r$ gives
$$
\sum_{L \in \mathcal{C}_\ell(v_0; v_1, v_2)} y_L^{e_{\mathrm{all}}(L)} \le y_L^3 r_*^{\ell - 3} \left(\sum_{a=1}^4 \frac{y_L^{e_{\mathrm{all}}(a)}}{r_*^a}\right)^2 \le y_L^3 r_*^{\ell - 3},
$$
proving (3.2). For $L \in \mathcal{C}_\ell^{\mathrm{fp}}(v_0; v_1, v_2)$, we have $e_{\mathrm{fp}}(b) \le b/2$ for all $b \in \{1, 2, 4\}$, so the integer $\sum_{i=1}^q e_{\mathrm{fp}}(|S_i|)$ is at most $\lfloor (a_1 + a_r + 3)/2 \rfloor$. If $r_*^4 \ge r_*^3 + y_L r_*^2 + y_L^2$, then $r_*^{-1} + y_L r_*^{-2} + y_L^2 r_*^{-4} \le 1$, so the sum over compositions of $M$ into $\{1, 2, 4\}$ is at most $r_*^M$, and summing over $a_1, a_r \in \{1, 2, 3, 4\}$ with $a_1 + a_r \le \ell - 3$ yields (3.3). $\square$

**Exact task cover for short loops.** Fix the canonical directed edge $(v_0, u_0) := ((0,0,0), (0,0,1))$, with $N_{\mathbb{H}}(v_0) = \{u_0, v_1, v_2\}$, $v_1 = (-1,0,1)$, $v_2 = (0,-1,1)$, and $N_{\mathbb{H}}(u_0) = \{v_0, u_1, u_2\}$, $u_1 = (1,0,0)$, $u_2 = (0,1,0)$. For an entry type $t \in \{I, L\}$, set $U_0(I) := \{u_0\}$ and $U_0(L) := \{u_0, u_1, u_2\}$. Let $\mathcal{L}_\ell^I$ be the set of simple cycles $L$ of length $\ell$ containing $v_0$ and avoiding $U_0(I)$, let $\mathcal{L}_\ell^L := \{L \in \mathcal{L}_\ell^I : V(L) \cap U_0(L) = \emptyset\}$, and let $\mathcal{L}_\ell^{\mathrm{fp}} := \{L \in \mathcal{L}_\ell^L : L \text{ is FP-locally valid}\}$.

For $L \in \mathcal{L}_\ell^t$, construct a task list $Q_{\mathrm{ex}}(L, t)$ covering $N_{\mathbb{H}}(L) \setminus \{u_0\}$ as follows:
1. For each $w \in N_{\mathbb{H}}(L) \setminus \{u_0\}$ with $|N_{\mathbb{H}}(w) \cap V(L)| \ge 2$, append $\mathsf{ForcedIso}(w)$ (valid by Lemma 3.2(3)).
2. For each $w \in N_{\mathbb{H}}(L) \setminus \{u_0\}$ with a unique neighbor $p_w \in V(L)$, set $z_w := z(p_w \to w)$. Call $z_w$ *$t$-forced* if $V(z_w) \cap (V(L) \cup U_0(t)) \neq \emptyset$, or if $t = L$ and $N_{\mathbb{H}}(V(z_w)) \cap N_{\mathbb{H}}(L) \cap U_0(L) \neq \emptyset$. Whenever $z_w$ is $t$-forced, append $\mathsf{Forced}(p_w \to w, L)$. (Validity when $U_0(t) \subset V$, and $U_0(L) \subset V(\eta)$ for $t = L$: if $w \notin V$, the first condition contradicts Lemma 3.2(2), and the second yields some $y \in U_0(L) \cap V'$ by Lemma 3.2(4), contradicting $y \in V(\eta)$.)
3. Group the remaining (unforced) vertices $w$ by their hexagon $z_w$. For each group of size $s \ge 2$ (necessarily $s \le |V(z_w)| = 6$), append $\mathsf{HexGroup}(z_w, ((p_w \to w)))$. Sort the singleton vertices $w$ (whose group has size $1$) in lexicographic order of $(i, j, s)$, and greedily scan $i = 1, \dots, n_s$: if $w^{(i)}$ is unmatched, match it with the first unmatched $w^{(j)}$ ($j > i$) such that $(p_{w^{(i)}} \to w^{(i)}, p_{w^{(j)}} \to w^{(j)})$ is a symmetric conflict pair of $L$. Append $\mathsf{Pair}$ for each matched pair and $\mathsf{Free}(p_w \to w, L)$ for each unmatched singleton.

Then $B(Q_{\mathrm{ex}}(L, t)) = y_L^{\kappa_t(L)}$, where $\kappa_t(L)$ equals the number of multi-vertex groups plus $n_s$ minus the number of matched pairs. For $L \in \mathcal{L}_\ell^{\mathrm{fp}}$ in the FP regime, define $Q_{\mathrm{ex}}^{\mathrm{fp}}(L)$ identically with $t = L$, except that $z_w$ is called *FP-forced* whenever $V(z_w) \cap (V(L) \cup U_0(L)) \neq \emptyset$ or $N_{\mathbb{H}}(V(z_w)) \cap N_{\mathbb{H}}(L) \neq \emptyset$ (valid by Lemma 3.2(2),(4) since $V' = \emptyset$), and each remaining distinct hexagon $z_w$ yields a single $\mathsf{HexGroup}$ (or $\mathsf{Free}$ if $s = 1$). Then $B(Q_{\mathrm{ex}}^{\mathrm{fp}}(L)) = y_L^{\kappa_{\mathrm{fp}}(L)}$, where $\kappa_{\mathrm{fp}}(L)$ is the number of distinct non-FP-forced hexagons $z_w$. For any other directed edge $(v, u)$ of $\mathbb{H}$, fix an automorphism $\varphi_{v,u}$ of $\mathbb{H}$ mapping $(v_0, u_0)$ to $(v, u)$ and transport the task lists via $\varphi_{v,u}$.

**Lemma 3.4 (Ten-gon mutual exclusion).**
In the canonical frame $(v_0, u_0)$, we have $\mathcal{L}_{10}^I = \mathcal{L}_{10}^L = \mathcal{L}_{10}^{\mathrm{fp}} = \{L_0, L_1, L_2, L_3\}$, where $L_i := E((0,0)) \triangle E(z_i)$ for $z_0 = (-1,1)$, $z_1 = (-1,0)$, $z_2 = (0,-1)$, $z_3 = (1,-1)$.
1. *(Finite $x$.)* For each ordered pair $(i, j)$ with $i, j \in \{0,1,2,3\}$ and $|i - j| = 1$, $L_i$ has a symmetric conflict pair with target vertices $p_{ij} \subset V(L_j)$ (each having a unique neighbor in $V(L_i)$):
   $$
   \begin{aligned}
   p_{01} &= \bigl((-2,0,0),\, (-1,-1,0)\bigr), & p_{10} &= \bigl((-2,1,0),\, (-1,1,0)\bigr), & p_{12} &= \bigl((-1,-2,1),\, (0,-2,1)\bigr), \\
   p_{21} &= \bigl((-2,-1,1),\, (-2,0,1)\bigr), & p_{23} &= \bigl((1,-2,0),\, (1,-1,0)\bigr), & p_{32} &= \bigl((-1,-1,0),\, (0,-2,0)\bigr).
   \end{aligned}
   $$
   Put $\beta_L(i) := 5$ for all $i$, $\beta_I(0) = \beta_I(3) := 6$, and $\beta_I(1) = \beta_I(2) := 5$. For each $i$ and $t \in \{I, L\}$, $L_i$ admits a valid task cover $Q_i^t$ of $N_{\mathbb{H}}(L_i) \setminus \{u_0\}$ of potential $y_L^{\beta_t(i)}$ containing $\mathsf{Pair}(p_{ij})$ for every $j \in \{0,1,2,3\}$ with $|i - j| = 1$ (so removing one such $\mathsf{Pair}(p_{ij})$ leaves potential $y_L^{\beta_t(i) - 1}$). Moreover, for every $y \ge 1$, every $P \ge 0$, and every subset $A \subset \{0,1,2,3\}$, writing $\delta_A(i) := 1$ if $\{i-1, i+1\} \cap A \neq \emptyset$ and $0$ otherwise,
   $$
   \sum_{i \in A} P^{\delta_A(i)} y^{\beta_I(i) - \delta_A(i)} \le 2 \max\{y^2, P(y+1)\}\, y^4, \qquad
   \sum_{i \in A} P^{\delta_A(i)} y^{\beta_L(i) - \delta_A(i)} \le 2 \max\{y, 2P\}\, y^4. \tag{3.4}
   $$
2. *(Fully packed.)* We have $\kappa_{\mathrm{fp}}(L_0) = \kappa_{\mathrm{fp}}(L_3) = 4$ and $\kappa_{\mathrm{fp}}(L_1) = \kappa_{\mathrm{fp}}(L_2) = 3$. For every ordered pair $(i, j)$ with $i \neq j$ and $\{i, j\} \neq \{0, 3\}$, there exists an FP-forced vertex $w \in N_{\mathbb{H}}(L_i) \setminus \{u_0\}$ belonging to $V(L_j)$ (namely either vertex of $p_{ij}$ when $|i - j| = 1$, together with $(-1,-1,0)$ for $(0,2)$ and $(3,1)$, $(0,-2,1)$ for $(1,3)$, and $(-2,0,1)$ for $(2,0)$). Consequently, for every $G \in [0, 1/2]$, $y := 1 + G$, and every $A \subset \{0,1,2,3\}$, writing $\delta_A^{\mathrm{fp}}(i) := 1$ if there exists $j \in A \setminus \{i\}$ with $\{i, j\} \neq \{0, 3\}$ and $0$ otherwise,
   $$
   \sum_{i \in A} G^{\delta_A^{\mathrm{fp}}(i)} y^{\kappa_{\mathrm{fp}}(L_i)} \le 2 y^4. \tag{3.5}
   $$

*Proof.*
The exact enumeration in `verify.py` (Section 3) confirms $|\mathcal{L}_{10}^I| = 4$, and Section 2 verifies directly from the coordinates that $L_0, L_1, L_2, L_3$ are four distinct $10$-cycles containing $v_0$ and avoiding $U_0(L)$, each with $|N_{\mathbb{H}}(L_i)| = 8$ (all of degree $1$ into $L_i$); that $L_0, L_3$ each have $1$ $L$-forced vertex and $3$ FP-forced vertices in $N_{\mathbb{H}}(L_i) \setminus \{u_0\}$ while $L_1, L_2$ each have $0$ $L$-forced and $4$ FP-forced vertices; that the six pairs $p_{ij}$ are symmetric conflict pairs disjoint from $\{u_0\}$, from the $L$-forced vertices, and from one another (for $i \in \{1,2\}$), with $p_{ij} \subset V(L_j)$; and that the four additional FP-forced witnesses lie in $V(L_j)$. (In particular, for $i \in \{0,3\}$, $7$ vertices split into $1$ pair plus $5$ free vertices for $t = I$, or $1$ pair, $1$ forced, and $4$ free for $t = L$; for $i \in \{1,2\}$, $7$ vertices split into $2$ pairs plus $3$ free vertices; and for FP, $Q_{\mathrm{ex}}^{\mathrm{fp}}(L_i)$ has at most $7 - 3 = 4$ (resp. $7 - 4 = 3$) distinct non-FP-forced hexagons, with equality for all four since the $\ell = 10$ histogram in `verify.py` (Section 3) is `{3:2, 4:2}`.)

For (3.4), divide by $y^4$ and check all $16$ subsets $A \subset \{0,1,2,3\}$ (with $y \ge 1$, $P \ge 0$). For $t = I$: $A = \emptyset$ gives $0$; $|A| = 1$ gives at most $y^2$; $\{0,3\}$ gives $2y^2$; $\{0,2\}, \{1,3\}$ give $y^2 + y \le 2y^2$; $\{0,1\}, \{2,3\}$ give $P(y+1)$; $\{1,2\}$ gives $2P \le 2P(y+1)$; $\{0,1,3\}, \{0,2,3\}$ give $y^2 + P(y+1) \le 2\max\{y^2, P(y+1)\}$; $\{0,1,2\}, \{1,2,3\}$ give $P(y+2) \le 2P(y+1)$; and $\{0,1,2,3\}$ gives $2P(y+1)$. For $t = L$: $|A| \le 1$ gives at most $y$; $\{0,3\}, \{0,2\}, \{1,3\}$ give $2y$; $\{0,1\}, \{1,2\}, \{2,3\}$ give $2P$; $\{0,1,3\}, \{0,2,3\}$ give $y + 2P \le 2\max\{y, 2P\}$; $\{0,1,2\}, \{1,2,3\}$ give $3P \le 4P$; and $\{0,1,2,3\}$ gives $4P$.

For (3.5): if $A \subset \{0,3\}$, the sum is at most $2y^4$; if $A = \{1\}$ or $\{2\}$, it is $y^3 \le 2y^4$; otherwise $|A| \ge 2$ and $A \cap \{1,2\} \neq \emptyset$, so $\delta_A^{\mathrm{fp}}(i) = 1$ for every $i \in A$, giving at most $G(2y^4 + 2y^3) \le 4 G y^4 \le 2y^4$ since $G \le 1/2$. $\square$

### 3.3. Task-queue induction and completion of the proof

For $n > 0$, $x \in (0, \infty]$, and $\rho > 1$, define the tilted atom weights
$$
w_{\mathrm{iso}} := \begin{cases} \dfrac{\rho}{n^{1/6} x} & \text{if } x < \infty, \\ 0 & \text{if } x = \infty, \end{cases}
\qquad
w_\rho(\ell) := \frac{\rho^\ell}{n^{\ell/6 - 1}} = \rho^\ell n^{1 - \ell/6} \qquad (\ell \ge 10).
$$
For an admissible pair $(V, \eta)$ (FP-admissible if $x = \infty$), define $W_\rho(V, \eta) := w_{\mathrm{iso}}^{|V'|} \prod_{L \in \eta} w_\rho(|L|)$ (with $0^0 := 1$). Since $|V| = |V'| + \sum_{L \in \eta} |L|$, we have $W_\rho(V, \eta) = \rho^{|V|} (n^{1/6} x)^{-|V'|} \prod_{L \in \eta} n^{1 - |L|/6}$ (and $\rho^{|V|} \prod_{L \in \eta} n^{1 - |L|/6}$ at $x = \infty$).

For $\ell \ge 10$ even and $e \ge 0$, write $h_{\ell, e}^I := |\{L \in \mathcal{L}_\ell^I : \kappa_I(L) = e\}|$, $h_{\ell, e}^L := |\{L \in \mathcal{L}_\ell^L : \kappa_L(L) = e\}|$, and $h_{\ell, e}^{\mathrm{fp}} := |\{L \in \mathcal{L}_\ell^{\mathrm{fp}} : \kappa_{\mathrm{fp}}(L) = e\}|$.

**Lemma 3.5 (Task-queue generating-function bound).**
Fix $n > 0$, $x \in (0, \infty]$, and $\rho > 1$.
- *(a) (General regime, $x \in (0, \infty]$.)* Suppose there exist $G_I, G_L \in (0, 1]$ and $r_* > 1$ such that, with $y_L := 1 + G_L$ and $P := 2 w_{\mathrm{iso}}(1 + G_I) + G_L$, we have $2 w_{\mathrm{iso}}(1 + G_I) \le 1$, $r_*^4 \ge y_L(r_*^3 + r_*^2 + r_*) + y_L^2$, $\rho r_* < n^{1/6}$, and
  $$
  \begin{aligned}
  \mathrm{RHS}_I &:= w_{\mathrm{iso}}(1 + G_I)^2 + 2 w_\rho(10) \max\{y_L^2, P(y_L + 1)\} y_L^4 + \sum_{\substack{12 \le \ell \le 28 \\ \ell \text{ even}}} w_\rho(\ell) \sum_{e} h_{\ell, e}^I y_L^e + \mathrm{tail} \le G_I, \\
  \mathrm{RHS}_L &:= w_{\mathrm{iso}}(1 + G_I)^2 + 2 w_\rho(10) \max\{y_L, 2P\} y_L^4 + \sum_{\substack{12 \le \ell \le 28 \\ \ell \text{ even}}} w_\rho(\ell) \sum_{e} h_{\ell, e}^L y_L^e + \mathrm{tail} \le G_L,
  \end{aligned} \tag{3.6}
  $$
  where $\mathrm{tail} := y_L^3 r_*^{27} w_\rho(30) / \bigl(1 - (\rho r_* / n^{1/6})^2\bigr)$. Then for every $v_* \in V(\mathbb{H})$,
  $$
  \sum_{\substack{(V, \eta) \text{ admissible} \\ v_* \in V(\eta)}} W_\rho(V, \eta) \le C_{\mathrm{root}} := \frac{3 y_L^3 r_*^7 w_\rho(10)}{1 - (\rho r_* / n^{1/6})^2}. \tag{3.7}
  $$
- *(b) (FP regime, $x = \infty$.)* Suppose there exist $G \in (0, 1/2]$ and $r_* > 1$ such that, with $y_L := 1 + G$, we have $r_*^4 \ge r_*^3 + y_L r_*^2 + y_L^2$, $\rho r_* < n^{1/6}$, and
  $$
  \mathrm{RHS}_{\mathrm{fp}} := 2 w_\rho(10) y_L^4 + \sum_{\substack{12 \le \ell \le 38 \\ \ell \text{ even}}} w_\rho(\ell) \sum_{e} h_{\ell, e}^{\mathrm{fp}} y_L^e + \frac{C_{\mathrm{fp}}(y_L, r_*) r_*^{37} w_\rho(40)}{1 - (\rho r_* / n^{1/6})^2} \le G. \tag{3.8}
  $$
  Then for every $v_* \in V(\mathbb{H})$,
  $$
  \sum_{\substack{(V, \eta) \text{ FP-admissible} \\ v_* \in V(\eta)}} W_\rho(V, \eta) \le C_{\mathrm{root}}^{\mathrm{fp}} := \frac{3 C_{\mathrm{fp}}(y_L, r_*) r_*^7 w_\rho(10)}{1 - (\rho r_* / n^{1/6})^2}. \tag{3.9}
  $$

*Proof.*
We treat (a) and (b) simultaneously; in (b), set $G_I := 0$, $G_L := G$, $w_{\mathrm{iso}} := 0$, and let $\mathfrak{A}$ be the class of FP-admissible pairs (in (a), $\mathfrak{A}$ is the class of all admissible pairs, noting that if $x = \infty$ in (a) then $w_{\mathrm{iso}} = 0$ and pairs with $V' \neq \emptyset$ contribute $0$). Note that $w_{\mathrm{iso}}(1 + G_I) \le 2 w_{\mathrm{iso}}(1 + G_I) \le 1$, so $P \le y_L$.

Fix an integer budget $N \ge 1$. A *state* is a quadruple $\Sigma = (S_{\mathrm{in}}, \eta_{\mathrm{in}}, S_{\mathrm{out}}, Q)$ where $S_{\mathrm{in}} \subset V(\mathbb{H})$ is finite and non-empty, $S_{\mathrm{out}} \subset V(\mathbb{H})$ is finite and disjoint from $S_{\mathrm{in}}$, $\eta_{\mathrm{in}}$ is a collection of pairwise vertex-disjoint simple cycles of length at least $10$ with $V(\eta_{\mathrm{in}}) \subset S_{\mathrm{in}}$, and $Q$ is a finite tuple of tasks. Given a set $S^+ \in \{S_{\mathrm{in}}, S_{\mathrm{in}} \cup \{v\}\}$ (with $v \notin S_{\mathrm{in}}$), we say $\Sigma$ is *$S^+$-valid* if:
- *(Coverage.)* For every $x \in V(\eta_{\mathrm{in}})$, every $w \in N_{\mathbb{H}}(x)$ either lies in $S^+ \cup S_{\mathrm{out}}$ or is a target of some task in $Q$. For every $x \in S_{\mathrm{in}} \setminus V(\eta_{\mathrm{in}})$, either $Q$ contains $\mathsf{Iso}(x, k)$ for some $k \in \{0,1,2\}$, or else $N_{\mathbb{H}}(x) \subset S^+ \cup S_{\mathrm{out}}$ and for every pair of distinct $a, b \in N_{\mathbb{H}}(x) \cap S_{\mathrm{out}}$, the vertex $x'$ opposite $x$ on the hexagon containing $a, x, b$ either lies in $S^+$ or is the target of a $\mathsf{ForcedIso}(x')$ task in $Q$.
- *(Preconditions.)* For each $\mathsf{Free}(u \to w, t)$ or $\mathsf{Forced}(u \to w, t)$ in $Q$, $u \in S_{\mathrm{in}}$, $\{u, w\} \in E(\mathbb{H})$, and $t = L$ iff $u \in V(\eta_{\mathrm{in}})$. For each $\mathsf{ForcedIso}(w)$ in $Q$, $|N_{\mathbb{H}}(w) \cap (S^+ \cup S_{\mathrm{out}})| \ge 2$. For each $\mathsf{Pair}(u_1 \to w_1, u_2 \to w_2)$ in $Q$, it is a symmetric conflict pair of some $L \in \eta_{\mathrm{in}}$. For each $\mathsf{HexGroup}(z, ((u_1 \to w_1), \dots, (u_s \to w_s)))$ in $Q$, $1 \le s \le 6$, $w_1, \dots, w_s \in V(z)$ are distinct, and each $u_r \in V(\eta_{\mathrm{in}})$ is adjacent to $w_r$ with $z(u_r \to w_r) = z$. For each $\mathsf{Iso}(x, k)$ in $Q$, $x \in S_{\mathrm{in}} \setminus V(\eta_{\mathrm{in}})$ and $|N_{\mathbb{H}}(x) \setminus (S^+ \cup S_{\mathrm{out}})| \le k$.

Let $\operatorname{Comp}_N(\Sigma)$ be the set of $(V, \eta) \in \mathfrak{A}$ with $|V| \le N$ such that: $S_{\mathrm{in}} \subset V$; $S_{\mathrm{out}} \cap V = \emptyset$; $\eta_{\mathrm{in}} \subset \eta$ and no cycle of $\eta \setminus \eta_{\mathrm{in}}$ meets $S_{\mathrm{in}}$ (so $S_{\mathrm{in}} \setminus V(\eta_{\mathrm{in}}) \subset V'$); $w \in V$ for every $\mathsf{Forced}(u \to w, t)$ in $Q$; and $w \in V'$ for every $\mathsf{ForcedIso}(w)$ in $Q$. For $(V, \eta) \in \operatorname{Comp}_N(\Sigma)$, define the remaining weight
$$
W_{\mathrm{rem}}(\Sigma; V, \eta) := w_{\mathrm{iso}}^{|V' \setminus S_{\mathrm{in}}|} \prod_{L \in \eta \setminus \eta_{\mathrm{in}}} w_\rho(|L|),
$$
and put $\Phi_N(\Sigma) := \sum_{(V, \eta) \in \operatorname{Comp}_N(\Sigma)} W_{\mathrm{rem}}(\Sigma; V, \eta)$ and $\Phi_N(\Sigma; v \in V) := \sum_{(V, \eta) \in \operatorname{Comp}_N(\Sigma) :\, v \in V} W_{\mathrm{rem}}(\Sigma; V, \eta)$.

We prove by strong induction on $m \in \{0, 1, \dots, N\}$ the following two claims:
- **Claim B($m$):** For every state $\Sigma = (S_{\mathrm{in}}, \eta_{\mathrm{in}}, S_{\mathrm{out}}, Q)$ with $N - |S_{\mathrm{in}}| = m$, every $v \notin S_{\mathrm{in}}$ such that $\Sigma$ is $(S_{\mathrm{in}} \cup \{v\})$-valid, and every $u \in S_{\mathrm{in}} \cap N_{\mathbb{H}}(v)$ (with $t := L$ if $u \in V(\eta_{\mathrm{in}})$ and $t := I$ otherwise), $\Phi_N(\Sigma; v \in V) \le G_t B(Q)$.
- **Claim A($m$):** For every $S_{\mathrm{in}}$-valid state $\Sigma = (S_{\mathrm{in}}, \eta_{\mathrm{in}}, S_{\mathrm{out}}, Q)$ with $N - |S_{\mathrm{in}}| = m$, $\Phi_N(\Sigma) \le B(Q)$.

Throughout, observe the following convention: whenever a branch constrains $(V, \eta)$ so that a set $X \subset V(\mathbb{H})$ is disjoint from $V$, if $X \cap S_{\mathrm{in}} \neq \emptyset$ then the branch is empty and contributes $0$; otherwise replacing $S_{\mathrm{out}}$ by $S_{\mathrm{out}} \cup X$ preserves disjointness from $S_{\mathrm{in}}$ and can only enlarge $S^+ \cup S_{\mathrm{out}}$, preserving all coverage and precondition bounds (note that if an already-expanded $x \in S_{\mathrm{in}} \setminus V(\eta_{\mathrm{in}})$ had $N_{\mathbb{H}}(x) \subset S^+ \cup S_{\mathrm{out}}$, then any neighbor of $x$ in $X$ cannot lie in $S_{\mathrm{in}}$; in Claim A it already lay in $S_{\mathrm{out}}$, and in Claim B we only enlarge $S_{\mathrm{out}}$ after $v$ has entered $S_{\mathrm{in}}$, so no new pair $a, b \in N_{\mathbb{H}}(x) \cap S_{\mathrm{out}}$ is ever created). Similarly, dropping a $\mathsf{Forced}$ or $\mathsf{ForcedIso}$ task can only enlarge $\operatorname{Comp}_N$, and any branch whose revealed vertex set exceeds $N$ is empty and contributes $0$.

Fix $m \ge 0$ and assume Claims A($m'$) and B($m'$) hold for all $0 \le m' < m$.

*Helper step (resolving an unknown conflict pair).* Suppose for some $0 \le m' \le m$ that Claim B($m'$) holds (and Claim A($m' - 1$) holds if $m' \ge 1$). Let $\Sigma' = (S'_{\mathrm{in}}, \eta'_{\mathrm{in}}, S_{\mathrm{out}}, Q' + (p))$ be $S'_{\mathrm{in}}$-valid with $N - |S'_{\mathrm{in}}| = m'$, where $p = \mathsf{Pair}(u_1 \to w_1, u_2 \to w_2)$ satisfies $w_1, w_2 \notin S'_{\mathrm{in}} \cup S_{\mathrm{out}}$. Partition $\operatorname{Comp}_N(\Sigma')$ according to whether $w_1, w_2 \in V$:
1. $w_1 \notin V, w_2 \notin V$: empty by Lemma 3.2(4).
2. $w_1 \notin V, w_2 \in V$: by Lemma 3.2(2),(4), $V(z(u_1 \to w_1)) \cap V = \emptyset$ and $w_2 \in V'$. Set $S''_{\mathrm{out}} := S_{\mathrm{out}} \cup V(z(u_1 \to w_1))$ (if disjoint from $S'_{\mathrm{in}}$; note $w_2 \notin V(z(u_1 \to w_1))$) and $S''_{\mathrm{in}} := S'_{\mathrm{in}} \cup \{w_2\}$. Then $w_2$ has neighbor $u_2 \in S''_{\mathrm{in}}$ and a neighbor $q \in V(z(u_1 \to w_1)) \subset S''_{\mathrm{out}}$ ($q \neq u_2$), so $|N_{\mathbb{H}}(w_2) \setminus (S''_{\mathrm{in}} \cup S''_{\mathrm{out}})| \le 1$. Thus $(S''_{\mathrm{in}}, \eta'_{\mathrm{in}}, S''_{\mathrm{out}}, Q' + (\mathsf{Iso}(w_2, 1)))$ is $S''_{\mathrm{in}}$-valid (with $w_1 \in S''_{\mathrm{out}}$ and $w_2 \in S''_{\mathrm{in}}$), and Claim A($m' - 1$) (if $m' \ge 1$; else $0$) bounds this branch by $w_{\mathrm{iso}}(1 + G_I) B(Q')$.
3. $w_1 \in V, w_2 \notin V$: symmetrically bounded by $w_{\mathrm{iso}}(1 + G_I) B(Q')$.
4. $w_1 \in V, w_2 \in V$: the state $(S'_{\mathrm{in}}, \eta'_{\mathrm{in}}, S_{\mathrm{out}}, Q' + (\mathsf{Forced}(u_2 \to w_2, L)))$ is $(S'_{\mathrm{in}} \cup \{w_1\})$-valid, so Claim B($m'$) bounds this branch by $G_L \cdot 1 \cdot B(Q')$.

Summing gives $\Phi_N(\Sigma') \le (2 w_{\mathrm{iso}}(1 + G_I) + G_L) B(Q') = P B(Q')$.

*Proof of Claim B($m$).* If $v \in S_{\mathrm{out}}$ or $m = 0$, then $\Phi_N(\Sigma; v \in V) = 0 \le G_t B(Q)$. In regime (b), if $t = I$ then $u \in S_{\mathrm{in}} \setminus V(\eta_{\mathrm{in}})$ requires $u \in V'$, so $\operatorname{Comp}_N(\Sigma) = \emptyset$ and $\Phi_N(\Sigma; v \in V) = 0 = G_I B(Q)$; thus assume $t = L$ in regime (b). Assume $v \notin S_{\mathrm{in}} \cup S_{\mathrm{out}}$ and $m \ge 1$. Partition $\{(V, \eta) \in \operatorname{Comp}_N(\Sigma) : v \in V\}$ according to the unique atom of $(V, \eta)$ containing $v$: either $v \in V'$ (only in regime (a)), or $v \in V(L)$ for a unique cycle $L \in \eta \setminus \eta_{\mathrm{in}}$ of even length $\ell \ge 10$ (Lemma 3.1(1)). In the latter case $V(L) \cap (S_{\mathrm{in}} \cup S_{\mathrm{out}}) = \emptyset$; in particular $u \notin V(L)$. Moreover, if $t = L$, then $u$ lies on some cycle $L_0 \in \eta_{\mathrm{in}}$ and $v \notin V(L_0)$, so both other neighbors of $u$ lie in $V(L_0) \subset V(\eta_{\mathrm{in}}) \subset S_{\mathrm{in}}$; hence $L$ avoids $\varphi_{v,u}(U_0(L))$, and $\varphi_{v,u}^{-1}(L) \in \mathcal{L}_\ell^t$ (and $\in \mathcal{L}_\ell^{\mathrm{fp}}$ in regime (b)). Because $S'_{\mathrm{in}} := S_{\mathrm{in}} \cup V(K) \supset S_{\mathrm{in}} \cup \{v\}$ for every atom $K$ containing $v$, all prior coverage and precondition bounds remain valid once $K$ is added, and $u \in S_{\mathrm{in}}$ is already covered.
- *Isolated atom $v \in V'$ (regime (a)):* Set $S'_{\mathrm{in}} := S_{\mathrm{in}} \cup \{v\}$. Since $u \in N_{\mathbb{H}}(v) \cap S'_{\mathrm{in}}$, $|N_{\mathbb{H}}(v) \setminus (S'_{\mathrm{in}} \cup S_{\mathrm{out}})| \le 2$. Applying Claim A($m - 1$) to $(S'_{\mathrm{in}}, \eta_{\mathrm{in}}, S_{\mathrm{out}}, Q + (\mathsf{Iso}(v, 2)))$ gives at most $w_{\mathrm{iso}}(1 + G_I)^2 B(Q)$.
- *Ten-gons ($\ell = 10$):* Assume $m \ge 10$ (else $0$), and write $\tilde{L}_i := \varphi_{v,u}(L_i)$ for $i \in \{0,1,2,3\}$ from Lemma 3.4. Define $A := \{i \in \{0,1,2,3\} : V(\tilde{L}_i) \cap (S_{\mathrm{in}} \cup S_{\mathrm{out}}) = \emptyset\}$ (note $A$ depends only on $\Sigma, v, u$). Only $i \in A$ can occur. Fix $i \in A$ and put $S'_{\mathrm{in}} := S_{\mathrm{in}} \cup V(\tilde{L}_i)$ ($N - |S'_{\mathrm{in}}| = m - 10 < m$) and $\eta'_{\mathrm{in}} := \eta_{\mathrm{in}} \cup \{\tilde{L}_i\}$.
  - In regime (a), let $\tilde{Q}_i^t := \varphi_{v,u}(Q_i^t)$. If $\delta_A(i) = 0$, Claim A($m - 10$) gives $w_\rho(10) y_L^{\beta_t(i)} B(Q)$. If $\delta_A(i) = 1$, pick $j \in \{i-1, i+1\} \cap A$; then $\tilde{p}_{ij} := \varphi_{v,u}(p_{ij}) \subset V(\tilde{L}_j) \cap N_{\mathbb{H}}(\tilde{L}_i)$ is disjoint from $S'_{\mathrm{in}} \cup S_{\mathrm{out}}$. Applying the helper step at $m' = m - 10 < m$ (using Claims B($m - 10$) and A($m - 11$)) gives $w_\rho(10) P y_L^{\beta_t(i) - 1} B(Q)$. Summing over $i \in A$ and applying (3.4) yields at most $2 w_\rho(10) \max\{y_L^2, P(y_L + 1)\} y_L^4 B(Q)$ for $t = I$ and $2 w_\rho(10) \max\{y_L, 2P\} y_L^4 B(Q)$ for $t = L$.
  - In regime (b), let $\tilde{Q}_i := \varphi_{v,u}(Q_{\mathrm{ex}}^{\mathrm{fp}}(L_i))$. If $\delta_A^{\mathrm{fp}}(i) = 0$, Claim A($m - 10$) gives $w_\rho(10) y_L^{\kappa_{\mathrm{fp}}(L_i)} B(Q)$. If $\delta_A^{\mathrm{fp}}(i) = 1$, pick $j \in A \setminus \{i\}$ with $\{i, j\} \neq \{0, 3\}$ and an FP-forced vertex $w \in N_{\mathbb{H}}(\tilde{L}_i) \cap V(\tilde{L}_j)$ (adjacent to $p_w \in V(\tilde{L}_i)$) by Lemma 3.4(2). Then $w \notin S'_{\mathrm{in}} \cup S_{\mathrm{out}}$, every completion with $\tilde{L}_i \in \eta$ has $w \in V$, and $(S'_{\mathrm{in}}, \eta'_{\mathrm{in}}, S_{\mathrm{out}}, Q + \tilde{Q}_i)$ is $(S'_{\mathrm{in}} \cup \{w\})$-valid, so Claim B($m - 10$) gives $w_\rho(10) G y_L^{\kappa_{\mathrm{fp}}(L_i)} B(Q)$. Summing over $i \in A$ and applying (3.5) yields at most $2 w_\rho(10) y_L^4 B(Q)$.
- *Medium loops ($12 \le \ell \le \ell_{\max}$, where $\ell_{\max} = 28$ in (a) and $38$ in (b)):* For each $L$ with $\varphi_{v,u}^{-1}(L) \in \mathcal{L}_\ell^t$ (resp. $\mathcal{L}_\ell^{\mathrm{fp}}$), apply Claim A($m - \ell$) (if $m \ge \ell$; else $0$) with the transported task list $Q_{\mathrm{ex}}$ (resp. $Q_{\mathrm{ex}}^{\mathrm{fp}}$), giving at most $w_\rho(\ell) y_L^{\kappa_t} B(Q)$ (resp. $w_\rho(\ell) y_L^{\kappa_{\mathrm{fp}}} B(Q)$).
- *Long loops ($\ell \ge \ell_{\max} + 2$, even):* Every such $L$ uses the two neighbors $\tilde{v}_1, \tilde{v}_2$ of $v$ other than $u$, so $L \in \mathcal{C}_\ell(v; \tilde{v}_1, \tilde{v}_2)$ (resp. $\mathcal{C}_\ell^{\mathrm{fp}}(v; \tilde{v}_1, \tilde{v}_2)$). Applying Claim A($m - \ell$) with $Q_{\mathrm{run}}(L)$ (resp. $Q_{\mathrm{run}}^{\mathrm{fp}}(L)$) and summing over even $\ell \ge \ell_{\max} + 2$ using (3.2) (resp. (3.3)) and $w_\rho(\ell + 2) r_*^2 / w_\rho(\ell) = (\rho r_* / n^{1/6})^2 < 1$ yields at most the tail term of (3.6) (resp. (3.8)) times $B(Q)$.

Summing all contributions and applying (3.6) (resp. (3.8)) gives $\Phi_N(\Sigma; v \in V) \le G_t B(Q)$, proving Claim B($m$).

*Proof of Claim A($m$).* With Claim B($m$) now established for *all* queues $Q$, we induct on $\operatorname{rk}(Q) \ge 0$.

If $\operatorname{rk}(Q) = 0$, then $Q = \emptyset$. Let $(V, \eta) \in \operatorname{Comp}_N(\Sigma)$. By coverage, for every $x \in S_{\mathrm{in}}$, we have $N_{\mathbb{H}}(x) \subset S_{\mathrm{in}} \cup S_{\mathrm{out}}$, so every neighbor of $x$ in $\mathbb{H}[V]$ lies in $S_{\mathrm{in}}$ (as $S_{\mathrm{out}} \cap V = \emptyset$). Moreover, if $x \in S_{\mathrm{in}}$ has a forced jump $\{x, x'\}$ in $\mathbb{H}_{\mathrm{jump}}(V)$, then $x \in S_{\mathrm{in}} \setminus V(\eta_{\mathrm{in}})$ (Lemma 3.2(5)) and the two neighbors $a, b$ of $x$ on the corresponding hexagon lie in $N_{\mathbb{H}}(x) \setminus V \subset S_{\mathrm{out}}$, so $x' \in S_{\mathrm{in}}$ by coverage. Since $S_{\mathrm{in}}$ is non-empty and $\mathbb{H}_{\mathrm{jump}}(V)$ is connected (Lemma 3.2(5)), $V = S_{\mathrm{in}}$, and hence $\eta = \eta_{\mathrm{in}}$. Thus $|\operatorname{Comp}_N(\Sigma)| \le 1$ and $W_{\mathrm{rem}}(\Sigma; S_{\mathrm{in}}, \eta_{\mathrm{in}}) = 1$, so $\Phi_N(\Sigma) \le 1 = B(\emptyset)$.

Now suppose $Q$ is non-empty; remove its first task $q$, leaving $Q'$. We check each of the six task types (writing $\operatorname{IH}$ for the inner induction hypothesis at smaller rank):
1. $q = \mathsf{Free}(u \to w, t)$ ($B = 1 + G_t$, $\operatorname{rk} = 1$): If $w \in S_{\mathrm{in}} \cup S_{\mathrm{out}}$, $\operatorname{IH}$ on $Q'$ gives $B(Q') \le (1 + G_t) B(Q')$. Otherwise split on $w \notin V$ (add $\{w\}$ to $S_{\mathrm{out}}$; $\operatorname{IH}$ on $Q'$ gives $B(Q')$) and $w \in V$ (Claim B($m$) on $Q'$ gives $G_t B(Q')$), summing to $(1 + G_t) B(Q')$.
2. $q = \mathsf{Forced}(u \to w, t)$ ($B = 1$, $\operatorname{rk} = 1$): If $w \in S_{\mathrm{out}}$, $\Phi_N(\Sigma) = 0$. If $w \in S_{\mathrm{in}}$, $\operatorname{IH}$ on $Q'$ gives $B(Q')$. Otherwise Claim B($m$) on $Q'$ gives $G_t B(Q') \le B(Q')$ (since $G_t \le 1$).
3. $q = \mathsf{ForcedIso}(w)$ ($B = 1$, $\operatorname{rk} = 1$): If $w \in S_{\mathrm{out}}$, $\Phi_N(\Sigma) = 0$. If $w \in S_{\mathrm{in}}$, $\operatorname{IH}$ on $Q'$ gives $B(Q')$. Otherwise every completion has $w \in V'$; setting $S'_{\mathrm{in}} := S_{\mathrm{in}} \cup \{w\}$, the precondition $|N_{\mathbb{H}}(w) \cap (S_{\mathrm{in}} \cup S_{\mathrm{out}})| \ge 2$ gives $|N_{\mathbb{H}}(w) \setminus (S'_{\mathrm{in}} \cup S_{\mathrm{out}})| \le 1$, so Claim A($m - 1$) (if $m \ge 1$; else $0$) on $Q' + (\mathsf{Iso}(w, 1))$ gives $w_{\mathrm{iso}}(1 + G_I) B(Q') \le B(Q')$.
4. $q = \mathsf{Pair}(u_1 \to w_1, u_2 \to w_2)$ ($B = y_L$, $\operatorname{rk} = 2$): If $w_1 \in S_{\mathrm{in}}$, replace $q$ by $\mathsf{Free}(u_2 \to w_2, L)$ ($\operatorname{rk} = 1 < 2$); $\operatorname{IH}$ gives $y_L B(Q')$. If $w_1 \in S_{\mathrm{out}}$, then by Lemma 3.2(2),(4) every completion has $V(z(u_1 \to w_1)) \cap V = \emptyset$ and $w_2 \in V'$; add $V(z(u_1 \to w_1))$ to $S_{\mathrm{out}}$ (giving $w_2$ at least two neighbors in $S_{\mathrm{in}} \cup S'_{\mathrm{out}}$, namely $u_2$ and a vertex of $V(z(u_1 \to w_1))$) and replace $q$ by $\mathsf{ForcedIso}(w_2)$ ($\operatorname{rk} = 1 < 2$); $\operatorname{IH}$ gives $B(Q') \le y_L B(Q')$. The cases $w_2 \in S_{\mathrm{in}}$ and $w_2 \in S_{\mathrm{out}}$ are symmetric. If $w_1, w_2 \notin S_{\mathrm{in}} \cup S_{\mathrm{out}}$, the helper step at $m' = m$ gives $P B(Q') \le y_L B(Q')$.
5. $q = \mathsf{HexGroup}(z, ((u_1 \to w_1), \dots, (u_s \to w_s)))$ ($B = y_L$, $\operatorname{rk} = 7$, $1 \le s \le 6$): By Lemma 3.2(2), if any $w_r \notin V$ then $V(z) \cap V = \emptyset$; hence in every completion, either $V(z) \cap V = \emptyset$ or $w_1, \dots, w_s \in V$. If $V(z) \cap S_{\mathrm{in}} \neq \emptyset$, replace $q$ by $\mathsf{Forced}(u_1 \to w_1, L), \dots, \mathsf{Forced}(u_s \to w_s, L)$ (total rank $s \le 6 < 7$); $\operatorname{IH}$ gives $B(Q') \le y_L B(Q')$. Else if some $w_r \in S_{\mathrm{out}}$, add $V(z)$ to $S_{\mathrm{out}}$ and drop $q$; $\operatorname{IH}$ gives $B(Q') \le y_L B(Q')$. Else all $w_r \notin S_{\mathrm{in}} \cup S_{\mathrm{out}}$; split on $w_1 \notin V$ (add $V(z)$ to $S_{\mathrm{out}}$, drop $q$; $\operatorname{IH}$ gives $B(Q')$) and $w_1 \in V$ (then $w_2, \dots, w_s \in V$; apply Claim B($m$) to $Q' + (\mathsf{Forced}(u_2 \to w_2, L), \dots, \mathsf{Forced}(u_s \to w_s, L))$ at $u_1 \to w_1$, giving $G_L B(Q')$), summing to $y_L B(Q')$.
6. $q = \mathsf{Iso}(x, k)$ ($B = (1 + G_I)^k$, $\operatorname{rk} = 4 + k$): If $k = 0$, then $N_{\mathbb{H}}(x) \subset S_{\mathrm{in}} \cup S_{\mathrm{out}}$. For every $a \in N_{\mathbb{H}}(x) \cap S_{\mathrm{out}}$, add $V(z(x \to a))$ to $S_{\mathrm{out}}$ (valid by Lemma 3.2(2)), forming $S'_{\mathrm{out}}$ (if disjoint from $S_{\mathrm{in}}$; note $N_{\mathbb{H}}(x) \cap S'_{\mathrm{out}} = N_{\mathbb{H}}(x) \cap S_{\mathrm{out}}$ since $N_{\mathbb{H}}(x) \subset S_{\mathrm{in}} \cup S_{\mathrm{out}}$). For each of the at most $\binom{3}{2} = 3$ pairs of distinct $a, b \in N_{\mathbb{H}}(x) \cap S_{\mathrm{out}}$, let $x'$ be the vertex opposite $x$ on the hexagon containing $a, x, b$; by Lemma 3.2(5), $x' \in V'$ and its two neighbors $a', b'$ on that hexagon lie in $V(z(x \to a)) \cup V(z(x \to b)) \subset S'_{\mathrm{out}}$, so $|N_{\mathbb{H}}(x') \cap (S_{\mathrm{in}} \cup S'_{\mathrm{out}})| \ge 2$. Replace $q$ by these at most $3$ tasks $\mathsf{ForcedIso}(x')$ (total rank $\le 3 < 4$); $\operatorname{IH}$ gives $B(Q')$. If $k \ge 1$ and $N_{\mathbb{H}}(x) \subset S_{\mathrm{in}} \cup S_{\mathrm{out}}$, replace $q$ by $\mathsf{Iso}(x, 0)$ (rank $4 < 4 + k$); $\operatorname{IH}$ gives $B(Q') \le (1 + G_I)^k B(Q')$. Otherwise pick $w \in N_{\mathbb{H}}(x) \setminus (S_{\mathrm{in}} \cup S_{\mathrm{out}})$ and split on $w \notin V$ (add $\{w\}$ to $S_{\mathrm{out}}$, replace $q$ by $\mathsf{Iso}(x, k-1)$ of rank $3 + k < 4 + k$; $\operatorname{IH}$ gives $(1 + G_I)^{k-1} B(Q')$) and $w \in V$ (apply Claim B($m$) to $Q' + (\mathsf{Iso}(x, k-1))$ at $x \to w$, which is $(S_{\mathrm{in}} \cup \{w\})$-valid since $|N_{\mathbb{H}}(x) \setminus (S_{\mathrm{in}} \cup \{w\} \cup S_{\mathrm{out}})| \le k - 1$, giving $G_I (1 + G_I)^{k-1} B(Q')$), summing to $(1 + G_I)^k B(Q')$.

This completes the induction. Finally, fix $v_* \in V(\mathbb{H})$ and $N \ge 1$. For any $(V, \eta) \in \mathfrak{A}$ with $v_* \in V(\eta)$ and $|V| \le N$, let $L_* \in \eta$ be the unique cycle containing $v_*$ (of even length $\ell \ge 10$). Applying Claim A($N - \ell$) to $(V(L_*), \{L_*\}, \emptyset, Q_{\mathrm{run}}(L_*))$ (resp. $Q_{\mathrm{run}}^{\mathrm{fp}}(L_*)$ in (b)), summing over the $3$ unordered pairs $\{v_1, v_2\} \subset N_{\mathbb{H}}(v_*)$ and over all $L_* \in \mathcal{C}_\ell(v_*; v_1, v_2)$ (resp. $\mathcal{C}_\ell^{\mathrm{fp}}(v_*; v_1, v_2)$) for even $\ell \ge 10$, and applying (3.2) (resp. (3.3)) yields $\sum_{(V, \eta) \in \mathfrak{A} :\, v_* \in V(\eta),\, |V| \le N} W_\rho(V, \eta) \le C_{\mathrm{root}}$ (resp. $C_{\mathrm{root}}^{\mathrm{fp}}$). Letting $N \to \infty$ gives (3.7) and (3.9). $\square$

*Proof of Theorem 2.*
First we verify the exact enumeration of the histograms $h_{\ell, e}^I, h_{\ell, e}^L$ ($10 \le \ell \le 28$) and $h_{\ell, e}^{\mathrm{fp}}$ ($10 \le \ell \le 38$) in `verify.py` (Section 3; listed in full in Appendix A). Every cycle $L \in \mathcal{L}_\ell^I$ of even length $\ell = 2k + 2$ avoids $u_0$, so its two neighbors of $v_0$ are $v_1$ and $v_2$; orienting $L$ as $(x_0 = v_0, x_1 = v_1, \dots, x_{k+1} = w, \dots, x_{2k+1} = v_2)$ places $\mathcal{L}_\ell^I$ in bijection with pairs of $k$-step self-avoiding walks $(x_1, \dots, x_{k+1})$ (from $v_1$ to $w$, avoiding $\{v_0, u_0, v_2\}$) and $(x_{2k+1}, \dots, x_{k+1})$ (from $v_2$ to $w$, avoiding $\{v_0, u_0, v_1\}$) whose vertex sets intersect strictly in $\{w\}$. The script stores walks as lists (preserving multiplicity if two distinct walks share a vertex set) inside the graph ball of radius $25$ around $v_0$ (for $\ell \le 38$, every vertex of $L$ has distance at most $19$ from $v_0$, every $w \in N_{\mathbb{H}}(L)$ at most $20$, every vertex of $V(z_w)$ at most $23$, and every vertex of $N_{\mathbb{H}}(V(z_w))$ at most $24$, so no clipping occurs). For $\mathcal{L}_\ell^{\mathrm{fp}}$, the walk search additionally forbids $\{u_1, u_2\}$ and prunes a partial walk $(v_0, y_1, \dots, y_d)$ (starting at $y_1 \in \{v_1, v_2\}$, with $y_{\mathrm{other}}$ the other) whenever some vertex $x \notin \{v_0, y_1, \dots, y_d, y_{\mathrm{other}}\}$ is not adjacent to $y_d$ and has at least two neighbors in $\{v_0, y_1, \dots, y_d\}$. This pruning is exact: both neighbors of $x$ lie in $\{v_0, y_1, \dots, y_{d-1}\}$, every vertex of which already has both of its $L$-edges chosen (inside $\{v_0, y_1, \dots, y_d, y_{\mathrm{other}}\}$), so neither edge to $x$ belongs to $E(L)$; hence $x$ cannot have degree $2$ in $L$ (as $\deg_{\mathbb{H}}(x) = 3$), forcing $x \in N_{\mathbb{H}}(L)$ with $|N_{\mathbb{H}}(x) \cap V(L)| \ge 2$, which excludes $L$ from $\mathcal{L}_\ell^{\mathrm{fp}}$. (As an internal check, the pruned and unpruned FP histograms match identically for all $\ell = 10, 12, \dots, 28$.)

Next, in `verify.py` (Section 4), for each row $(x_0, n_0, \rho, G_I, G_L, r_*)$ of Table 2a (resp. Table 2b), a rational $s > 0$ with $s^6 \le n_0$ (so $s \le n_0^{1/6}$) is computed, and (3.6) (resp. (3.8)) together with all side inequalities ($2 w_{\mathrm{iso}}(1 + G_I) \le 1$, the quartic inequality for $r_*$, and $(\rho r_* / s)^2 < 1$) are verified in exact rational arithmetic with $n_0^{1/6}$ replaced by $s$ (which only increases $w_{\mathrm{iso}} = \rho/(n_0^{1/6} x_0)$, $w_\rho(\ell) = \rho^\ell / (n_0^{1/6})^{\ell - 6}$ for $\ell \ge 10$, $P$, and the tail ratio). For any $n \ge n_0$ and $x \in [x_0, \infty]$ (resp. $n \ge 160$ and $x = \infty$), $w_{\mathrm{iso}}(n, x) \le w_{\mathrm{iso}}(n_0, x_0)$ and $w_\rho(\ell; n) \le w_\rho(\ell; n_0)$ for all $\ell \ge 10$ (since $\ell/6 - 1 \ge 2/3 > 0$), and $\mathrm{RHS}_I, \mathrm{RHS}_L, C_{\mathrm{root}}$ (resp. $\mathrm{RHS}_{\mathrm{fp}}, C_{\mathrm{root}}^{\mathrm{fp}}$) are non-decreasing in these weights. Hence Lemma 3.5 holds with the same $\rho$ and with $C_{\mathrm{root}}$ evaluated at $n_0$.

Now let $D = \operatorname{Int}\gamma$ ($\gamma \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{c}}$) be a DCPSS domain of type $\mathsf{c}$, let $u \in V(D)$, and let $k \ge 10$. Suppose $\omega \in \Omega(D)$ (with $\omega \in \Omega_{\max}(D)$ if $x = \infty$) contains a cycle $L$ of length $\ell \ge k$ surrounding $u$. By Lemma 1.1(2), $r_t \in V(L)$ for some integer $t$ with $0 \le t \le \ell/2$ (so $\ell \ge 2t$). Because $L$ is non-trivial ($\ell \ge 10$) and cycles of $\omega$ are vertex-disjoint, $V(L) \subset \operatorname{Int}^V\gamma$ is non-empty, connected, and disjoint from all trivial loops of $\omega$. Since $\gamma$ is vacant in $\omega$, by [DCPSS, Lemma 3.3], there exist $\mathsf{c}' \in \{0,1,2\}$ and a circuit $\sigma \subset \mathbb{T} \setminus \mathbb{T}^{\mathsf{c}'}$ with $\operatorname{Int}\sigma \subset D$ such that $\sigma$ is vacant in $\omega$ and $V(L) \cup \partial \operatorname{Int}^V\sigma \subset V(\omega, \sigma)$. Put $V := V(\omega, \sigma)$ and $\eta := \omega \cap E(V)$. Then $(V, \eta)$ is admissible (and FP-admissible if $x = \infty$), $\sigma(V) = \sigma$ by Lemma 3.1(1), $\omega \in \mathcal{A}_D(V, \eta)$, $L \in \eta$ (so $r_t \in V(\eta)$), and $|V| \ge |V(L)| = \ell \ge \max\{k, 2t\}$.

By the union bound, Lemma 3.1(2), and Lemma 3.5 (writing $C_*$ for $C_{\mathrm{root}}(n_0)$ or $C_{\mathrm{root}}^{\mathrm{fp}}(160)$, and $\mathfrak{A}$ for admissible or FP-admissible pairs),
$$
\begin{aligned}
\mathbb{P}_{D,n,x}(\mathcal{S}_k(u))
&\le \sum_{t=0}^{\infty} \sum_{\substack{(V, \eta) \in \mathfrak{A} :\, r_t \in V(\eta) \\ |V| \ge \max\{k, 2t\},\, \operatorname{Int}\sigma(V) \subset D}} \mathbb{P}_{D,n,x}(\mathcal{A}_D(V, \eta)) \\
&\le \sum_{t=0}^{\infty} \rho^{-\max\{k, 2t\}} \sum_{\substack{(V, \eta) \in \mathfrak{A} \\ r_t \in V(\eta)}} W_\rho(V, \eta) \\
&\le C_* \left(\sum_{t=0}^{\lfloor k/2 \rfloor} \rho^{-k} + \sum_{t=\lfloor k/2 \rfloor + 1}^{\infty} \rho^{-2t}\right)
\le C_* \left(\frac{k}{2} + 1 + \frac{1}{1 - \rho^{-2}}\right) \rho^{-k},
\end{aligned}
$$
since $2(\lfloor k/2 \rfloor + 1) \ge k + 1 > k$. Set $c := \frac{1}{2}\log \rho > 0$ and
$$
C := \max\!\left\{e^{9c},\; C_* \sup_{k \ge 10} \left(\frac{k}{2} + 1 + \frac{1}{1 - \rho^{-2}}\right) \rho^{-k/2}\right\} < \infty.
$$
Then $\mathbb{P}_{D,n,x}(\mathcal{S}_k(u)) \le C e^{-ck}$ for all $k \ge 10$, and for $1 \le k \le 9$ we have $\mathbb{P}_{D,n,x}(\mathcal{S}_k(u)) \le 1 \le e^{9c} e^{-ck} \le C e^{-ck}$. This proves (1.5) and (1.6). $\square$

*Proof of Corollary 3.*
Every DCPSS domain $D$ of type $\mathsf{c}$ is cycle-filled (Section 1.1). For $x \in (0, 5/3]$, Theorem 1(a) at $(n_0, x_0) = (2724, 5/3)$ (with the certified $\rho_1 = 200001/200000$ at the end of its proof) gives $\mathbb{P}_{D,n,x}(\mathcal{S}_k(u)) \le K n \, e^{-c_1 k}$ with $c_1 = \frac{1}{2}\log(200001/200000)$. For $x \in [5/3, \infty]$, Theorem 2(a) (first row of Table 2a) gives $\mathbb{P}_{D,n,x}(\mathcal{S}_k(u)) \le C_2 e^{-c_2 k}$ with $c_2 = \frac{1}{2}\log(10001/10000) > c_1$. Setting $c := c_1$ and $C(n) := \max\{K n, C_2\}$ yields the claim for all $x \in (0, \infty]$. $\square$

---

## Appendix A. Complete exact SAP histograms

The tables below record the exact histograms produced by `verify.py` (Section 3) and reproduced verbatim in `check_output.txt`. Each entry `e:m` denotes $h_{\ell, e} = m$ (only non-zero counts are shown).

### A.1. Finite-$x$ histograms ($10 \le \ell \le 28$)

| $\ell$ | $|\mathcal{L}_\ell^I|$ | $h_{\ell, e}^I$ (`ac`) | $|\mathcal{L}_\ell^L|$ | $h_{\ell, e}^L$ (`lc`) |
| ---: | ---: | :--- | ---: | :--- |
| $10$ | $4$ | `{5:2, 6:2}` | $4$ | `{5:4}` |
| $12$ | $4$ | `{5:1, 6:3}` | $3$ | `{5:3}` |
| $14$ | $22$ | `{5:1, 6:12, 7:8, 8:1}` | $20$ | `{5:5, 6:11, 7:4}` |
| $16$ | $44$ | `{6:4, 7:28, 8:12}` | $34$ | `{5:1, 6:12, 7:21}` |
| $18$ | $160$ | `{6:9, 7:66, 8:76, 9:9}` | $133$ | `{6:29, 7:79, 8:25}` |
| $20$ | $408$ | `{7:45, 8:217, 9:138, 10:8}` | $315$ | `{6:5, 7:125, 8:161, 9:24}` |
| $22$ | $1344$ | `{6:4, 7:67, 8:456, 9:614, 10:197, 11:6}` | $1062$ | `{6:16, 7:193, 8:546, 9:276, 10:31}` |
| $24$ | $3776$ | `{7:38, 8:506, 9:1503, 10:1397, 11:327, 12:5}` | $2894$ | `{6:3, 7:168, 8:891, 9:1252, 10:560, 11:20}` |
| $26$ | $12100$ | `{7:48, 8:760, 9:3169, 10:4822, 11:2636, 12:601, 13:60, 14:4}` | $9334$ | `{6:4, 7:216, 8:1621, 9:3536, 10:2930, 11:926, 12:95, 13:6}` |
| $28$ | $35768$ | `{7:24, 8:658, 9:4955, 10:11744, 11:11068, 12:5600, 13:1480, 14:212, 15:27}` | $27212$ | `{6:2, 7:143, 8:1997, 9:7200, 10:9292, 11:6185, 12:2115, 13:238, 14:40}` |

### A.2. Fully packed histograms ($10 \le \ell \le 38$)

| $\ell$ | $|\mathcal{L}_\ell^{\mathrm{fp}}|$ | $h_{\ell, e}^{\mathrm{fp}}$ (`fc`) |
| ---: | ---: | :--- |
| $10$ | $4$ | `{3:2, 4:2}` |
| $12$ | $0$ | `{}` |
| $14$ | $15$ | `{3:2, 4:9, 5:4}` |
| $16$ | $0$ | `{}` |
| $18$ | $49$ | `{0:1, 1:2, 3:10, 4:20, 5:8, 6:4, 8:4}` |
| $20$ | $0$ | `{}` |
| $22$ | $176$ | `{0:11, 2:4, 3:26, 4:76, 5:31, 6:18, 7:10}` |
| $24$ | $8$ | `{0:8}` |
| $26$ | $654$ | `{0:28, 1:24, 2:16, 3:123, 4:204, 5:80, 6:78, 7:54, 8:41, 9:6}` |
| $28$ | $136$ | `{0:32, 1:52, 2:8, 3:44}` |
| $30$ | $2600$ | `{0:156, 1:118, 2:269, 3:358, 4:573, 5:374, 6:350, 7:272, 8:83, 9:14, 10:16, 11:9, 12:8}` |
| $32$ | $1320$ | `{0:217, 1:339, 2:175, 3:225, 4:208, 5:68, 6:71, 7:17}` |
| $34$ | $11686$ | `{0:840, 1:719, 2:1107, 3:1601, 4:2160, 5:1850, 6:1637, 7:955, 8:347, 9:284, 10:120, 11:58, 12:8}` |
| $36$ | $10648$ | `{0:1511, 1:1667, 2:1691, 3:1969, 4:1605, 5:1157, 6:454, 7:356, 8:166, 9:42, 10:30}` |
| $38$ | $57775$ | `{0:4044, 1:4472, 2:6454, 3:8018, 4:10203, 5:7629, 6:7006, 7:4386, 8:2676, 9:1539, 10:881, 11:380, 12:38, 13:41, 14:8}` |

---

## References

- **[DCPSS]** Hugo Duminil-Copin, Ron Peled, Wojciech Samotij, and Yinon Spinka, *Exponential Decay of Loop Lengths in the Loop $O(n)$ Model with Large $n$*, Communications in Mathematical Physics **349**(3), 777–817 (2017), DOI: `10.1007/s00220-016-2815-4`, arXiv:1412.8326v3 (2016), https://arxiv.org/abs/1412.8326. (All theorem, lemma, definition, and fact numbers cited above refer to arXiv:1412.8326v3.)
- **[DS]** Hugo Duminil-Copin and Stanislav Smirnov, *The connective constant of the honeycomb lattice equals $\sqrt{2+\sqrt{2}}$*, Annals of Mathematics **175**(3), 1653–1665 (2012), DOI: `10.4007/annals.2012.175.3.14`, arXiv:1007.0575v2 (2011), https://arxiv.org/abs/1007.0575.
- **[GHZ]** Alexander Glazman, Matan Harel, and Nathan Zelesko, *Planar percolation and the loop $O(n)$ model*, arXiv:2508.20917v3 (2026), https://arxiv.org/abs/2508.20917.
- **[GM]** Alexander Glazman and Ioan Manolescu, *Exponential Decay in the Loop $O(n)$ Model on the Hexagonal Lattice for $n > 1$ and $x < \frac{1}{\sqrt{3}} + \varepsilon(n)$*, in *In and Out of Equilibrium 3: Celebrating Vladas Sidoravicius*, Progress in Probability, pp. 455–470 (2021; online 2020), DOI: `10.1007/978-3-030-60754-8_21`, arXiv:1810.11302v2 (2019), https://arxiv.org/abs/1810.11302.
- **[PS]** Ron Peled and Yinon Spinka, *Lectures on the Spin and Loop $O(n)$ Models*, in *Sojourns in Probability Theory and Statistical Physics - I*, Springer Proceedings in Mathematics & Statistics, pp. 246–320 (2019), DOI: `10.1007/978-981-15-0294-1_10`, arXiv:1708.00058v3 (2019), https://arxiv.org/abs/1708.00058.
- **[Tag]** Lorenzo Taggi, *Shifted critical threshold in the loop $O(n)$ model at arbitrarily small $n$*, Electronic Communications in Probability **23**, 1–9 (2018), DOI: `10.1214/18-ecp189`, arXiv:1806.09360v4 (2018), https://arxiv.org/abs/1806.09360.
