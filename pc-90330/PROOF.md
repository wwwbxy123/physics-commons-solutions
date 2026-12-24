# A Negative Answer to PC-90330: Unrestricted Quantum Collision Finding with $T^2 S = O(N \log \log N)$

## Abstract

We answer PC-90330 (proposal issue #3038) in the negative. Removing the label-symmetry restriction does **not** preserve the $T^2 S = \Omega(N \log N)$ quantum query–space tradeoff proved for label-symmetric algorithms by Magniez and Zur [1, Theorem 4.19] and reproved by Ding and Zhandry [2, Theorem 4.2].

For a uniformly random function $f : [N] \to [N]$ accessed only through the standard coherent value oracle $\mathcal{O}_f |x\rangle_{\mathcal{X}} |y\rangle_{\mathcal{Y}} = |x\rangle_{\mathcal{X}} |(y + f(x)) \bmod N\rangle_{\mathcal{Y}}$, we construct an explicit, purely unitary, label-asymmetric quantum query algorithm (with no intermediate measurements, no resets, no discarded ancillas, no internal classical randomness, and no inverse or controlled oracle calls) that outputs a triple $(x_1, x_2, v) \in [N]^3$ satisfying $x_1 < x_2$ and $f(x_1) = f(x_2) = v$ with probability strictly greater than $3/4$ (hence at least $2/3$). Instead of storing $r$ full $\lceil \log_2 N \rceil$-bit output labels as in the Brassard–Høyer–Tapp (BHT) algorithm [4], it queries the prefix $\{1, \dots, r-1\}$ (with $r = 2^b$) and records in a table of $r$ buckets, indexed by the $b$-bit residue $f(x) \bmod r$, the first $b$-bit input index landing in each bucket (leaving $0$ in empty buckets). This takes only $r b = r \log_2 r$ qubits instead of $\Theta(r \log N)$. During Grover search over a disjoint power-of-two block $D \subseteq [N]$, each candidate $y \in D$ is tested by querying $f(y)$, looking up the single candidate index $x = A[f(y) \bmod r]$, querying $f(x)$ to check $f(y) = f(x)$, and uncomputing, at a cost of $4$ calls to $\mathcal{O}_f$ per iteration.

Consequently, with $n = \lceil \log_2 N \rceil$:
- For every $N \ge 2^{128}$, taking $b = \lceil \log_2 n \rceil$ achieves $T^2 S < 23\, N \log_2 \log_2 N$ (with $\limsup_{N \to \infty} T^2 S / (N \log_2 \log_2 N) \le 16$), hence $T^2 S = o(N \log N)$. For every $N \ge 2^{32768}$, it achieves $T^2 S < \frac{N \log_2 N}{108}$, strictly below the explicit label-symmetric lower bound of [1, Theorem 4.19].
- For every $N \ge 2^{1024}$ and every integer space budget $4n \le S_{\max} \le \frac{1}{3} N^{1/3} \log_2 N$, it achieves $S \le S_{\max}$ and $T < 17 \sqrt{N \log_2 S_{\max} / S_{\max}}$, hence $T^2 S < 288\, N \log_2 S_{\max}$ (which is $o(N \log N)$ whenever $S_{\max} = N^{o(1)}$). At $S_{\max} = 4n$, it achieves $S \le 4\lceil \log_2 N \rceil$ and $T < 6\sqrt{N \log_2 \log_2 N / \log_2 N} = o(\sqrt{N})$.
- Every non-oracle step compiles exactly over $\{H, X, Z, \mathrm{CNOT}, \mathrm{Toffoli}\}$ (and hence over $\{H, X, Z, T_{\pi/8}, T_{\pi/8}^\dagger, \mathrm{CNOT}\}$, where $T_{\pi/8} = \mathrm{diag}(1, e^{i\pi/4})$, with no further ancillas) using $2n + 3$ clean ancilla qubits (total $S_{\mathrm{gate}} = 5n + r b + 3$ qubits, giving $T^2 S_{\mathrm{gate}} < 28\, N \log_2 \log_2 N$ for all $N \ge 2^{128}$ and $T^2 S_{\mathrm{gate}} < \frac{N \log_2 N}{108}$ for all $N \ge 2^{65536}$), and a uniform classical controller adds only $O(n)$ classical bits, preserving $T^2 S_{\mathrm{tot}} = O(N \log \log N)$.

The proof is purely analytic and self-contained; it uses no external research theorems (except when comparing against [1, Theorem 4.19] in Corollary 1.2 and Proposition 1.5(1)) and no computer-assisted step. The accompanying script `verify.py` independently certifies every numerical inequality and tests the exact circuit and gate decompositions.

**Scope and what remains open.** This result settles the exact $T^2 S = \Omega(N \log N)$ question in the negative (by a factor of $\Theta(\log N / \log \log N)$ in the query–space product, and $\Theta(\sqrt{\log N / \log \log N})$ in queries at $S = \Theta(\log N)$) and separates unrestricted from label-symmetric quantum collision finding. It does **not** refute the coarser conjectures $T^2 S = \Omega(N)$ or $T^2 S = \Omega(N \log S)$ (nor $T^2 S = \widetilde{\Omega}(N)$), and it does not improve the asymptotic order of $T^2 S$ in the polynomial-space regime $S = N^{\Omega(1)}$, where $\log S = \Theta(\log N)$. Likewise, $T$ counts oracle queries as defined in PC-90330; without quantum random-access memory, our elementary-gate count per Grover iteration is $O(n + r b)$.

---

## 1. Model, Notation, and Main Results

Following [1, Section 2.1], for each integer $N \ge 1$ we write $[N] := \{0, 1, \dots, N-1\}$ and $n := \lceil \log_2 N \rceil$. (For the alternative convention $[N] = \{1, \dots, N\}$ with modular addition valued in $\{1, \dots, N\}$, see Remark 1.6 below.) For any integer $u$ and integer $m \ge 1$, $u \bmod m$ denotes the unique residue in $\{0, 1, \dots, m-1\}$ congruent to $u$ modulo $m$. For $a, c \in \{0, \dots, 2^m - 1\}$, $a \oplus c$ denotes bitwise exclusive OR of their $m$-bit binary expansions, and $a_j \in \{0, 1\}$ denotes the coefficient of $2^j$ in $a = \sum_{j=0}^{m-1} a_j 2^j$.

A function $f : [N] \to [N]$ is drawn uniformly at random from $[N]^N$, so $f(0), \dots, f(N-1)$ are independent and uniformly distributed on $[N]$. The oracle $\mathcal{O}_f$ is a unitary acting on the query index register $\mathcal{X}$ and target register $\mathcal{Y}$ by
$$\mathcal{O}_f |x\rangle_{\mathcal{X}} |y\rangle_{\mathcal{Y}} = |x\rangle_{\mathcal{X}} |(y + f(x)) \bmod N\rangle_{\mathcal{Y}} \qquad (x, y \in [N]). \tag{1.1}$$
We treat both standard register realizations simultaneously:
1. *Qudit realization* ([1, Definitions 2.5–2.6 and Section 2.4]): $\mathcal{X} = \mathcal{Y} = \mathbb{C}[N]$, with total algorithm Hilbert space $\mathcal{H}$ satisfying $\dim(\mathcal{H}) \le 2^S$.
2. *Qubit realization*: $\mathcal{X} = \mathcal{Y} = (\mathbb{C}^2)^{\otimes n}$, with $[N]$ embedded as the computational basis states $\{|0\rangle, \dots, |N-1\rangle\}$ and $\mathcal{O}_f$ extended to any unitary on $(\mathbb{C}^2)^{\otimes 2n}$ satisfying (1.1) on $[N] \times [N]$; the total algorithm Hilbert space is $(\mathbb{C}^2)^{\otimes S}$.

A *purely unitary $T$-query, $S$-qubit quantum query algorithm* $\mathcal{A}$ consists of $f$-independent unitaries $U_0, U_1, \dots, U_T$ on $\mathcal{H}$ (with $\dim(\mathcal{H}) \le 2^S$), producing on input $f$ the final state
$$|\psi_T^f\rangle := U_T \mathcal{O}_f U_{T-1} \mathcal{O}_f \cdots \mathcal{O}_f U_0 |0\rangle \tag{1.2}$$
(where $\mathcal{O}_f$ acts as the identity on all registers other than $\mathcal{X}, \mathcal{Y}$), followed by a single computational-basis measurement of designated output registers. Because $\mathcal{A}$ performs no intermediate measurements, no resets, and retains no classical measurement records or external lookup tables, its total retained workspace at every step is at most $S$ qubits. Throughout, we write
$$\alpha := 1 - e^{-1}. \tag{1.3}$$

**Theorem 1.1 (Bucketed collision-finding algorithm).** *Let $b \ge 7$ be an integer, set $r := 2^b \ge 128$, and let $N$ be any integer with $N \ge 256 r$. Put $n := \lceil \log_2 N \rceil$ and $t := \lfloor \sqrt{N/r} \rfloor$. There is an explicit purely unitary quantum query algorithm $\mathcal{A}_{N, b}$ (valid in both the qudit and qubit realizations, and never leaving $\mathbb{C}[N] \otimes \mathbb{C}[N]$ on $\mathcal{X} \otimes \mathcal{Y}$) that:*
1. *makes exactly $T = 2r + 4t - 1 \le 2r + 4\sqrt{N/r}$ queries to $\mathcal{O}_f$;*
2. *uses at most $S = 3n + r b$ qubits of total workspace (in the qubit realization, literally $(\mathbb{C}^2)^{\otimes (3n + rb)}$; in the qudit realization, $\dim(\mathcal{H}) = N^3 2^{rb} \le 2^{3n + rb}$);*
3. *outputs, upon a single final computational-basis measurement, a triple $(x_1, x_2, v) \in [N]^3$ satisfying $x_1 < x_2$ and $f(x_1) = f(x_2) = v$ with probability strictly greater than $3/4$ (and hence at least $2/3$) over uniformly random $f \in [N]^N$ and the final measurement.*

*Discarding $v$ from the output yields a pair $(x_1, x_2) \in [N]^2$ with $x_1 \neq x_2$ and $f(x_1) = f(x_2)$ with the same probability, query count, and workspace.*

**Corollary 1.2 (Negative answer to PC-90330 and explicit separation).** *There is an explicit family of purely unitary quantum query algorithms $(\mathcal{A}_N)_{N \ge 3}$ such that for every integer $N \ge 3$, $\mathcal{A}_N$ outputs a triple $(x_1, x_2, v) \in [N]^3$ with $x_1 < x_2$ and $f(x_1) = f(x_2) = v$ with probability strictly greater than $3/4$ (hence at least $2/3$) over uniformly random $f \in [N]^N$ and the final measurement, and its query count $T_N$ and total workspace $S_N$ satisfy:*
1. *For every integer $N \ge 2^{128}$ (where $\mathcal{A}_N := \mathcal{A}_{N, \lceil \log_2 n \rceil}$ with $n = \lceil \log_2 N \rceil$),*
   $$T_N^2 S_N < 16(1 + 2^{-50})\, N \Bigl(\log_2 \log_2 N + \frac{151}{50}\Bigr) < 23\, N \log_2 \log_2 N. \tag{1.4}$$
2. *As $N \to \infty$,*
   $$\limsup_{N \to \infty} \frac{T_N^2 S_N}{N \log_2 \log_2 N} \le 16, \qquad \text{and hence} \qquad \lim_{N \to \infty} \frac{T_N^2 S_N}{N \log_2 N} = 0, \tag{1.5}$$
   *so $T_N^2 S_N = O(N \log \log N) = o(N \log N)$.*
3. *For every integer $N \ge 2^{32768}$,*
   $$T_N^2 S_N < \frac{N \log_2 N}{108}, \tag{1.6}$$
   *strictly violating the explicit lower bound $T^2 S \ge N \log_2 N / 108$ proved for label-symmetric quantum algorithms in [1, Theorem 4.19].*

**Corollary 1.3 (Tradeoff curve $T^2 S = O(N \log S)$ and logarithmic-space regime).** *Let $N \ge 2^{1024}$ be an integer and put $n := \lceil \log_2 N \rceil$.*
1. *For every integer $S_{\max}$ with $4n \le S_{\max} \le \frac{1}{3} N^{1/3} \log_2 N$, letting $b \ge 1$ be the largest integer satisfying $b \cdot 2^b \le S_{\max} - 3n$, the algorithm $\mathcal{A}_{N, b}$ applies (so succeeds with probability $> 3/4$) and satisfies*
   $$S \le S_{\max}, \qquad T < 17 \sqrt{\frac{N \log_2 S_{\max}}{S_{\max}}}, \qquad T^2 S \le T^2 S_{\max} < 288\, N \log_2 S_{\max}. \tag{1.7}$$
   *In particular, for any sequence $S_{\max}(N)$ with $4\lceil \log_2 N \rceil \le S_{\max}(N) \le \frac{1}{3} N^{1/3} \log_2 N$ and $\log_2 S_{\max}(N) = o(\log_2 N)$ (i.e., $S_{\max}(N) = N^{o(1)}$), one obtains $T^2 S = o(N \log N)$.*
2. *At $S_{\max} = 4n$, the algorithm $\mathcal{A}_{N, b}$ satisfies*
   $$S \le 4\lceil \log_2 N \rceil \qquad \text{and} \qquad T < 6 \sqrt{\frac{N \log_2 \log_2 N}{\log_2 N}} = o(\sqrt{N}). \tag{1.8}$$

**Proposition 1.4 (Exact elementary-gate compilation and uniform control).** *Let $b \ge 1$, $r = 2^b$, and $N \ge 4r$, with $n = \lceil \log_2 N \rceil$ and any integer $t \ge 0$.*
1. *In the qubit realization, adjoining a register $\mathcal{E}$ of $2n + 3$ clean ancilla qubits (initialized to $|0^{2n+3}\rangle$ and returned to $|0^{2n+3}\rangle$ at the end of Phase 1, after every Grover iteration, and before the final measurement), the algorithm $\mathcal{A}_{N, b}$ with $t$ Grover iterations is realized identically on input $|0\rangle$ (with zero approximation error, the exact same $T = 2r + 4t - 1$ calls to $\mathcal{O}_f$, and $\mathcal{X} \otimes \mathcal{Y}$ supported strictly in $[N] \times [N]$ at every oracle call) as a circuit over $\{H, X, Z, \mathrm{CNOT}, \mathrm{Toffoli}\}$ on*
   $$S_{\mathrm{gate}} = 5n + r b + 3 \tag{1.9}$$
   *qubits, using at most $(r - 1)(204n + 14rb + 40) + t(428n + 18rb + 84) + n + 9rb$ elementary gates. Replacing each $\mathrm{Toffoli}$ gate by the exact $15$-gate identity over $\{H, T_{\pi/8}, T_{\pi/8}^\dagger, \mathrm{CNOT}\}$ (where $T_{\pi/8} = \mathrm{diag}(1, e^{i\pi/4})$) gives an exact one- and two-qubit gate circuit on the same $S_{\mathrm{gate}}$ qubits with at most $15$ times as many gates. For $N \ge 2^{128}$ and $b = \lceil \log_2 n \rceil$ (with $t = \lfloor \sqrt{N/r} \rfloor$), one has $T_N^2 S_{\mathrm{gate}} < 28\, N \log_2 \log_2 N$, and for $N \ge 2^{65536}$, $T_N^2 S_{\mathrm{gate}} < \frac{N \log_2 N}{108}$.*
2. *For $N \ge 2^{15}$ and $1 \le b \le n - 2$ with $t = \lfloor \sqrt{N/r} \rfloor$, a uniform deterministic classical controller that computes $t$ from $(N, b)$ and emits the gate sequence of part 1 step by step uses at most $9n + 5$ bits of working integer registers (plus $3n$ bits if the final measured triple is copied into a separate classical output buffer rather than replacing the measured registers) and $O(1)$ bits of finite-state control. Thus, even counting all quantum ancillas, classical control registers, and a separate output buffer, $S_{\mathrm{tot}} = r b + O(n)$; for $b = \lceil \log_2 n \rceil$ one still has $\limsup_{N \to \infty} T_N^2 S_{\mathrm{tot}} / (N \log_2 \log_2 N) \le 16$ and $T_N^2 S_{\mathrm{tot}} = o(N \log N)$, and for $b$ as in Corollary 1.3(2) one still has $S_{\mathrm{tot}} = O(\log N)$ and $T = O(\sqrt{N \log \log N / \log N})$.*

**Proposition 1.5 (Failure of label symmetry and lookup-table optimality).**
1. *For every $b \ge 1$ and $N \ge 4r$ ($r = 2^b$), $\mathcal{A}_{N, b}$ is not $\mathfrak{S}_N$-symmetric (label-symmetric) in the sense of [1, Definition 4.1]: at checkpoint $2$ (after the first two oracle queries), the reduced input state $\rho_{\mathcal{I}}^2$ satisfies $V_\sigma \rho_{\mathcal{I}}^2 V_\sigma^\dagger \neq \rho_{\mathcal{I}}^2$ for the transposition $\sigma = (0\ 1) \in \mathfrak{S}_N$. Moreover, by Corollary 1.2 and [1, Theorem 4.19], any procedure converting every purely unitary $(T, S)$ algorithm outputting a collision triple $(x_1, x_2, v)$ with $x_1 < x_2$ and $f(x_1) = f(x_2) = v$ (with probability $\ge 2/3$) into a label-symmetric $(T', S')$ algorithm for the same task (with probability $\ge 2/3$) must satisfy $\frac{(T')^2 S'}{T^2 S} = \Omega\!\bigl(\frac{\log N}{\log \log N}\bigr)$ on the family $(\mathcal{A}_N)$.*
2. *For all integers $N \ge 1$, $S \ge 0$, $d \ge 1$, and $r \ge 1$, and any fixed family $\mathcal{G}$ of at most $2^S$ tuples $g = (g_1, \dots, g_d)$ of functions $g_j : [N] \to [N]$,*
   $$\Pr_{f \sim \mathrm{Unif}([N]^N)}\!\Bigl(\exists\, g \in \mathcal{G} : \bigl|\{v \in [N] : \exists\, j \in \{1, \dots, d\},\ f(g_j(v)) = v\}\bigr| \ge r\Bigr) \le \frac{2^S d^r}{r!}. \tag{1.10}$$
   *In particular, for $d = 1$ (single-candidate lookup tables of $S$ bits, even chosen with unbounded preprocessing access to $f$), the probability is at most $1/4$ whenever $r \log_2(r/e) \ge S + 2$; for every $S \ge 256$, this holds whenever $r \ge 4S / \log_2 S$.*

**Remark 1.6 (One-based indexing and small-space classical-table variant).** If $[N]$ is instead taken to be $\{1, \dots, N\}$ with $(y + f(x)) \bmod N$ denoting the unique representative in $\{1, \dots, N\}$ congruent to $y + f(x)$ modulo $N$, define the bijection $\iota : \{0, \dots, N-1\} \to \{1, \dots, N\}$ by $\iota(0) = N$ and $\iota(u) = u$ for $1 \le u \le N-1$. Since $\iota(u) \equiv u \pmod N$ for all $u$, conjugating $\mathcal{O}_f$ by the zero-query basis relabeling $|u\rangle \mapsto |\iota(u)\rangle$ on $\mathcal{X}$ and $\mathcal{Y}$ yields the exact oracle (1.1) for $\tilde{f} := \iota^{-1} \circ f \circ \iota : \{0, \dots, N-1\} \to \{0, \dots, N-1\}$, which is again uniformly distributed. Applying $\iota$ to the output $(x_1, x_2, v)$ preserves $\iota(x_1) \neq \iota(x_2)$ and $f(\iota(x_1)) = f(\iota(x_2)) = \iota(v)$ (and swapping the two indices when $x_1 = 0$ also restores $\iota(x_2) < \iota(x_1) = N$), with no change to $T$ or $S$. (In the qubit realization where $\{1, \dots, N\}$ is encoded in $\lceil \log_2(N+1) \rceil \le n + 1$ bits, at most $3$ extra qubits are used, leaving all asymptotic bounds unchanged.) Separately, if intermediate measurements and resets are allowed, one may keep $\mathcal{A}$ in $r b$ classical bits by measuring $\mathcal{Y}$ after each of the $r - 1$ queries in Phase 1 and resetting $\mathcal{Y}$, saving $r - 1$ queries and using only $O(n)$ quantum qubits plus $r b$ classical bits; we prove the strictly stronger purely unitary version so that no ambiguity about intermediate measurements or discarded ancillas arises.

---

## 2. Construction of the Algorithm $\mathcal{A}_{N, b}$

Fix integers $b \ge 1$, $r := 2^b$, $N \ge 4r$, and $t \ge 0$. Set $n := \lceil \log_2 N \rceil$, $k := \lfloor \log_2 N \rfloor - 1$, and $M := 2^k$. Since $2^{k+1} \le N < 2^{k+2}$, we have
$$\frac{N}{4} < M \le \frac{N}{2}, \qquad 2^k = M > \frac{N}{4} \ge r = 2^b, \tag{2.1}$$
so $1 \le b \le k - 1 \le n - 2$ (as $k + 1 = \lfloor \log_2 N \rfloor \le \lceil \log_2 N \rceil = n$). Define the search block
$$D := \{M, M + 1, \dots, 2M - 1\} \subseteq [N]. \tag{2.2}$$
Then $|D| = M$, and for every $x \in \{0, \dots, r-1\}$ and every $y \in D$, we have $0 \le x < r < M \le y \le 2M - 1 < N$; in particular, $\{0, \dots, r-1\} \cap D = \emptyset$ and $x < y$.

**Registers.** The algorithm operates on four registers:
- $\mathcal{X}$ (query index), $\mathcal{Y}$ (query target), and $\mathcal{W}$ (auxiliary index), each equal to $\mathbb{C}[N]$ in the qudit realization and $(\mathbb{C}^2)^{\otimes n}$ in the qubit realization;
- $\mathcal{A} = \bigotimes_{z=0}^{r-1} \mathcal{A}_z$ (bucket table), where each $\mathcal{A}_z = (\mathbb{C}^2)^{\otimes b}$ has computational basis $\{|a\rangle : a \in \{0, \dots, r-1\}\}$. We write $|A\rangle_{\mathcal{A}} := \bigotimes_{z=0}^{r-1} |A[z]\rangle_{\mathcal{A}_z}$ for a tuple $A = (A[0], \dots, A[r-1]) \in \{0, \dots, r-1\}^r$.

The total Hilbert space $\mathcal{H} = \mathcal{X} \otimes \mathcal{Y} \otimes \mathcal{W} \otimes \mathcal{A}$ has dimension $N^3 2^{rb} \le 2^{3n + rb}$ in the qudit realization and $2^{3n + rb}$ in the qubit realization, so $S = 3n + r b$. Every non-oracle unitary defined below in this section is specified on $\mathbb{C}[N]$ (and $\mathcal{A}$) and extended by the identity on any basis state containing an index in $\{N, \dots, 2^n - 1\}$ in the qubit realization; thus it is unitary in both realizations and preserves the subspace $\mathcal{H}_{\mathrm{in}} := \mathbb{C}[N]^{\otimes 3} \otimes \mathcal{A}$.

**Lemma 2.1 (Inverse oracle from one call to $\mathcal{O}_f$).** *Define $R_N$ on $\mathcal{Y}$ by $R_N |0\rangle = |0\rangle$, $R_N |y\rangle = |N - y\rangle$ for $1 \le y \le N - 1$, and (in the qubit realization) $R_N |y\rangle = |y\rangle$ for $N \le y < 2^n$. Then $R_N$ is a unitary involution, and $\widetilde{\mathcal{O}}_f := (I_{\mathcal{X}} \otimes R_N)\, \mathcal{O}_f\, (I_{\mathcal{X}} \otimes R_N)$ uses exactly one call to $\mathcal{O}_f$ and satisfies*
$$\widetilde{\mathcal{O}}_f |x\rangle_{\mathcal{X}} |y\rangle_{\mathcal{Y}} = |x\rangle_{\mathcal{X}} |(y - f(x)) \bmod N\rangle_{\mathcal{Y}} \qquad \text{for all } x, y \in [N]. \tag{2.3}$$

*Proof.* For $1 \le y \le N - 1$ we have $1 \le N - y \le N - 1$ and $N - (N - y) = y$, while $0$ and all $y \ge N$ are fixed. Hence $R_N$ permutes the computational basis with $R_N^2 = I$, so it is a unitary involution. Moreover, $R_N |u\rangle = |(-u) \bmod N\rangle$ for every $u \in [N]$. Given $x, y \in [N]$, set $u := (-y) \bmod N \in [N]$ and $w := (u + f(x)) \bmod N \in [N]$. Then $w \equiv -y + f(x) \pmod N$, so $(-w) \bmod N = (y - f(x)) \bmod N$. Applying $I_{\mathcal{X}} \otimes R_N$, then $\mathcal{O}_f$ via (1.1), then $I_{\mathcal{X}} \otimes R_N$ sends $|x\rangle |y\rangle \mapsto |x\rangle |u\rangle \mapsto |x\rangle |w\rangle \mapsto |x\rangle |(y - f(x)) \bmod N\rangle$, keeping the state in $\mathbb{C}[N] \otimes \mathbb{C}[N]$ throughout and invoking $\mathcal{O}_f$ once. $\square$

**Phase 1 (reversible bucket-table construction).** For each $x \in \{1, \dots, r-1\}$:
- Let $P_x$ be the unitary involution on $\mathcal{X}$ swapping $|0\rangle \leftrightarrow |x\rangle$ and fixing all other basis states (valid since $x < r < N$).
- Let $\tau_x : \{0, \dots, r-1\} \to \{0, \dots, r-1\}$ be the transposition $\tau_x(0) = x$, $\tau_x(x) = 0$, and $\tau_x(a) = a$ for $a \notin \{0, x\}$.
- Let $C_x$ be the operator on $\mathcal{Y} \otimes \mathcal{A}$ sending $|y\rangle_{\mathcal{Y}} |A\rangle_{\mathcal{A}} \mapsto |y\rangle_{\mathcal{Y}} |A'\rangle_{\mathcal{A}}$, where $A'[y \bmod r] = \tau_x(A[y \bmod r])$ and $A'[z] = A[z]$ for all $z \neq y \bmod r$. Since $\tau_x^2 = \mathrm{id}$, $C_x$ is a unitary involution preserving $\mathbb{C}[N] \otimes \mathcal{A}$.

Starting from $|0\rangle_{\mathcal{X}} |0\rangle_{\mathcal{Y}} |0\rangle_{\mathcal{W}} |0^r\rangle_{\mathcal{A}}$ (where $0^r$ is the all-zero tuple), apply sequentially for $x = 1, 2, \dots, r - 1$ the block
$$B_x := P_x \, \widetilde{\mathcal{O}}_f \, C_x \, \mathcal{O}_f \, P_x \tag{2.4}$$
(each operator tensored with the identity on the remaining registers).

**Lemma 2.2 (Correctness of Phase 1 and exact target-set size).** *For every function $f : [N] \to [N]$, Phase 1 makes exactly $2(r - 1)$ calls to $\mathcal{O}_f$, keeps the state in $\mathcal{H}_{\mathrm{in}}$ at every step, and produces $|0\rangle_{\mathcal{X}} |0\rangle_{\mathcal{Y}} |0\rangle_{\mathcal{W}} |A\rangle_{\mathcal{A}}$, where for each $z \in \{0, \dots, r-1\}$,*
$$A[z] = \begin{cases} \min\{u \in \{1, \dots, r-1\} : f(u) \bmod r = z\} & \text{if this set is nonempty,} \\ 0 & \text{otherwise.} \end{cases} \tag{2.5}$$
*Furthermore, defining $V_A := \{v \in [N] : f(A[v \bmod r]) = v\}$, the set $V_A$ depends only on $(f(0), f(1), \dots, f(r-1))$, and*
$$|V_A| = \bigl|\{f(u) \bmod r : u \in \{0, 1, \dots, r-1\}\}\bigr|. \tag{2.6}$$

*Proof.* For each $s \in \{0, 1, \dots, r-1\}$, define $A^{(s)} \in \{0, \dots, s\}^r$ by $A^{(s)}[z] := \min\{u \in \{1, \dots, s\} : f(u) \bmod r = z\}$ if nonempty, and $0$ otherwise. We prove by induction on $s$ that after applying $B_s \cdots B_1$ the state is $|0\rangle |0\rangle |0\rangle |A^{(s)}\rangle$. For $s = 0$, $A^{(0)} = 0^r$, matching the initial state. Assume the claim for $s = x - 1$ with $x \in \{1, \dots, r-1\}$. Applying the five factors of $B_x$ in order gives:
$$\begin{aligned}
|0\rangle |0\rangle |0\rangle |A^{(x-1)}\rangle
&\xrightarrow{P_x} |x\rangle |0\rangle |0\rangle |A^{(x-1)}\rangle
\xrightarrow{\mathcal{O}_f} |x\rangle |f(x)\rangle |0\rangle |A^{(x-1)}\rangle \\
&\xrightarrow{C_x} |x\rangle |f(x)\rangle |0\rangle |A'\rangle
\xrightarrow{\widetilde{\mathcal{O}}_f} |x\rangle |0\rangle |0\rangle |A'\rangle
\xrightarrow{P_x} |0\rangle |0\rangle |0\rangle |A'\rangle,
\end{aligned}$$
where the fourth step uses Lemma 2.1 since $(f(x) - f(x)) \bmod N = 0$, and every intermediate state lies in $\mathcal{H}_{\mathrm{in}}$. Put $z_x := f(x) \bmod r$. For $z \neq z_x$, $A'[z] = A^{(x-1)}[z] = A^{(x)}[z]$. For $z = z_x$, by the induction hypothesis $A^{(x-1)}[z_x] \in \{0, 1, \dots, x-1\}$, so $A^{(x-1)}[z_x] \neq x$. If $A^{(x-1)}[z_x] = 0$, no $u \in \{1, \dots, x-1\}$ has $f(u) \bmod r = z_x$, and $A'[z_x] = \tau_x(0) = x = A^{(x)}[z_x]$. If $A^{(x-1)}[z_x] \in \{1, \dots, x-1\}$, then $\tau_x$ fixes it, so $A'[z_x] = A^{(x-1)}[z_x] = A^{(x)}[z_x]$. This closes the induction; setting $s = r - 1$ gives $A = A^{(r-1)}$ as in (2.5). Each $B_x$ makes $2$ calls to $\mathcal{O}_f$ (one directly and one inside $\widetilde{\mathcal{O}}_f$), giving $2(r - 1)$ calls in total.

Next, $A$ depends only on $(f(1), \dots, f(r-1))$ and takes values in $\{0, \dots, r-1\}$, so $f(A[z])$ and hence $V_A$ depend only on $(f(0), \dots, f(r-1))$. Partition $[N]$ into the $r$ residue classes $R_z := \{v \in [N] : v \bmod r = z\}$ for $z \in \{0, \dots, r-1\}$, and let $U := \{f(u) \bmod r : u \in \{0, \dots, r-1\}\}$. For each $z$, $V_A \cap R_z = \{v \in R_z : v = f(A[z])\}$ has size $1$ if $f(A[z]) \bmod r = z$ and $0$ otherwise. Consider three mutually exclusive cases:
- If $z \in \{f(u) \bmod r : 1 \le u \le r-1\}$, then by (2.5) we have $A[z] \in \{1, \dots, r-1\}$ and $f(A[z]) \bmod r = z$, so $|V_A \cap R_z| = 1$.
- If $z \notin \{f(u) \bmod r : 1 \le u \le r-1\}$ and $z = f(0) \bmod r$, then $A[z] = 0$ and $f(A[z]) \bmod r = f(0) \bmod r = z$, so $|V_A \cap R_z| = 1$.
- If $z \notin U$, then $A[z] = 0$ and $f(A[z]) \bmod r = f(0) \bmod r \neq z$, so $|V_A \cap R_z| = 0$.

Thus $|V_A \cap R_z| = \mathbf{1}\{z \in U\}$ for every $z \in \{0, \dots, r-1\}$. Summing over $z$ yields (2.6). $\square$

**Phase 2 (Grover search) and Phase 3 (readout).** Define the following $f$-independent unitaries:
- $L$ on $\mathcal{Y} \otimes \mathcal{W} \otimes \mathcal{A}$: for $0 \le w < r$, $L |y\rangle |w\rangle |A\rangle := |y\rangle |w \oplus A[y \bmod r]\rangle |A\rangle$; for $w \ge r$, $L |y\rangle |w\rangle |A\rangle := |y\rangle |w\rangle |A\rangle$. Since $r = 2^b < N$ and $A[y \bmod r] \in \{0, \dots, r-1\}$, the set $\{0, \dots, r-1\}$ is closed under $\oplus$, so $L$ is a unitary involution preserving $\mathbb{C}[N] \otimes \mathbb{C}[N] \otimes \mathcal{A}$.
- $\mathrm{SWAP}_{\mathcal{X}, \mathcal{W}}$: swaps $|x\rangle_{\mathcal{X}} |w\rangle_{\mathcal{W}} \leftrightarrow |w\rangle_{\mathcal{X}} |x\rangle_{\mathcal{W}}$.
- $Z_0$ on $\mathcal{Y}$: $Z_0 |0\rangle = -|0\rangle$ and $Z_0 |u\rangle = |u\rangle$ for all $u \neq 0$.
- The phase-oracle block on $\mathcal{H}$:
  $$O_P := \widetilde{\mathcal{O}}_f \, L \, \mathrm{SWAP}_{\mathcal{X}, \mathcal{W}} \, \mathcal{O}_f \, Z_0 \, \widetilde{\mathcal{O}}_f \, \mathrm{SWAP}_{\mathcal{X}, \mathcal{W}} \, L \, \mathcal{O}_f. \tag{2.7}$$
- State preparation $V_D$ on $\mathcal{X}$: on $\mathrm{span}\{|u\rangle : 0 \le u < 2M\} \cong (\mathbb{C}^2)^{\otimes (k+1)}$, apply $X$ to bit $k$ and the Hadamard gate $H$ to bits $0, \dots, k-1$; fix $|u\rangle$ for all $u \ge 2M$. Since $2M \le N$, $V_D$ is unitary and preserves $\mathbb{C}[N]$, and
  $$V_D |0\rangle_{\mathcal{X}} = |s\rangle := \frac{1}{\sqrt{M}} \sum_{y \in D} |y\rangle_{\mathcal{X}}. \tag{2.8}$$
- Diffusion operator $G_D := 2|s\rangle\langle s| - I_{\mathcal{X}}$ on $\mathcal{X}$ (a Hermitian unitary preserving $\mathrm{span}\{|y\rangle : y \in D\}$ and $\mathbb{C}[N]$).

After Phase 1, Phase 2 applies $(G_D O_P)^t V_D$, and Phase 3 applies $L \, \mathcal{O}_f$, then measures $(\mathcal{W}, \mathcal{X}, \mathcal{Y})$ in the computational basis and outputs $(x_1, x_2, v)$. Grouping consecutive $f$-independent unitaries between calls to $\mathcal{O}_f$ puts $\mathcal{A}_{N, b}$ in the exact form (1.2).

**Lemma 2.3 (Exact query count and conditional success probability).** *For every $f : [N] \to [N]$ and every integer $t \ge 0$, the algorithm $\mathcal{A}_{N, b}$ (with $t$ Grover iterations) makes exactly $T = 2r + 4t - 1$ calls to $\mathcal{O}_f$, keeps the state in $\mathcal{H}_{\mathrm{in}}$ at every step, and satisfies the following. Let $A$ and $V_A$ be as in Lemma 2.2, let $K := |\{y \in D : f(y) \in V_A\}|$, and put $\theta := \arcsin\sqrt{K/M} \in [0, \pi/2]$. Then the probability (given $f$) that the measured output $(x_1, x_2, v)$ satisfies $x_1 < x_2$ and $f(x_1) = f(x_2) = v$ equals $\sin^2((2t + 1)\theta)$.*

*Proof.* For each $y \in D$, put $x_y := A[f(y) \bmod r] \in \{0, \dots, r-1\}$ and $P(y) := \mathbf{1}\{f(y) \in V_A\} = \mathbf{1}\{f(y) = f(x_y)\}$. Since $f(y), f(x_y) \in [N]$, we have $(f(y) - f(x_y)) \bmod N = 0$ if and only if $f(y) = f(x_y)$, i.e., $P(y) = 1$. Tracing the nine factors of $O_P$ in (2.7) on $|y\rangle_{\mathcal{X}} |0\rangle_{\mathcal{Y}} |0\rangle_{\mathcal{W}} |A\rangle_{\mathcal{A}}$ via (1.1) and Lemma 2.1 gives:
$$\begin{aligned}
|y\rangle |0\rangle |0\rangle |A\rangle
&\xrightarrow{\mathcal{O}_f} |y\rangle |f(y)\rangle |0\rangle |A\rangle
\xrightarrow{L} |y\rangle |f(y)\rangle |x_y\rangle |A\rangle \\
&\xrightarrow{\mathrm{SWAP}} |x_y\rangle |f(y)\rangle |y\rangle |A\rangle
\xrightarrow{\widetilde{\mathcal{O}}_f} |x_y\rangle |(f(y) - f(x_y)) \bmod N\rangle |y\rangle |A\rangle \\
&\xrightarrow{Z_0} (-1)^{P(y)} |x_y\rangle |(f(y) - f(x_y)) \bmod N\rangle |y\rangle |A\rangle \\
&\xrightarrow{\mathcal{O}_f} (-1)^{P(y)} |x_y\rangle |f(y)\rangle |y\rangle |A\rangle
\xrightarrow{\mathrm{SWAP}} (-1)^{P(y)} |y\rangle |f(y)\rangle |x_y\rangle |A\rangle \\
&\xrightarrow{L} (-1)^{P(y)} |y\rangle |f(y)\rangle |0\rangle |A\rangle
\xrightarrow{\widetilde{\mathcal{O}}_f} (-1)^{P(y)} |y\rangle |0\rangle |0\rangle |A\rangle.
\end{aligned}$$
Every intermediate state lies in $\mathcal{H}_{\mathrm{in}}$, and $O_P$ calls $\mathcal{O}_f$ exactly $4$ times. Combining with $2(r - 1)$ calls in Phase 1 and $1$ call in Phase 3 gives $T = 2(r - 1) + 4t + 1 = 2r + 4t - 1$.

Write $D_1 := \{y \in D : P(y) = 1\}$ and $D_0 := D \setminus D_1$, so $|D_1| = K$ and $|D_0| = M - K$. By linearity, for any $|\phi\rangle \in \mathrm{span}\{|y\rangle : y \in D\}$, we have $G_D O_P (|\phi\rangle \otimes |0, 0, A\rangle) = (G_D S_P |\phi\rangle) \otimes |0, 0, A\rangle$, where $S_P |y\rangle := (-1)^{P(y)} |y\rangle$. Write $|\phi_t\rangle := (G_D S_P)^t |s\rangle = \sum_{y \in D} c_y |y\rangle$.
- If $K = 0$, then $\theta = 0$, $S_P |s\rangle = |s\rangle$, $G_D |s\rangle = |s\rangle$, so $|\phi_t\rangle = |s\rangle$ and $\sum_{y \in D_1} |c_y|^2 = 0 = \sin^2((2t+1)\theta)$.
- If $K = M$, then $\theta = \pi/2$, $S_P |s\rangle = -|s\rangle$, $G_D(-|s\rangle) = -|s\rangle$, so $|\phi_t\rangle = (-1)^t |s\rangle$ and $\sum_{y \in D_1} |c_y|^2 = 1 = \sin^2((2t+1)\pi/2)$.
- If $1 \le K \le M - 1$, define the orthonormal vectors $|g\rangle := K^{-1/2} \sum_{y \in D_1} |y\rangle$ and $|u\rangle := (M - K)^{-1/2} \sum_{y \in D_0} |y\rangle$. Then $|s\rangle = \sin\theta\, |g\rangle + \cos\theta\, |u\rangle$. For any $\varphi \in \mathbb{R}$, set $|w(\varphi)\rangle := \sin\varphi\, |g\rangle + \cos\varphi\, |u\rangle$. Then $S_P |w(\varphi)\rangle = -\sin\varphi\, |g\rangle + \cos\varphi\, |u\rangle$, so $\langle s | S_P | w(\varphi) \rangle = \cos\theta \cos\varphi - \sin\theta \sin\varphi = \cos(\varphi + \theta)$, and hence
  $$\begin{aligned}
  G_D S_P |w(\varphi)\rangle
  &= \bigl(2\cos(\varphi + \theta)\sin\theta + \sin\varphi\bigr)|g\rangle + \bigl(2\cos(\varphi + \theta)\cos\theta - \cos\varphi\bigr)|u\rangle \\
  &= \sin(\varphi + 2\theta)\,|g\rangle + \cos(\varphi + 2\theta)\,|u\rangle = |w(\varphi + 2\theta)\rangle,
  \end{aligned}$$
  using the angle-addition identities $2\cos(\varphi+\theta)\sin\theta = \sin(\varphi+2\theta) - \sin\varphi$ and $2\cos(\varphi+\theta)\cos\theta = \cos(\varphi+2\theta) + \cos\varphi$. By induction on $t$, $|\phi_t\rangle = |w((2t+1)\theta)\rangle$, so $\sum_{y \in D_1} |c_y|^2 = \sin^2((2t+1)\theta)$.

Finally, Phase 3 maps $|\phi_t\rangle \otimes |0, 0, A\rangle$ to
$$\sum_{y \in D} c_y\, |y\rangle_{\mathcal{X}} |f(y)\rangle_{\mathcal{Y}} |x_y\rangle_{\mathcal{W}} |A\rangle_{\mathcal{A}} \in \mathcal{H}_{\mathrm{in}}.$$
Since the basis states $|y\rangle_{\mathcal{X}}$ for $y \in D$ are pairwise orthogonal, measuring $(\mathcal{W}, \mathcal{X}, \mathcal{Y})$ outputs $(x_y, y, f(y))$ with probability $|c_y|^2$ for each $y \in D$. For every $y \in D$, we have $x_y < r < M \le y$, and $f(x_y) = f(y)$ holds if and only if $y \in D_1$. Hence the exact conditional success probability is $\sum_{y \in D_1} |c_y|^2 = \sin^2((2t+1)\theta)$. $\square$

---

## 3. Probabilistic Analysis and Proof of Theorem 1.1 and Corollaries 1.2–1.3

We first record elementary rational bounds on $\alpha = 1 - e^{-1}$ and $\pi$. Since $e^{-1} = \sum_{j=0}^\infty (-1)^j / j!$ is an alternating series with strictly decreasing terms for $j \ge 1$,
$$\frac{103}{280} = \sum_{j=0}^{7} \frac{(-1)^j}{j!} < e^{-1} < \sum_{j=0}^{6} \frac{(-1)^j}{j!} = \frac{53}{144} < \frac{1}{2}, \tag{3.1}$$
and therefore
$$\frac{91}{144} < \alpha < \frac{177}{280} < \frac{2}{3}. \tag{3.2}$$
Hence $\frac{91}{36} < 4\alpha < \frac{177}{70}$. Since $(1589/1000)^2 = 2524921/10^6 < 91/36$ and $177/70 < 2531281/10^6 = (1591/1000)^2$, we have
$$\frac{1589}{1000} < 2\sqrt{\alpha} < \frac{1591}{1000} < \frac{8}{5}. \tag{3.3}$$
Together with the standard bound $\frac{157}{50} < \pi < \frac{63}{20}$ (so $\frac{157}{100} < \frac{\pi}{2} < \frac{63}{40} = \frac{1575}{1000}$), this gives
$$0 < 2\sqrt{\alpha} - \frac{\pi}{2} < \frac{1591}{1000} - \frac{1570}{1000} = \frac{21}{1000}. \tag{3.4}$$

**Lemma 3.1 (Moments of $m = |V_A|$ and $K$).** *Let $b \ge 7$, $r = 2^b \ge 128$, and $N \ge 256 r$. Put $\rho := M/N \in (1/4, 1/2]$ and $\mu := \rho \alpha r$. For uniformly random $f \in [N]^N$, let $m := |V_A|$ and $K := |\{y \in D : f(y) \in V_A\}|$. Then:*
1. *$\alpha r - \frac{r^2}{2N} \le \mathbb{E}[m] \le \alpha r + e^{-1}$ and $\mathrm{Var}(m) \le \frac{r}{4}$;*
2. *$\mathbb{E}\!\bigl[(K/\mu - 1)^2\bigr] < \bigl(\frac{6}{25}\bigr)^2$.*

*Proof.* Write $N = q r + s_0$ with $q = \lfloor N/r \rfloor \ge 256$ and $0 \le s_0 \le r - 1$. For each $z \in \{0, \dots, r-1\}$, let $p_z := \Pr(f(0) \bmod r = z)$. Then $p_z = (q+1)/N$ for $0 \le z < s_0$ and $p_z = q/N$ for $s_0 \le z < r$, so $\sum_{z=0}^{r-1} p_z = 1$ and
$$p_z \ge \frac{q}{N} = \frac{N - s_0}{r N} > \frac{N - r}{r N} = \frac{1}{r} - \frac{1}{N} > 0.$$
Define the empty-bucket indicator $E_z := \mathbf{1}\{f(u) \bmod r \neq z \text{ for all } 0 \le u \le r-1\}$. By (2.6), $m = r - \sum_{z=0}^{r-1} E_z$, and by independence of $f(0), \dots, f(r-1)$, $\mathbb{E}[E_z] = (1 - p_z)^r$.

For the lower bound on $\mathbb{E}[m]$, using $1 - x \le e^{-x}$ gives $1 - p_z \le e^{-p_z} \le e^{-1/r + 1/N}$, so $(1 - p_z)^r \le e^{-1} e^{r/N}$. Setting $x := r/N \in (0, 1/256]$, the inequality $1 - x \le e^{-x}$ gives $e^x \le (1 - x)^{-1}$, hence $e^x - 1 \le \frac{x}{1 - x} \le \frac{4}{3} x$ (as $x \le 1/4$). Using (3.1), $\frac{4}{3} e^{-1} < \frac{4}{3} \cdot \frac{53}{144} = \frac{53}{108} < \frac{1}{2}$, so $(1 - p_z)^r \le e^{-1} + \frac{r}{2N}$. Summing over $z$ yields $\mathbb{E}[m] \ge r(1 - e^{-1}) - \frac{r^2}{2N} = \alpha r - \frac{r^2}{2N}$.

For the upper bound on $\mathbb{E}[m]$, the function $x \mapsto (1 - x)^r$ is convex on $[0, 1]$ since its second derivative is $r(r-1)(1-x)^{r-2} \ge 0$. By Jensen's inequality,
$$\frac{1}{r} \sum_{z=0}^{r-1} (1 - p_z)^r \ge \Bigl(1 - \frac{1}{r}\Bigr)^r.$$
Since $(1 - 1/r)^{-1} = 1 + \frac{1}{r-1} \le e^{1/(r-1)}$, we have $(1 - 1/r)^{r-1} \ge e^{-1}$, and therefore $(1 - 1/r)^r \ge e^{-1}(1 - 1/r)$. Consequently,
$$\mathbb{E}[m] \le r\Bigl(1 - e^{-1}\Bigl(1 - \frac{1}{r}\Bigr)\Bigr) = \alpha r + e^{-1}.$$

For $\mathrm{Var}(m)$, take any distinct $z, z' \in \{0, \dots, r-1\}$. Since $p_z + p_{z'} \le 1$ and $p_z, p_{z'} > 0$,
$$0 \le 1 - p_z - p_{z'} < 1 - p_z - p_{z'} + p_z p_{z'} = (1 - p_z)(1 - p_{z'}),$$
so $\mathbb{E}[E_z E_{z'}] = (1 - p_z - p_{z'})^r \le (1 - p_z)^r (1 - p_{z'})^r = \mathbb{E}[E_z]\mathbb{E}[E_{z'}]$, meaning $\mathrm{Cov}(E_z, E_{z'}) \le 0$. Since each $E_z \in \{0, 1\}$ satisfies $\mathrm{Var}(E_z) = \mathbb{E}[E_z](1 - \mathbb{E}[E_z]) \le 1/4$,
$$\mathrm{Var}(m) = \mathrm{Var}\!\Bigl(\sum_{z=0}^{r-1} E_z\Bigr) = \sum_{z=0}^{r-1} \mathrm{Var}(E_z) + \sum_{z \neq z'} \mathrm{Cov}(E_z, E_{z'}) \le \frac{r}{4}.$$
This proves part 1.

For part 2, let $\mathcal{F}_0 := (f(0), \dots, f(r-1))$. By Lemma 2.2, $V_A$ is determined by $\mathcal{F}_0$. Since $D$ is disjoint from $\{0, \dots, r-1\}$, the random variables $(f(y))_{y \in D}$ are independent of $\mathcal{F}_0$ and i.i.d. uniform on $[N]$. Thus, conditioned on $\mathcal{F}_0$, $K \sim \mathrm{Binomial}(M, m/N)$, so $\mathbb{E}[K \mid \mathcal{F}_0] = \rho m$ and $\mathrm{Var}(K \mid \mathcal{F}_0) = M \frac{m}{N}(1 - \frac{m}{N}) \le \rho m$. Hence $\mathbb{E}[K] = \rho \mathbb{E}[m]$, and by part 1, (3.1), $r \ge 128$, and $N \ge 256 r$,
$$|\mathbb{E}[m] - \alpha r| \le \max\!\Bigl(e^{-1}, \frac{r^2}{2N}\Bigr) \le \max\!\Bigl(\frac{1}{2}, \frac{r}{512}\Bigr) \le \frac{r}{256}.$$
Using (3.2),
$$\frac{|\mathbb{E}[K] - \mu|}{\mu} = \frac{|\mathbb{E}[m] - \alpha r|}{\alpha r} \le \frac{1}{256 \alpha} < \frac{144}{256 \cdot 91} = \frac{9}{1456} < \frac{1}{100}.$$
By the law of total variance, part 1, and $e^{-1} < 1/2$,
$$\mathrm{Var}(K) = \mathbb{E}\bigl[\mathrm{Var}(K \mid \mathcal{F}_0)\bigr] + \mathrm{Var}\bigl(\mathbb{E}[K \mid \mathcal{F}_0]\bigr) \le \rho \mathbb{E}[m] + \rho^2 \mathrm{Var}(m) \le \rho\Bigl(\alpha r + \frac{1}{2}\Bigr) + \frac{\rho^2 r}{4}.$$
Dividing by $\mu^2 = \rho^2 \alpha^2 r^2$ and using $\rho > 1/4$ (from (2.1)), $r \ge 128$, and $\alpha > 91/144$ (from (3.2)),
$$\frac{\mathrm{Var}(K)}{\mu^2} \le \frac{\alpha + 1/(2r)}{\rho \alpha^2 r} + \frac{1}{4\alpha^2 r} < \frac{1}{r}\Bigl(\frac{4}{\alpha} + \frac{2/128 + 1/4}{\alpha^2}\Bigr) = \frac{1}{r}\Bigl(\frac{4}{\alpha} + \frac{17}{64\alpha^2}\Bigr).$$
Since $x \mapsto 4/x + 17/(64 x^2)$ is strictly decreasing on $(0, \infty)$ and
$$\frac{4}{91/144} + \frac{17}{64(91/144)^2} = \frac{576}{91} + \frac{5508}{8281} = \frac{57924}{8281} < \frac{57967}{8281} = 7,$$
we obtain $\mathrm{Var}(K)/\mu^2 < 7/r \le 7/128$. Therefore,
$$\mathbb{E}\!\Bigl[\Bigl(\frac{K}{\mu} - 1\Bigr)^2\Bigr] = \frac{\mathrm{Var}(K)}{\mu^2} + \Bigl(\frac{\mathbb{E}[K] - \mu}{\mu}\Bigr)^2 < \frac{7}{128} + \frac{1}{10000} = \frac{8766}{160000} < \frac{9216}{160000} = \Bigl(\frac{6}{25}\Bigr)^2. \qquad \square$$

**Lemma 3.2 (Elementary $\arcsin$ bound).** *For every $x \in [0, 1/2]$, $0 \le \arcsin x - x \le x^3 / 3$.*

*Proof.* For every $u \in [0, 1/2]$, we have $u^2 + u^4 \le \frac{1}{4} + \frac{1}{16} = \frac{5}{16} < 1$, so $(1 - u^2)(1 + u^2)^2 = 1 + u^2(1 - u^2 - u^4) \ge 1$. Taking reciprocals and square roots yields $1 \le (1 - u^2)^{-1/2} \le 1 + u^2$, i.e., $0 \le (1 - u^2)^{-1/2} - 1 \le u^2$. Integrating from $0$ to $x$ gives $0 \le \arcsin x - x = \int_0^x \bigl((1 - u^2)^{-1/2} - 1\bigr)\, du \le x^3 / 3$. $\square$

*Proof of Theorem 1.1.* Since $N \ge 256 r \ge 4r$, Lemmas 2.2 and 2.3 apply to $\mathcal{A}_{N, b}$ with $t = \lfloor \sqrt{N/r} \rfloor \ge 16$, giving $T = 2r + 4t - 1 \le 2r + 4\sqrt{N/r}$, workspace $S = 3n + r b$, invariance of $\mathcal{H}_{\mathrm{in}}$ (hence $\mathcal{X} \otimes \mathcal{Y}$ stays in $\mathbb{C}[N] \otimes \mathbb{C}[N]$), and conditional failure probability $1 - \sin^2((2t+1)\theta)$, where $\theta = \arcsin\sqrt{p}$ and $p := K/M$.

Put $p_0 := \alpha r / N = \mu / M$ and $X := K/\mu - 1$. From $t \le \sqrt{N/r} < t + 1$ we obtain $2t \le 2\sqrt{N/r} < 2t + 2$, so $|(2t + 1) - 2\sqrt{N/r}| \le 1$. By (3.2) and $N \ge 256 r$,
$$p_0 < \frac{177}{280 \cdot 256} = \frac{177}{71680} < \frac{1}{400}.$$
We claim that for every $K \in \{0, 1, \dots, M\}$,
$$1 - \sin^2\bigl((2t+1)\theta\bigr) \le \Bigl(\frac{1}{10} + 2\sqrt{\alpha}\,|X|\Bigr)^2. \tag{3.5}$$
- *Case 1: $K > 2\mu$.* Then $|X| = K/\mu - 1 > 1$, so by (3.2), $\bigl(\frac{1}{10} + 2\sqrt{\alpha}\,|X|\bigr)^2 > 4\alpha > \frac{91}{36} > 1 \ge 1 - \sin^2((2t+1)\theta)$.
- *Case 2: $0 \le K \le 2\mu$.* Then $0 \le p \le 2p_0 < \frac{1}{200} < \frac{1}{196}$, so $\sqrt{p} < \frac{1}{14} < \frac{1}{2}$. By Lemma 3.2,
  $$\theta \le \sqrt{p}\Bigl(1 + \frac{p}{3}\Bigr) < \frac{1}{14}\Bigl(1 + \frac{1}{600}\Bigr) = \frac{601}{8400} < \frac{72}{1000},$$
  and, using $\sqrt{2} < 3/2$ and $\alpha^{3/2} < \alpha < 2/3$ (from (3.2)),
  $$2\sqrt{\frac{N}{r}}\,(\theta - \sqrt{p}) \le \frac{2}{3}\sqrt{\frac{N}{r}}\,(2p_0)^{3/2} = \frac{4\sqrt{2}}{3}\,\alpha^{3/2}\,\frac{r}{N} < \frac{4 \cdot (3/2)}{3} \cdot \frac{2}{3} \cdot \frac{1}{256} = \frac{1}{192} < \frac{6}{1000}.$$
  Observe that $2\sqrt{N/r}\,\sqrt{p} = 2\sqrt{NK/(rM)} = 2\sqrt{\alpha}\,\sqrt{K/\mu}$, and that $|\sqrt{z} - 1| = \frac{|z - 1|}{\sqrt{z} + 1} \le |z - 1|$ for all $z \ge 0$. Hence, by the triangle inequality and (3.4),
  $$\begin{aligned}
  \Bigl|(2t+1)\theta - \frac{\pi}{2}\Bigr|
  &\le \Bigl|(2t+1) - 2\sqrt{\frac{N}{r}}\Bigr|\theta + 2\sqrt{\frac{N}{r}}\,(\theta - \sqrt{p}) + \Bigl|2\sqrt{\alpha} - \frac{\pi}{2}\Bigr| + 2\sqrt{\alpha}\,\Bigl|\sqrt{\frac{K}{\mu}} - 1\Bigr| \\
  &< \frac{72}{1000} + \frac{6}{1000} + \frac{21}{1000} + 2\sqrt{\alpha}\,|X| < \frac{1}{10} + 2\sqrt{\alpha}\,|X|.
  \end{aligned}$$
  Since $1 - \sin^2\varphi = \cos^2\varphi = \sin^2(\varphi - \pi/2) \le (\varphi - \pi/2)^2$ for all $\varphi \in \mathbb{R}$, (3.5) follows.

Taking expectations in (3.5) over $f \sim \mathrm{Unif}([N]^N)$ and applying Cauchy–Schwarz $\mathbb{E}[|X|] \le \sqrt{\mathbb{E}[X^2]}$, together with (3.3) and Lemma 3.1(2), yields
$$\Pr(\text{failure}) \le \Bigl(\frac{1}{10} + 2\sqrt{\alpha}\,\sqrt{\mathbb{E}[X^2]}\Bigr)^2 < \Bigl(\frac{1}{10} + \frac{8}{5} \cdot \frac{6}{25}\Bigr)^2 = \Bigl(\frac{121}{250}\Bigr)^2 < \Bigl(\frac{1}{2}\Bigr)^2 = \frac{1}{4}.$$
Hence the success probability is strictly greater than $3/4 > 2/3$. $\square$

**Lemma 3.3 (Small-$N$ exhaustive algorithm).** *For every integer $N \ge 3$, there is an explicit purely unitary quantum query algorithm $\mathcal{A}_N^{\mathrm{ex}}$ (valid in both realizations) using $S = 4n + 1$ qubits and $T = 2N(N - 1) + 1$ queries to $\mathcal{O}_f$ that outputs a triple $(x_1, x_2, v) \in [N]^3$ with $x_1 < x_2$ and $f(x_1) = f(x_2) = v$ whenever $f$ is not injective, hence with probability $1 - N!/N^N \ge 7/9 > 3/4$ over uniformly random $f \in [N]^N$.*

*Proof.* Use registers $\mathcal{X}, \mathcal{Y}, \mathcal{U}_1, \mathcal{U}_2$ (each $\mathbb{C}[N]$ or $(\mathbb{C}^2)^{\otimes n}$) and a single flag qubit $\mathcal{F} = \mathbb{C}^2$, initialized to $|0, 0, 0, 0, 0\rangle$, so $\dim(\mathcal{H}) \le 2^{4n + 1}$. For each pair $(i, j)$ with $0 \le i < j < N$ in lexicographic order: set $\mathcal{X}$ from $|0\rangle$ to $|i\rangle$ (via the transposition $P_i$, with $P_0 := I$), apply $\mathcal{O}_f$ (giving $\mathcal{Y} = f(i)$), apply $P_j P_i$ to set $\mathcal{X}$ to $|j\rangle$, and apply $\widetilde{\mathcal{O}}_f$ (giving $\mathcal{Y} = (f(i) - f(j)) \bmod N$ by Lemma 2.1). Next, apply the unitary involution that, controlled on $\mathcal{Y} = |0\rangle$, swaps $|0, 0, 0\rangle \leftrightarrow |i, j, 1\rangle$ on $\mathcal{U}_1 \otimes \mathcal{U}_2 \otimes \mathcal{F}$ and fixes all other basis states. Then apply $\mathcal{O}_f$, $P_i P_j$, $\widetilde{\mathcal{O}}_f$, and $P_i$ to return $(\mathcal{X}, \mathcal{Y})$ to $|0, 0\rangle$. By induction over the lexicographic order, before processing $(i, j)$ the register $\mathcal{U}_1 \otimes \mathcal{U}_2 \otimes \mathcal{F}$ holds either $|0, 0, 0\rangle$ (if no earlier pair collides) or $|i', j', 1\rangle$ for the lexicographically first colliding pair $(i', j') <_{\mathrm{lex}} (i, j)$; in particular it never equals $|i, j, 1\rangle$, so it flips to $|i, j, 1\rangle$ if and only if $(i, j)$ is the lexicographically first colliding pair, and is otherwise unchanged. Finally, swap $\mathcal{X} \leftrightarrow \mathcal{U}_1$, apply $\mathcal{O}_f$, and measure $(\mathcal{X}, \mathcal{U}_2, \mathcal{Y})$. This uses $4\binom{N}{2} + 1 = 2N(N-1) + 1$ queries and outputs $(i^*, j^*, f(i^*))$ whenever a collision exists. For uniformly random $f \in [N]^N$, $\Pr(f \text{ injective}) = N!/N^N$. Since $\frac{(N+1)!/(N+1)^{N+1}}{N!/N^N} = \bigl(\frac{N}{N+1}\bigr)^N < 1$, we have $1 - N!/N^N \ge 1 - 3!/3^3 = 7/9 > 3/4$ for all $N \ge 3$. $\square$

**Lemma 3.4 (Rounding inequality).** *For every real $c \ge 2$ and every integer $n \ge 1$, setting $b := \lceil \log_2 n \rceil$ and $r := 2^b$, we have $b + \frac{c n}{r} \le \log_2 n + c$.*

*Proof.* If $n = 2^m$ for an integer $m \ge 0$, then $b = m = \log_2 n$ and $r = n$, giving equality. Otherwise $2^m < n < 2^{m+1}$ for some integer $m \ge 0$, so $b = m + 1$ and $r = 2^{m+1}$. Put $u := n / 2^m \in (1, 2)$, so $\log_2 n = m + \log_2 u$ and $b + \frac{cn}{r} - \log_2 n = h(u)$, where $h(u) := 1 + \frac{c}{2} u - \log_2 u$. Since $h''(u) = \frac{1}{u^2 \ln 2} > 0$ on $[1, 2]$, $h$ is convex and attains its maximum on $[1, 2]$ at an endpoint. Because $c \ge 2$, we have $h(1) = 1 + \frac{c}{2} \le c$ and $h(2) = 1 + c - 1 = c$. Thus $h(u) \le c$, completing the proof. $\square$

*Proof of Corollary 1.2.* Define $(\mathcal{A}_N)_{N \ge 3}$ with $n := \lceil \log_2 N \rceil$ by
$$\mathcal{A}_N := \begin{cases}
\mathcal{A}_N^{\mathrm{ex}} & \text{if } 3 \le N < 2^{15}, \\
\mathcal{A}_{N, 7} & \text{if } 2^{15} \le N < 2^{128}, \\
\mathcal{A}_{N, \lceil \log_2 n \rceil} & \text{if } N \ge 2^{128}.
\end{cases}$$
For $3 \le N < 2^{15}$, Lemma 3.3 gives success probability $\ge 7/9 > 3/4$. For $2^{15} \le N < 2^{128}$, we have $b = 7$, $r = 128$, and $N \ge 2^{15} = 256 r$, so Theorem 1.1 gives success probability $> 3/4$.

Now let $N \ge 2^{128}$, and put $\ell := \log_2 N \ge 128$, so $\ell \le n < \ell + 1$, $n \ge 128$, and $N > 2^{n-1}$. Set $b := \lceil \log_2 n \rceil \ge 7$ and $r := 2^b \in [n, 2n)$. For $n \ge 128$, the sequence $a_n := (2n)^3 / (4 \cdot 2^{n-1})$ satisfies $a_{n+1}/a_n = \frac{1}{2}(1 + 1/n)^3 \le \frac{1}{2}(129/128)^3 < 1$ and $a_{128} = 2^{24}/2^{129} = 2^{-105} < 2^{-104}$. Likewise $512 n / 2^{n-1}$ is strictly decreasing for $n \ge 2$ and equals $2^{16}/2^{127} < 1$ at $n = 128$, so $256 r < 512 n < 2^{n-1} < N$. Hence Theorem 1.1 applies to $\mathcal{A}_N = \mathcal{A}_{N, b}$, giving success probability $> 3/4$, $S_N = 3n + r b$, and
$$T_N \le 2r + 4\sqrt{\frac{N}{r}} = 4\sqrt{\frac{N}{r}}\Bigl(1 + \frac{r^{3/2}}{2\sqrt{N}}\Bigr). \tag{3.6}$$
Since $r < 2n$ and $N > 2^{n-1}$, we have $\bigl(\frac{r^{3/2}}{2\sqrt{N}}\bigr)^2 = \frac{r^3}{4N} < a_n \le a_{128} < 2^{-104}$, so $\frac{r^{3/2}}{2\sqrt{N}} < \sqrt{a_n} < 2^{-52}$. Because $(1 + 2^{-52})^2 = 1 + 2^{-51} + 2^{-104} < 1 + 2^{-50}$, squaring (3.6) gives
$$T_N^2 < 16(1 + \sqrt{a_n})^2 \frac{N}{r} < 16(1 + 2^{-50}) \frac{N}{r}. \tag{3.7}$$

By (3.1), $e^{-1} > 103/280 > 1/4$, so $e < 4 = 2^2$ and hence $\ln 2 > 1/2$ (equivalently $1/\ln 2 < 2$). Using $\ln(1 + x) \le x$ and $\ell \ge 128$,
$$\log_2 n < \log_2(\ell + 1) = \log_2 \ell + \frac{\ln(1 + 1/\ell)}{\ln 2} \le \log_2 \ell + \frac{1}{128 \ln 2} < \log_2 \ell + \frac{1}{64} < \log_2 \ell + \frac{1}{50}. \tag{3.8}$$
Applying Lemma 3.4 with $c = 3$ together with (3.8) yields
$$\frac{S_N}{r} = b + \frac{3n}{r} \le \log_2 n + 3 < \log_2 \ell + \frac{151}{50}.$$
Multiplying by (3.7) gives the first inequality in (1.4). Since $\ell \ge 128$, we have $\log_2 \ell \ge 7$, so
$$16(1 + 2^{-50})\Bigl(1 + \frac{151}{50 \log_2 \ell}\Bigr) \le 16(1 + 2^{-50})\Bigl(1 + \frac{151}{350}\Bigr) = \frac{8016}{350}(1 + 2^{-50}) < 23$$
(as $8016/350 = 23 - 34/350$ and $23 \cdot 2^{-50} < 34/350$), proving the second inequality in (1.4).

For part 2, multiplying the first inequality in (3.7) by $S_N/r < \log_2 \ell + 151/50$ yields
$$\frac{T_N^2 S_N}{N \log_2 \ell} < 16(1 + \sqrt{a_n})^2 \Bigl(1 + \frac{151}{50 \log_2 \ell}\Bigr).$$
As $N \to \infty$, we have $n \to \infty$, $a_n \to 0$, and $\log_2 \ell \to \infty$, so the right-hand side converges to $16$. Since $(\log_2 \ell)/\ell \to 0$, (1.5) follows (and because $T_N^2 S_N$ is finite for each $N$ in the finite range $3 \le N < 2^{128}$, $T_N^2 S_N = O(N \log \log N)$ and $T_N^2 S_N = o(N \log N)$ as $N \to \infty$).

For part 3, consider $g(x) := (\log_2 x + 151/50)/x$ on $[1, \infty)$. Since $1/\ln 2 < 2 < 151/50$, we have $g'(x) = (1/\ln 2 - \log_2 x - 151/50)/x^2 < 0$ for all $x \ge 1$, so $g$ is strictly decreasing. For every $N \ge 2^{32768}$, we have $\ell \ge 32768 = 2^{15}$, so by (1.4),
$$\frac{T_N^2 S_N}{N \log_2 N} < 16(1 + 2^{-50})\, g(2^{15}) = 16(1 + 2^{-50}) \cdot \frac{901}{1638400} = \frac{1}{108} \cdot \frac{97308}{102400}(1 + 2^{-50}) < \frac{1}{108},$$
giving (1.6). Since $\mathcal{A}_N$ is a purely unitary algorithm in the qudit realization of [1, Definition 2.6 and Section 2.4] with $N \ge 9$ and outputs a triple $(x_1, x_2, v)$ with $x_1 < x_2$ and $f(x_1) = f(x_2) = v$ with probability $> 3/4 > 2/3$, this lies strictly below the bound $T^2 S \ge N \log_2 N / 108$ established in the proof of [1, Theorem 4.19] for label-symmetric algorithms. $\square$

*Proof of Corollary 1.3.* Put $\ell := \log_2 N \ge 1024$, so $n = \lceil \ell \rceil \ge 1024$ and $n < \ell + 1 < 2\ell$. Note first that the interval is nonempty: $4n < 8\ell < \frac{1}{3} 2^{341} \ell < \frac{1}{3} N^{1/3} \ell$ (since $24 < 2^{341}$ and $3 \cdot 341 = 1023 < 1024$).

For part 1, let $S_{\max}$ be an integer with $4n \le S_{\max} \le \frac{1}{3} N^{1/3} \ell$, and set $B := S_{\max} - 3n$. Since $3n \le \frac{3}{4} S_{\max}$, we have $B \ge S_{\max}/4$ and $B \ge n \ge 1024$. Because $7 \cdot 2^7 = 896 \le 1024 \le B$ and $j \mapsto j \cdot 2^j$ is strictly increasing and unbounded, the largest integer $b \ge 1$ with $b \cdot 2^b \le B$ is well defined and satisfies $b \ge 7$. Put $r := 2^b \ge 128$.

We claim $r \le N^{1/3}$. Indeed, if $r > N^{1/3}$, then $b = \log_2 r > \frac{1}{3}\ell$, so $b \cdot 2^b > \frac{1}{3} N^{1/3} \ell \ge S_{\max} > B$, a contradiction. Consequently, $N \ge r^3 \ge 128^2 r = 16384 r \ge 256 r$, so Theorem 1.1 applies to $\mathcal{A}_{N, b}$ and gives success probability $> 3/4$, workspace $S = 3n + b \cdot 2^b \le 3n + B = S_{\max}$, and $r \le \sqrt{N/r}$ (since $r^3 \le N$), whence $T \le 2r + 4\sqrt{N/r} \le 6\sqrt{N/r}$.

By maximality of $b$, $(b + 1) 2^{b+1} > B$. Moreover, $2^b \le B/b \le B/7 < B/2$, so $b < \log_2 B - 1$, i.e., $b + 1 < \log_2 B < \log_2 S_{\max}$. Therefore,
$$r = 2^b > \frac{B}{2(b + 1)} > \frac{B}{2 \log_2 B} > \frac{B}{2 \log_2 S_{\max}} \ge \frac{S_{\max}}{8 \log_2 S_{\max}}. \tag{3.9}$$
Hence
$$T \le 6\sqrt{\frac{N}{r}} < 6\sqrt{\frac{8 N \log_2 S_{\max}}{S_{\max}}} = \sqrt{288}\,\sqrt{\frac{N \log_2 S_{\max}}{S_{\max}}} < 17\sqrt{\frac{N \log_2 S_{\max}}{S_{\max}}}$$
(since $288 < 289 = 17^2$), and $T^2 S \le T^2 S_{\max} < 288\, N \log_2 S_{\max}$, proving (1.7). When $\log_2 S_{\max}(N) = o(\log_2 N)$, dividing by $N \log_2 N$ gives $T^2 S = o(N \log N)$.

For part 2, take $S_{\max} = 4n$, so $B = n \ge 1024$ and $S \le 4n = 4\lceil \log_2 N \rceil$. Here $r = 2^b < B = n < 2n$, and since $n \ge 1024 \ge 128$, (3.6) and the bound $r^3/(4N) < a_n < 2^{-104}$ from the proof of Corollary 1.2 apply verbatim and give $T < 4(1 + 2^{-52})\sqrt{N/r}$. Using the middle inequality $r > n / (2 \log_2 n)$ in (3.9), we get
$$T < 4(1 + 2^{-52})\sqrt{2}\,\sqrt{\frac{N \log_2 n}{n}} < 6\sqrt{\frac{N \log_2 n}{n}},$$
since $32(1 + 2^{-52})^2 < 32(1 + 2^{-50}) < 36$. Finally, $\frac{d}{dx}\bigl(\frac{\log_2 x}{x}\bigr) = \frac{1 - \ln x}{x^2 \ln 2} < 0$ for all $x > e$. Since $n \ge \ell \ge 1024 > 4 > e$, we have $\frac{\log_2 n}{n} \le \frac{\log_2 \ell}{\ell}$, yielding (1.8). $\square$

---

## 4. Exact Elementary-Gate Compilation and Uniform Control (Proof of Proposition 1.4)

*Proof of Proposition 1.4.* Fix $b \ge 1$, $r = 2^b$, $N \ge 4r$, $n = \lceil \log_2 N \rceil$, $k = \lfloor \log_2 N \rfloor - 1$, and $t \ge 0$. By (2.1), $1 \le b \le k - 1 \le n - 2$ (so $n \ge 3$).

**Part 1 (elementary-gate circuit).** Work on $\mathcal{X}, \mathcal{Y}, \mathcal{W}$ ($n$ qubits each, indexed $0, \dots, n-1$ from least to most significant bit), $\mathcal{A} = \bigotimes_{z=0}^{r-1} \mathcal{A}_z$ ($r b$ qubits, with $\mathcal{A}_{z, j}$ the $j$-th bit of slot $z$), and a clean ancilla register $\mathcal{E}$ of $2n + 3$ qubits partitioned into $s = (s_0, \dots, s_{n-1})$, $g = (g_1, \dots, g_n)$, and three single qubits $f_1, f_2, c$. The total number of qubits is $S_{\mathrm{gate}} = 3n + r b + (2n + 3) = 5n + r b + 3$, giving (1.9). Because $r = 2^b$, for every $y \in \{0, \dots, 2^n - 1\}$ the residue $y \bmod r$ is represented directly by the lowest $b$ qubits $\mathcal{Y}_{0..b-1}$.

We construct each subroutine over $\mathcal{G}_0 := \{H, X, Z, \mathrm{CNOT}, \mathrm{Toffoli}\}$, verifying its action on computational basis states, exact restoration of all borrowed clean ancillas to $|0\rangle$, and gate count (writing $\mathrm{Toff}(p, q; u)$ for the Toffoli gate flipping $u$ iff $p = q = 1$, and $\mathrm{CNOT}(p; u)$ for flipping $u$ iff $p = 1$).

1. *Multi-controlled NOT $\mathrm{MCX}_m(q_0, \dots, q_{m-1}; u)$ ($1 \le m \le n$).* For $m = 1$, apply $\mathrm{CNOT}(q_0; u)$ ($1$ gate, $0$ scratch). For $m = 2$, apply $\mathrm{Toff}(q_0, q_1; u)$ ($1$ gate, $0$ scratch). For $m \ge 3$, using $m - 2 \le n - 2$ clean scratch qubits $a_1, \dots, a_{m-2}$ (taken from $g_1, \dots, g_{n-2}$, disjoint from $q_0, \dots, q_{m-1}, u$): apply $\mathrm{Toff}(q_0, q_1; a_1)$, then $\mathrm{Toff}(a_{i-1}, q_i; a_i)$ for $i = 2, \dots, m - 2$ (so by induction $a_i = \bigwedge_{j=0}^i q_j$), then $\mathrm{Toff}(a_{m-2}, q_{m-1}; u)$ (flipping $u$ iff $\bigwedge_{j=0}^{m-1} q_j = 1$), and then reverse the first $m - 2$ Toffoli gates (since each is self-inverse and leaves $q_0, \dots, q_{m-2}$ unchanged, all $a_i$ return to $0$). Gate count: $2m - 3$ for $m \ge 3$, and in all cases at most $2m$.

2. *Equality test $\mathrm{EQ}_m(q_0, \dots, q_{m-1}, v; u)$ ($1 \le m \le n$, $v \in \{0, \dots, 2^m - 1\}$).* Apply $X$ to each $q_i$ with $v_i = 0$, apply $\mathrm{MCX}_m(q_0, \dots, q_{m-1}; u)$ (using $g_1, \dots, g_{m-2}$ when $m \ge 3$), and again apply $X$ to each $q_i$ with $v_i = 0$. This flips $u$ iff $q = v$, leaves $q$ unchanged, restores $g$, and uses at most $m + 2m + m = 4m$ gates.

3. *Carry chain $\mathrm{CARRY}_n(y, K)$ ($K \in \{0, \dots, 2^n - 1\}$).* Starting with $g = 0^n$, write the binary-addition carries $g_1, \dots, g_n$ of $y + K$ (with $g_0 := 0$ and $g_{i+1} := \lfloor (y_i + K_i + g_i)/2 \rfloor$): for $i = 0$, do nothing if $K_0 = 0$ and apply $\mathrm{CNOT}(y_0; g_1)$ if $K_0 = 1$ (since $\lfloor (y_0 + K_0)/2 \rfloor = y_0 K_0$). For $i = 1, \dots, n - 1$: if $K_i = 0$, apply $\mathrm{Toff}(y_i, g_i; g_{i+1})$ (giving $y_i \wedge g_i$); if $K_i = 1$, apply $X(y_i), X(g_i), \mathrm{Toff}(y_i, g_i; g_{i+1}), X(g_{i+1}), X(y_i), X(g_i)$ (giving $1 \oplus ((1 \oplus y_i)(1 \oplus g_i)) = y_i \vee g_i$, and restoring $y_i, g_i$). Thus $y$ is unchanged, $g_1, \dots, g_n$ hold the exact carries (in particular $g_n = \mathbf{1}\{y + K \ge 2^n\}$), and the gate count is at most $1 + 6(n - 1) \le 6n$. Since every gate in $\mathrm{CARRY}_n$ is self-inverse, its exact reversal $\mathrm{CARRY}_n^\dagger$ restores $g$ to $0^n$ whenever $y$ and $g$ have not been modified in between.

4. *Out-of-place addition $\mathrm{ADDXOR}_n(y, K; s)$ ($K \in \{0, \dots, 2^n - 1\}$).* Run $\mathrm{CARRY}_n(y, K)$; for each $i = 0, \dots, n - 1$, apply $\mathrm{CNOT}(y_i; s_i)$, apply $\mathrm{CNOT}(g_i; s_i)$ if $i \ge 1$, and apply $X(s_i)$ if $K_i = 1$; then run $\mathrm{CARRY}_n^\dagger(y, K)$. Since the $i$-th bit of $(y + K) \bmod 2^n$ is $y_i \oplus K_i \oplus g_i$, this maps $|y\rangle |s\rangle |0^n\rangle_g \mapsto |y\rangle |s \oplus ((y + K) \bmod 2^n)\rangle |0^n\rangle_g$ in at most $6n + 3n + 6n = 15n$ gates.

5. *Range test $\mathrm{INRANGE}_N(y; c)$.* With $g, f_1, f_2$ clean: (a) apply $\mathrm{EQ}_n(y, 0; f_1)$ and $X(f_1)$ so $f_1 = \mathbf{1}\{y \neq 0\}$ ($\le 4n + 1$ gates); (b) if $N = 2^n$, apply $X(f_2)$, and if $N < 2^n$, set $K' := 2^n - N \in \{1, \dots, 2^n - 1\}$ and apply $\mathrm{CARRY}_n(y, K')$, $\mathrm{CNOT}(g_n; f_2)$, $X(f_2)$, $\mathrm{CARRY}_n^\dagger(y, K')$, so in either case $f_2 = \mathbf{1}\{y < N\}$ and $g = 0^n$ ($\le 12n + 2$ gates); (c) apply $\mathrm{Toff}(f_1, f_2; c)$ ($1$ gate); (d) apply the reversals of (b) and (a) to restore $f_2 = f_1 = 0$ and $g = 0^n$. This flips $c$ iff $1 \le y \le N - 1$ and uses at most $2(16n + 3) + 1 = 32n + 7 \le 32n + 10$ gates.

6. *Modular negation $R_N$ on $\mathcal{Y}$.* Put $K := (N + 1) \bmod 2^n$. For any $y \in \{0, \dots, 2^n - 1\}$, bitwise negation sends $y$ to $\bar{y} = 2^n - 1 - y$, and $(\bar{y} + K) \bmod 2^n = (N - y) \bmod 2^n$. With $\mathcal{E}$ clean, execute: (i) $\mathrm{INRANGE}_N(\mathcal{Y}; c)$, setting $c = \mathbf{1}\{1 \le y \le N - 1\}$; (ii) $X^{\otimes n}(\mathcal{Y})$, $\mathrm{ADDXOR}_n(\mathcal{Y}, K; s)$, $X^{\otimes n}(\mathcal{Y})$ ($\le 17n$ gates), setting $s = (N - y) \bmod 2^n$; (iii) for each $i = 0, \dots, n - 1$, the controlled swap $\mathrm{CNOT}(s_i; \mathcal{Y}_i), \mathrm{Toff}(c, \mathcal{Y}_i; s_i), \mathrm{CNOT}(s_i; \mathcal{Y}_i)$ ($3n$ gates; if $c = 0$ it maps $(y_i, s_i) \mapsto (y_i \oplus s_i, s_i) \mapsto (y_i, s_i)$, and if $c = 1$ it maps $(y_i, s_i) \mapsto (y_i \oplus s_i, s_i) \mapsto (y_i \oplus s_i, y_i) \mapsto (s_i, y_i)$); (iv) repeat (ii); (v) repeat (i). If $c = 0$, after (iii) we have $(y, (N - y) \bmod 2^n)$, so (iv) gives $(y, 0)$ and (v) resets $c$ to $0$. If $c = 1$, then $1 \le y \le N - 1$ and $1 \le N - y \le N - 1$, so after (iii) we have $(N - y, y)$, (iv) computes $y \oplus ((N - (N - y)) \bmod 2^n) = 0$ into $s$, and (v) flips $c$ back to $0$ since $1 \le N - y \le N - 1$. Thus $R_N$ is implemented identically on all of $(\mathbb{C}^2)^{\otimes n}$ with $\mathcal{E}$ restored to $|0\rangle$, using at most $2(32n + 10) + 2(17n) + 3n = 101n + 20$ gates.

7. *Table update $\widehat{C}_x$ ($x \in \{1, \dots, r - 1\}$).* Since $x \neq 0$, let $j_0 := \min\{j \in \{0, \dots, b - 1\} : x_j = 1\}$. For each $z = 0, 1, \dots, r - 1$: apply $\mathrm{EQ}_b(\mathcal{Y}_{0..b-1}, z; f_1)$ ($\le 4b$ gates, scratch in $g$ when $b \ge 3$); for every $j \neq j_0$ with $x_j = 1$, apply $\mathrm{CNOT}(\mathcal{A}_{z, j_0}; \mathcal{A}_{z, j})$ ($\le b - 1$ gates); apply $X$ to $\mathcal{A}_{z, j}$ for all $j \neq j_0$, then $\mathrm{MCX}_b$ with controls $\{f_1\} \cup \{\mathcal{A}_{z, j} : j \neq j_0\}$ and target $\mathcal{A}_{z, j_0}$ (scratch in $g$ when $b \ge 3$, valid since $b < n$), then $X$ to $\mathcal{A}_{z, j}$ for all $j \neq j_0$ ($\le 2(b - 1) + 2b \le 4b$ gates); repeat the CNOTs for $j \neq j_0$ with $x_j = 1$ ($\le b - 1$ gates); and apply $\mathrm{EQ}_b(\mathcal{Y}_{0..b-1}, z; f_1)$ ($\le 4b$ gates). If $f_1 = 0$, the $\mathrm{MCX}_b$ does nothing and the CNOTs cancel. If $f_1 = 1$, the first CNOT layer is an involution sending $0 \mapsto 0$, $x \mapsto 2^{j_0}$, and every $a \notin \{0, x\}$ to a string with at least one nonzero bit outside $j_0$; the middle step swaps $0 \leftrightarrow 2^{j_0}$ and fixes all other strings; and the second CNOT layer conjugates this to $\tau_x$ on $\mathcal{A}_z$. All of $f_1, g$ return to $0$, and $\widehat{C}_x$ agrees with $C_x$ for all $y \in [N]$. Gate count: at most $r(4b + 2(b-1) + 4b + 4b) \le 14 r b$.

8. *Remaining operations.*
   - $\widehat{P}_x$ ($x \in \{1, \dots, r-1\}$): apply $X(\mathcal{X}_j)$ for each $j \in \{0, \dots, b-1\}$ with $x_j = 1$ ($\le b \le n$ gates). It agrees with $P_x$ on $|0\rangle$ and $|x\rangle$, the only states of $\mathcal{X}$ on which $P_x$ is invoked in Lemma 2.2.
   - $\widehat{L}$: for each $z = 0, \dots, r - 1$, apply $\mathrm{EQ}_b(\mathcal{Y}_{0..b-1}, z; f_1)$, then $\mathrm{Toff}(f_1, \mathcal{A}_{z, j}; \mathcal{W}_j)$ for $j = 0, \dots, b - 1$, then $\mathrm{EQ}_b(\mathcal{Y}_{0..b-1}, z; f_1)$ ($\le r(4b + b + 4b) = 9 r b$ gates). This maps $|y\rangle |w\rangle |A\rangle \mapsto |y\rangle |w \oplus A[y \bmod r]\rangle |A\rangle$ and agrees with $L$ whenever $y \in [N]$ and $0 \le w < r$, which holds at every invocation of $L$ in Lemma 2.3 (where $w \in \{0, x_y\}$).
   - $\mathrm{SWAP}_{\mathcal{X}, \mathcal{W}}$: three CNOTs per bit pair, $3n$ gates.
   - $Z_0$ on $\mathcal{Y}$: $\mathrm{EQ}_n(\mathcal{Y}, 0; f_1)$, $Z(f_1)$, $\mathrm{EQ}_n(\mathcal{Y}, 0; f_1)$ ($\le 8n + 1$ gates).
   - $\widehat{V}_D$ on $\mathcal{X}$: $X(\mathcal{X}_k)$ and $H(\mathcal{X}_0), \dots, H(\mathcal{X}_{k-1})$ ($k + 1 \le n$ gates). It agrees with $V_D$ on $|0\rangle_{\mathcal{X}}$, producing $|s\rangle$.
   - $\widehat{G}_D$ on $\mathcal{X}$: $H(\mathcal{X}_0) \cdots H(\mathcal{X}_{k-1})$, $\mathrm{EQ}_k(\mathcal{X}_{0..k-1}, 0; f_1)$, $X(f_1)$, $Z(f_1)$, $X(f_1)$, $\mathrm{EQ}_k(\mathcal{X}_{0..k-1}, 0; f_1)$, $H(\mathcal{X}_0) \cdots H(\mathcal{X}_{k-1})$ ($\le 2k + 8k + 3 \le 10n + 3$ gates). Since $X Z X = \mathrm{diag}(-1, 1)$, the middle five steps multiply $|u\rangle$ by $+1$ if $u_{0..k-1} = 0^k$ and by $-1$ otherwise, restoring $f_1 = 0$. On $\mathrm{span}\{|y\rangle : y \in D\}$ (where $\mathcal{X}_k = 1$ and $\mathcal{X}_{k+1..n-1} = 0$), conjugating by $H^{\otimes k}$ yields $2|s\rangle\langle s| - I$, agreeing identically with $G_D$.

Because $\widehat{P}_x, \widehat{C}_x, \widehat{L}, \widehat{V}_D, \widehat{G}_D$ (and the full-register $\mathrm{SWAP}_{\mathcal{X}, \mathcal{W}}$) agree with $P_x, C_x, L, V_D, G_D$ (and $\mathrm{SWAP}_{\mathcal{X}, \mathcal{W}}$) on every state reached from $|0\rangle$ in Lemmas 2.2 and 2.3, and every subroutine restores $\mathcal{E}$ to $|0^{2n+3}\rangle$ (in particular, $R_N$ completes before every $\mathcal{O}_f$ call inside $\widetilde{\mathcal{O}}_f$), the circuit produces the exact same state as $\mathcal{A}_{N, b}$ (tensored with $|0^{2n+3}\rangle_{\mathcal{E}}$) at the end of Phase 1, after every $O_P$ and $G_D$, at every oracle call (where $\mathcal{X} \otimes \mathcal{Y}$ lies strictly in $\mathbb{C}[N] \otimes \mathbb{C}[N]$), and before the final measurement. Counting elementary gates: each of the $r - 1$ Phase-1 blocks uses $2\widehat{P}_x + 2 R_N + \widehat{C}_x \le 2n + 2(101n + 20) + 14rb = 204n + 14rb + 40$ gates; each of the $t$ Grover iterations uses $4 R_N + 2\widehat{L} + 2\mathrm{SWAP} + Z_0 + \widehat{G}_D \le 4(101n + 20) + 18rb + 6n + (8n + 1) + (10n + 3) = 428n + 18rb + 84$ gates; and $\widehat{V}_D$ plus Phase 3's $\widehat{L}$ use at most $n + 9rb$ gates.

For the reduction to one- and two-qubit gates, let $\zeta := e^{i\pi/4}$ and $T_{\pi/8} := \mathrm{diag}(1, \zeta)$. On three qubits $(c_1, c_2, q)$, apply in order the $15$ gates
$$\begin{aligned}
&H(q),\ \mathrm{CNOT}(c_2; q),\ T_{\pi/8}^\dagger(q),\ \mathrm{CNOT}(c_1; q),\ T_{\pi/8}(q),\ \mathrm{CNOT}(c_2; q),\ T_{\pi/8}^\dagger(q),\ \mathrm{CNOT}(c_1; q), \\
&T_{\pi/8}(c_2),\ T_{\pi/8}(q),\ H(q),\ \mathrm{CNOT}(c_1; c_2),\ T_{\pi/8}(c_1),\ T_{\pi/8}^\dagger(c_2),\ \mathrm{CNOT}(c_1; c_2).
\end{aligned}$$
The last four gates act only on $(c_1, c_2)$ and commute with $H(q)$. Moving them before the second $H(q)$, the $13$ gates between the two $H(q)$ gates leave every computational basis state $|a, u, w\rangle$ ($a, u, w \in \{0, 1\}$) invariant (since $q$ visits $w \oplus u$, $w \oplus u \oplus a$, $w \oplus a$, $w$, and $c_2$ visits $a \oplus u$, $u$) and multiply it by $\zeta^{E(a, u, w)}$, where
$$E(a, u, w) = a + u + w - (a \oplus u) - (a \oplus w) - (u \oplus w) + (a \oplus u \oplus w).$$
Using $x \oplus y = x + y - 2xy$ and $a \oplus u \oplus w = a + u + w - 2(au + aw + uw) + 4auw$ gives $E(a, u, w) = 4auw$, so $\zeta^{E(a, u, w)} = (-1)^{auw}$. Conjugating $q$ by $H$ (using $H Z H = X$) therefore implements $\mathrm{Toff}(c_1, c_2; q)$ identically with zero ancillas and $15$ gates.

Finally, for $N \ge 2^{128}$, $b = \lceil \log_2 n \rceil \ge 7$ ($r = 2^b \ge 128$), and $\ell = \log_2 N \ge 128$, Lemma 3.4 with $c = 5$ and (3.8) give
$$\frac{S_{\mathrm{gate}}}{r} = b + \frac{5n}{r} + \frac{3}{r} \le \log_2 n + 5 + \frac{3}{128} < \log_2 \ell + 5 + \frac{1}{50} + \frac{3}{128} < \log_2 \ell + \frac{101}{20}.$$
By (3.7) and $\log_2 \ell \ge 7$, $T_N^2 S_{\mathrm{gate}} / (N \log_2 \ell) < 16(1 + 2^{-50})(1 + \frac{101}{140}) = \frac{3856}{140}(1 + 2^{-50}) < 28$ (since $3856 < 3920 = 28 \cdot 140$). Moreover, $g_1(x) := (\log_2 x + 101/20)/x$ is strictly decreasing on $[1, \infty)$ (as $1/\ln 2 < 2 < 101/20$), so for all $N \ge 2^{65536}$ ($\ell \ge 2^{16}$),
$$\frac{T_N^2 S_{\mathrm{gate}}}{N \log_2 N} < 16(1 + 2^{-50})\, g_1(2^{16}) = 16(1 + 2^{-50}) \cdot \frac{421}{1310720} = \frac{1}{108} \cdot \frac{45468}{81920}(1 + 2^{-50}) < \frac{1}{108}.$$

**Part 2 (uniform classical controller).** Assume $N \ge 2^{15}$ (so $n \ge 15$) and $1 \le b \le n - 2$. First note that for any integer $m \ge 0$, $m \le \sqrt{N/r} \iff m^2 \le N/r \iff m^2 \le \lfloor N/r \rfloor$, so $t = \lfloor \sqrt{q} \rfloor$ where $q := \lfloor N / 2^b \rfloor$ (obtained by dropping the lowest $b$ bits of $N$). Since $N \le 2^n$ and $b \ge 1$, we have $0 \le q \le 2^{n-1} < 2^n$. Put $h := \lceil n/2 \rceil$; since $n \ge 15$, $h + 1 < n$, so $2^{h+1} < 2^n$, while $q < 2^n \le 2^{2h} \le 2^{n+1} < 2^{n+2}$.

We also check $3\lceil \log_2(n + 3) \rceil \le n$ for all $n \ge 15$: let $p := \lceil \log_2(n + 3) \rceil \ge 5$. If $p = 5$, then $3p = 15 \le n$. If $p \ge 6$, then $2^{p-1} \ge 3p + 3$ by induction from $p = 6$ ($32 \ge 21$, and $2^p = 2 \cdot 2^{p-1} \ge 6p + 6 > 3(p+1) + 3$), so $n + 3 > 2^{p-1} \ge 3p + 3$, giving $n > 3p$. Thus six small counters in $\{0, \dots, n + 2\}$ occupy at most $6\lceil \log_2(n + 3) \rceil \le 2n$ bits.

Allocate: one $(n+1)$-bit register for $N$; four $n$-bit registers; two $(n+2)$-bit registers; and six $\lceil \log_2(n+3) \rceil$-bit counters (holding $n, b, k, i, j, j_0$, with $h$ computable as $(n+1) \gg 1$ in $j_0$). The total is at most $(n + 1) + 4n + 2(n + 2) + 2n = 9n + 5$ bits.
- *Computing $t$:* store $q, \mathrm{lo}, \mathrm{hi}, \mathrm{mid}$ in the four $n$-bit registers and $\mathrm{acc}, \mathrm{tmp}$ in the two $(n+2)$-bit registers. Initialize $\mathrm{lo} = 0$, $\mathrm{hi} = 2^h < 2^n$. While $\mathrm{lo} < \mathrm{hi}$, set $\mathrm{mid} = \lfloor (\mathrm{lo} + \mathrm{hi} + 1)/2 \rfloor$ (note $\mathrm{lo} + \mathrm{hi} + 1 \le 2^{h+1} < 2^n$, so the sum fits in $\mathrm{mid}$ before shifting right by $1$). Compute $\mathrm{mid}^2$ by shift-and-add: set $\mathrm{acc} = 0$, $\mathrm{tmp} = \mathrm{mid}$, and for $i = 0, \dots, h$, if $\mathrm{mid}_i = 1$ add $\mathrm{tmp}$ to $\mathrm{acc}$, and if $i < h$ double $\mathrm{tmp}$. Since $\mathrm{mid} \le 2^h$, we have $\mathrm{tmp} \le 2^{2h} \le 2^{n+1} < 2^{n+2}$ and $\mathrm{acc} \le \mathrm{mid}^2 \le 2^{n+1} < 2^{n+2}$ throughout. If $\mathrm{acc} \le q$ set $\mathrm{lo} = \mathrm{mid}$, else set $\mathrm{hi} = \mathrm{mid} - 1$. The invariant $\mathrm{lo}^2 \le q < (\mathrm{hi} + 1)^2$ holds initially and at every step, and $\mathrm{hi} - \mathrm{lo}$ strictly decreases, so the procedure terminates with $\mathrm{lo} = \lfloor \sqrt{q} \rfloor = t$. (Note that $n, k$, and $b = \lceil \log_2 n \rceil$ are likewise computed from $N$ by bit-scanning using the same counters and $O(1)$ control bits.)
- *Emitting the gates:* keep $N$ ($n+1$ bits) and $t$ (one $n$-bit register), and reuse the remaining three $n$-bit and two $(n+2)$-bit registers for $K = (N + 1) \bmod 2^n$, $K' = 2^n - N$ (when $N < 2^n$), the Grover counter $\ell_G \in \{0, \dots, t\}$ ($t < 2^n$), and the indices $x, z \in \{0, \dots, r - 1\}$ ($b < n$). Every qubit operand of every gate in part 1 is addressed directly by a register tag and at most two indices from $\{i, j, j_0, k, z\}$ (for instance $\mathcal{A}_{z, j}$), and every nested iteration and bit-serial addition/comparison uses only these registers plus $O(1)$ bits of finite-state control (carry, comparison, and phase/step flags).

Copying the final measured triple $(x_1, x_2, v) \in [N]^3$ into a separate classical buffer adds at most $3n$ bits. Hence $S_{\mathrm{tot}} \le 5n + r b + 3 + 12n + 5 + c_0 = r b + 17n + c_0 + 8 = r b + O(n)$ for an absolute constant $c_0$. For $b = \lceil \log_2 n \rceil$, $r \ge n$, so $S_{\mathrm{tot}} / r \le b + O(1) = \log_2 \log_2 N + O(1)$; combining with (3.7) gives $\limsup_{N \to \infty} T_N^2 S_{\mathrm{tot}} / (N \log_2 \log_2 N) \le 16$ and $T_N^2 S_{\mathrm{tot}} = o(N \log N)$. For $b$ as in Corollary 1.3(2), $r b \le n$, so $S_{\mathrm{tot}} = O(n) = O(\log N)$ while $T$ is unchanged. $\square$

---

## 5. Label Asymmetry and Lookup-Table Optimality (Proof of Proposition 1.5)

*Proof of Proposition 1.5.* **Part 1.** Fix $b \ge 1$, $r = 2^b \ge 2$, and $N \ge 4r > r$. Under the purified oracle of [1, Definition 2.5] on the uniform input state $|\mathsf{U}\rangle_{\mathcal{I}} = N^{-N/2} \sum_{f \in [N]^N} |f\rangle_{\mathcal{I}}$, the joint state at checkpoint $2$ (immediately before the third oracle call; note $T = 2r + 4t - 1 \ge 3$) is $|\Psi_2\rangle = N^{-N/2} \sum_{f \in [N]^N} |\psi_2^f\rangle_{\mathcal{H}} |f\rangle_{\mathcal{I}}$. Tracing out $\mathcal{H}$ gives
$$\rho_{\mathcal{I}}^2 = \frac{1}{N^N} \sum_{f, f' \in [N]^N} \langle \psi_2^{f'} | \psi_2^f \rangle\, |f\rangle\langle f'|.$$
With $V_\sigma |f\rangle = |\sigma \circ f\rangle$ as in [1, Eq. (13)], for any $\sigma \in \mathfrak{S}_N$ and $f, f' \in [N]^N$,
$$\langle \sigma \circ f | V_\sigma \rho_{\mathcal{I}}^2 V_\sigma^\dagger | \sigma \circ f' \rangle = \langle f | \rho_{\mathcal{I}}^2 | f' \rangle = \frac{1}{N^N} \langle \psi_2^{f'} | \psi_2^f \rangle, \qquad \langle \sigma \circ f | \rho_{\mathcal{I}}^2 | \sigma \circ f' \rangle = \frac{1}{N^N} \langle \psi_2^{\sigma \circ f'} | \psi_2^{\sigma \circ f} \rangle$$
(cf. [1, Fact 4.2]). By the $s = 1$ step of the induction in Lemma 2.2, after the first two oracle calls (block $B_1$) the state is $|0, 0, 0\rangle \otimes |A^{(1)}(f)\rangle_{\mathcal{A}}$, where $A^{(1)}(f)[z] = \mathbf{1}\{z = f(1) \bmod r\}$. In the canonical form (1.2), $|\psi_2^f\rangle = W_2 \bigl(|0, 0, 0\rangle \otimes |A^{(1)}(f)\rangle_{\mathcal{A}}\bigr)$ for an $f$-independent unitary $W_2$ (namely $P_2$ if $r \ge 4$, and $V_D$ if $r = 2$). By unitarity of $W_2$,
$$\langle \psi_2^{f'} | \psi_2^f \rangle = \langle A^{(1)}(f') | A^{(1)}(f) \rangle = \mathbf{1}\{f(1) \equiv f'(1) \pmod r\}.$$
Since $2 \le r < N$, the elements $0, 1, r \in [N]$ are pairwise distinct. Choose $f, f' \in [N]^N$ with $f(1) = 0$ and $f'(1) = r$ (and, say, $0$ elsewhere), and let $\sigma = (0\ 1) \in \mathfrak{S}_N$. Then $f(1) \equiv 0 \equiv f'(1) \pmod r$, so $\langle \psi_2^{f'} | \psi_2^f \rangle = 1$, whereas $(\sigma \circ f)(1) = 1$ and $(\sigma \circ f')(1) = r \equiv 0 \not\equiv 1 \pmod r$, so $\langle \psi_2^{\sigma \circ f'} | \psi_2^{\sigma \circ f} \rangle = 0$. Therefore $V_\sigma \rho_{\mathcal{I}}^2 V_\sigma^\dagger \neq \rho_{\mathcal{I}}^2$, so $\mathcal{A}_{N, b}$ is not $\mathfrak{S}_N$-symmetric.

For the symmetrization lower bound, if $\mathcal{A}_N$ ($N \ge 2^{128}$) is converted into a label-symmetric $(T'_N, S'_N)$ algorithm outputting a collision triple $(x_1, x_2, v)$ with $x_1 < x_2$ and $f(x_1) = f(x_2) = v$ with probability $\ge 2/3$, then [1, Theorem 4.19] gives $(T'_N)^2 S'_N \ge N \log_2 N / 108$, while Corollary 1.2(1) gives $T_N^2 S_N < 23\, N \log_2 \log_2 N$. Dividing yields $(T'_N)^2 S'_N / (T_N^2 S_N) > \frac{1}{2484} \frac{\log_2 N}{\log_2 \log_2 N} = \Omega(\log N / \log \log N)$.

**Part 2.** If $r > N$, the set $\{v \in [N] : \exists\, j,\ f(g_j(v)) = v\}$ has size at most $N < r$, so the probability in (1.10) is $0 \le 2^S d^r / r!$. Assume $1 \le r \le N$. Fix a single tuple $g = (g_1, \dots, g_d) \in \mathcal{G}$, a subset $V \subseteq [N]$ of size $r$, and a choice of indices $(j_v)_{v \in V} \in \{1, \dots, d\}^V$. Consider the event $E := \{f(g_{j_v}(v)) = v \text{ for all } v \in V\}$. If $g_{j_v}(v) = g_{j_{v'}}(v')$ for two distinct $v, v' \in V$, then $E = \emptyset$ because $f$ is single-valued, so $\Pr(E) = 0$. Otherwise, the $r$ inputs $(g_{j_v}(v))_{v \in V}$ are pairwise distinct, so the values $(f(g_{j_v}(v)))_{v \in V}$ are independent and uniform on $[N]$, giving $\Pr(E) = N^{-r}$. Taking a union bound over all $d^r$ choices of $(j_v)_{v \in V}$, all $\binom{N}{r}$ subsets $V \subseteq [N]$ of size $r$, and all $|\mathcal{G}| \le 2^S$ tuples $g \in \mathcal{G}$ yields
$$\Pr\!\Bigl(\exists\, g \in \mathcal{G} : \bigl|\{v \in [N] : \exists\, j,\ f(g_j(v)) = v\}\bigr| \ge r\Bigr) \le 2^S \binom{N}{r} d^r N^{-r} = \frac{2^S d^r}{r!} \prod_{i=0}^{r-1} \frac{N - i}{N} \le \frac{2^S d^r}{r!},$$
proving (1.10).

For $d = 1$, since $e^r = \sum_{j=0}^\infty r^j / j! \ge r^r / r!$, we have $r! \ge (r/e)^r$, so $2^S / r! \le 2^{S - r \log_2(r/e)} \le 2^{-2} = 1/4$ whenever $r \log_2(r/e) \ge S + 2$. Now assume $S \ge 256$ and $r \ge 4S / u$, where $u := \log_2 S \ge 8$. The function $\psi(x) := x/2 - \log_2 x$ satisfies $\psi(8) = 4 - 3 = 1 > 0$ and $\psi'(x) = \frac{1}{2} - \frac{1}{x \ln 2} > \frac{1}{2} - \frac{2}{8} = \frac{1}{4} > 0$ for all $x \ge 8$ (using $1/\ln 2 < 2$), so $\log_2 u < u/2$. Since $e < 4$ by (3.1), $r/e \ge (4/e)(S/u) > S/u$, whence $\log_2(r/e) > u - \log_2 u > u/2$ and $r \log_2(r/e) > (4S/u)(u/2) = 2S \ge S + 2$. $\square$

---

## 6. Role of the Verification Script

Every theorem, corollary, proposition, and lemma above is proved analytically without computer assistance. The standalone script `verify.py` (using exact `fractions.Fraction`, exact arithmetic in $\mathbb{Q}[\sqrt{2}]$ and $\mathbb{Z}[\zeta_8]$, and certified `python-flint` `arb` interval arithmetic) serves as an independent check of:
1. every rational and transcendental inequality in Sections 3–5 (including (3.1)–(3.4), Lemma 3.1, Lemma 3.2, Theorem 1.1, Lemmas 3.3–3.4, Corollaries 1.2–1.3, Proposition 1.4, and Proposition 1.5(2));
2. exact truth-table, clean-ancilla restoration, and gate-count checks for $\mathrm{MCX}_m$ ($m \le 6$, exhaustive), $\mathrm{EQ}_m$ ($m \le 5$, exhaustive), $\mathrm{CARRY}_n$ and $\mathrm{ADDXOR}_n$ ($n \le 4$ exhaustive over all $(K, y, s)$; $n = 5$ over all $(K, y)$ and $s \in \{0, 19, 31\}$), $\mathrm{INRANGE}_N$ and $R_N$ (all $1 \le N \le 64$, with $n = \max(1, \lceil \log_2 N \rceil)$, all $y \in \{0, \dots, 2^n - 1\}$), $\widehat{C}_x$ and $\widehat{L}$ ($b \in \{1, 2\}$ exhaustive over all $2^{rb}$ table states; $b = 3$ over all target-slot values and shifted-table states), $Z_0$ ($n \le 6$, exhaustive), and the exact $15$-gate $\mathrm{Toffoli}$ identity in $\mathbb{Z}[\zeta_8]$;
3. exact gate-by-gate statevector simulation in $\mathbb{Q}[\sqrt{2}]$ of the full elementary-gate circuit of $\mathcal{A}_{N, b}$ on all $5n + r b + 3$ qubits for $(N, b) \in \{(8, 1), (9, 1), (13, 1), (16, 2), (19, 2), (25, 2), (32, 3), (37, 3)\}$ (covering $K = 0$, $K = 1$, $K = M$, empty-bucket $f(0)$ hits, shadowed $f(0)$, $t = 0$, strict $[N] \times [N]$ domain checking at every oracle call, and the one-based conjugation $\iota$ of Remark 1.6);
4. exhaustive simulation of $\mathcal{A}_N^{\mathrm{ex}}$ over all $N^N$ functions for $N \in \{3, 4, 5\}$;
5. exact moments of $m$ and $K$ (exhaustively for small $(N, r)$ and in exact rational arithmetic at $(N, b) \in \{(32768, 7), (32769, 7), (65535, 7), (65536, 8)\}$), plus certified `arb` lower bounds on the true success probability at the boundary cases $(32768, 7)$ and $(65535, 7)$ (both exceeding $0.95$, versus the proved bound $3/4$);
6. the checkpoint-$2$ Gram-matrix witness of Proposition 1.5(1) and exhaustive checks of (1.10) over all $N^N$ functions for $N \in \{3, 4, 5\}$ on deterministic families with $d \in \{1, 2\}$ and $S \in \{0, 2\}$;
7. the Phase-0 binary-search controller for $t = \lfloor \sqrt{\lfloor N/2^b \rfloor} \rfloor$ (including all register bit-width bounds) and the tradeoff ratios at $N = 2^m$ and $2^m + 1$ for $m \in \{128, 256, 1024, 4096, 16384, 32768, 65536\}$, confirming in particular that $T_N^2 S_N / (N \log_2 N) < 1/108$ at $m = 32768, 65536$ and $T_N^2 S_{\mathrm{gate}} / (N \log_2 N) < 1/108$ at $m = 65536$.

---

## 7. Relation to Earlier Work

- **BHT algorithm [4] and multiple-collision upper bounds [6].** Brassard, Høyer, and Tapp [4, Theorem 1] store a table of $k$ input–output pairs $(x, F(x))$ (taking a pair as the unit of space) and run Grover search in $O(k + \sqrt{N/k})$ expected queries. Measured in bits/qubits for $f : [N] \to [N]$, storing $r$ full pairs costs $S = \Theta(r \log N)$, yielding $T^2 S = O(N \log N)$ for $1 \le r \le N^{1/3}$ and $T = O(\sqrt{N})$ at $S = O(\log N)$ (see also [1, Section 1] and [6, Proposition 6.6], which states $T = \widetilde{O}(K\sqrt{N/S})$ hiding polylogarithmic factors). Our algorithm replaces the $\Theta(\log N)$-bit stored labels by $b = \log_2 r$-bit bucket addressing ($f(x) \bmod r$) and $b$-bit prefix indices $x \in \{1, \dots, r-1\}$, re-querying $f(x)$ inside the Grover oracle to verify equality. This cuts the table from $\Theta(r \log N)$ to $r \log_2 r$ qubits while multiplying the query count per iteration by only a constant factor ($4$ queries), reducing $T^2 S$ from $O(N \log N)$ to $O(N \log S)$ for $\Omega(\log N) \le S \le O(N^{1/3} \log N)$ and to $O(N \log \log N)$ at $S = \Theta(\log N)$ (or $S = \Theta(\log N \log \log N)$).
- **Label-symmetric lower bounds [1, 2].** Magniez and Zur [1, Theorem 4.19] prove $T = \Omega(N^{1/3})$ and $T^2 S \ge N \log_2 N / 108 = \Omega(N \log N)$ for every label-symmetric quantum algorithm on uniformly random $f : [M] \to [N]$ ($N \ge 9$), and ask in [1, Section 1.4] whether removing label symmetry (for example via a space-preserving symmetrization) extends this tradeoff to all algorithms. Ding and Zhandry [2, Theorem 4.2, Corollary 4.6] give an alternative proof of the quantum label-symmetric bound $T^2 S = \Omega(N \log N)$ and prove $TS = \Omega(N \log N)$ for label-symmetric deterministic classical algorithms [2, Theorem 5.3]. Because reducing $f(x)$ modulo $r$ breaks $\mathfrak{S}_N$-invariance (Proposition 1.5(1)), our algorithm separates unrestricted from label-symmetric quantum collision finding by a factor of $\Omega(\log N / \log \log N)$ in $T^2 S$, and shows that the $\log N$ factor in [1, Theorem 4.19] cannot be transferred unconditionally to unrestricted algorithms.
- **Unrestricted lower bounds [3, 5, 6, 7].** Zhandry [5, Theorems 1.1 and 3.1] proves the space-unbounded lower bound $T = \Omega(N^{1/3})$; Hamoudi and Magniez [6, Theorem 6.1] prove $T^3 S = \Omega(K^3 N)$ for $K$ disjoint collisions; and Aaronson [7, Problem 3] poses the general quantum query–space tradeoff for collision finding and element distinctness. Very recently, Ding, Dong, Liu, Wu, Yang, and Zhandry [3, Theorem 1.1] proved the first unrestricted tradeoff beyond $T = \Omega(N^{1/3})$, namely success probability at most $C T^{5/2} S / N$ (so $T^{5/2} S = \Omega(N)$), and discuss the conjectured $T^2 S = \widetilde{\Omega}(N)$ bound in [3, Section 6]. Our upper bound $T^2 S = O(N \log S)$ (with $T = \Omega(N^{1/3})$) is completely consistent with both $T^{5/2} S = \Omega(N)$ and $T^2 S = \Omega(N)$ (indeed, at $S = \Theta(\log N)$ we have $T^{5/2} S = \Theta(N^{5/4} (\log \log N)^{5/4} (\log N)^{-1/4}) \gg N$). Whether $T^2 S = \Omega(N \log S)$ or $T^2 S = \Omega(N)$ holds for all unrestricted quantum algorithms remains open, as does whether $T^2 S = \Omega(N \log N)$ holds when $S = N^{\Omega(1)}$.
- **What is new here.** The residue-bucketed purely unitary algorithm $\mathcal{A}_{N, b}$, its exact zero-ancilla-leakage elementary-gate realization and uniform-controller accounting, the resulting bounds $T^2 S = O(N \log S)$, $T^2 S = O(N \log \log N)$, and $T = O(\sqrt{N \log \log N / \log N})$ at $S \le 4\lceil \log_2 N \rceil$, the explicit separation from [1, Theorem 4.19], and the lookup-table bound (1.10) are proved here from scratch. We searched arXiv, IACR ePrint, Zenodo, QIQCOP Zoo, and the Physics Commons issue tracker (23 December 2026), and inspected [1]–[7]; none of these states the $T^2 S = O(N \log S)$ or $T^2 S = O(N \log \log N)$ bound or notes that it refutes $T^2 S = \Omega(N \log N)$. (The classical idea of indexing a hash table by a short residue and storing only a prefix index is elementary and standard; the point here is its application inside a reversible, space-bounded BHT–Grover circuit, where it strictly beats the label-symmetric $\Omega(N \log N)$ barrier.)

---

## References

1. F. Magniez and S. Zur, *Tight Time-Space Lower Bounds for Collision Finding and Element Distinctness under Label Symmetry*, arXiv:2609.10808v2 (submitted 9 September 2026, revised 2 October 2026).
2. M. Ding and M. Zhandry, *Compressed Oracle Duality: A simple framework for knowing what quantum adversaries know*, arXiv:2611.00609v1 (submitted 31 October 2026).
3. M. Ding, F. Dong, Q. Liu, K. Wu, T.-Y. Yang, and M. Zhandry, *Fast Quantum Algorithms for Collision Finding Require Exponential Memory*, arXiv:2612.37740v1 (submitted 22 December 2026).
4. G. Brassard, P. Høyer, and A. Tapp, *Quantum Algorithm for the Collision Problem*, arXiv:quant-ph/9705002v1 (submitted 1 May 1997).
5. M. Zhandry, *A Note on the Quantum Collision and Set Equality Problems*, arXiv:1312.1027v3 (submitted 4 December 2013, revised 11 December 2013).
6. Y. Hamoudi and F. Magniez, *Quantum Time-Space Tradeoff for Finding Multiple Collision Pairs*, arXiv:2002.08944v5 (submitted 20 February 2020, revised 16 March 2023).
7. S. Aaronson, *Open Problems Related to Quantum Query Complexity*, arXiv:2109.06917v1 (submitted 14 September 2021).

