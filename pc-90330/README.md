# PC-90330: Unrestricted Quantum Collision Finding with $T^2 S = O(N \log \log N)$

**Problem:** PC-90330 (Physics Commons issue #3038) — *Does every unrestricted quantum collision-finding algorithm satisfy the time–space tradeoff $T^2 S = \Omega(N \log N)$?*

**Result:** **No** (complete negative answer to the question as posed). Removing the label-symmetry restriction does not preserve $T^2 S = \Omega(N \log N)$. We give an explicit, purely unitary, label-asymmetric family of quantum query algorithms $(\mathcal{A}_N)_{N \ge 3}$ (no intermediate measurements, no resets, no discarded ancillas, no classical randomness, and no inverse or controlled oracle calls) that outputs a triple $(x_1, x_2, v) \in [N]^3$ with $x_1 < x_2$ and $f(x_1) = f(x_2) = v$ with probability strictly greater than $3/4$ (hence at least $2/3$) on uniformly random $f : [N] \to [N]$, achieving (with $n = \lceil \log_2 N \rceil$):

- $T_N^2 S_N < 23\, N \log_2 \log_2 N$ for all $N \ge 2^{128}$, with $\limsup_{N \to \infty} T_N^2 S_N / (N \log_2 \log_2 N) \le 16$, hence $T_N^2 S_N = O(N \log \log N) = o(N \log N)$ (Corollary 1.2).
- $T_N^2 S_N < \frac{N \log_2 N}{108}$ for all $N \ge 2^{32768}$, strictly below the explicit label-symmetric lower bound of Magniez and Zur (arXiv:2609.10808v2, Theorem 4.19).
- For every $N \ge 2^{1024}$ and every integer space budget $4n \le S_{\max} \le \frac{1}{3} N^{1/3} \log_2 N$: $S \le S_{\max}$, $T < 17\sqrt{N \log_2 S_{\max} / S_{\max}}$, and $T^2 S < 288\, N \log_2 S_{\max}$; in particular, at $S_{\max} = 4n$, $S \le 4\lceil \log_2 N \rceil$ and $T < 6\sqrt{N \log_2 \log_2 N / \log_2 N} = o(\sqrt{N})$ (Corollary 1.3).
- Exact compilation over $\{H, X, Z, \mathrm{CNOT}, \mathrm{Toffoli}\}$ (and over one- and two-qubit Clifford+$T_{\pi/8}$ gates) using $2n + 3$ clean ancilla qubits ($S_{\mathrm{gate}} = 5n + r b + 3$, giving $T_N^2 S_{\mathrm{gate}} < 28\, N \log_2 \log_2 N$ for $N \ge 2^{128}$ and $< N \log_2 N / 108$ for $N \ge 2^{65536}$), plus $O(n)$ bits for a uniform classical controller (Proposition 1.4).
- Explicit checkpoint-$2$ failure of $\mathfrak{S}_N$-symmetry and a matching $O(S / \log S)$ ceiling on the number of image values covered by any $S$-bit single-candidate lookup table (Proposition 1.5).

**What remains open:** The coarser conjectures $T^2 S = \Omega(N)$, $T^2 S = \Omega(N \log S)$, and $T^2 S = \widetilde{\Omega}(N)$ remain open (the strongest known unrestricted lower bound is $T^{5/2} S = \Omega(N)$ of arXiv:2612.37740v1, Theorem 1.1), as does $T^2 S = \Omega(N \log N)$ in the polynomial-space regime $S = N^{\Omega(1)}$. Also, $T$ counts oracle queries as in PC-90330; without quantum random-access memory, the elementary-gate count per Grover iteration is $O(n + r b)$.

## Method

For $r = 2^b$, Phase 1 queries the prefix $\{1, \dots, r-1\}$ and reversibly stores, in a table $\mathcal{A}$ of $r$ buckets of $b$ qubits each indexed by the residue $f(x) \bmod r$, the smallest $x \in \{1, \dots, r-1\}$ landing in each bucket (leaving $0$ in empty buckets, which also covers $f(0)$ when its bucket is otherwise empty). This uses $r b = r \log_2 r$ qubits instead of $\Theta(r \log N)$, and the inverse oracle is realized by conjugating $\mathcal{O}_f$ with modular negation $R_N$. Phase 2 runs $t = \lfloor \sqrt{N/r} \rfloor$ Grover iterations over the disjoint power-of-two block $D = \{2^k, \dots, 2^{k+1}-1\}$ ($k = \lfloor \log_2 N \rfloor - 1$), checking each $y \in D$ in $4$ calls to $\mathcal{O}_f$ by querying $f(y)$, looking up $x = A[f(y) \bmod r]$, and comparing against $f(x)$ before uncomputing. Because $2\sqrt{1 - e^{-1}} \approx 1.590$ is within $0.021$ of $\pi/2$ and the marked count $K$ concentrates around $(M/N)(1 - e^{-1})r$ by negative correlation of empty-bucket indicators and the law of total variance, a single fixed-length Grover run succeeds with probability $> 3/4$ for all $b \ge 7$ and $N \ge 256 r$.

The proof is purely analytic and self-contained; `verify.py` is an independent check and is not required to complete any proof step.

## Files

- `PROOF.md` — full self-contained proof, scope, relation to earlier work, and references.
- `verify.py` — standalone exact (`fractions.Fraction`, $\mathbb{Q}[\sqrt{2}]$, $\mathbb{Z}[\zeta_8]$) and certified-interval (`python-flint` `arb`) verification script (no floating-point literals, no `assert`, no file I/O, no randomness).
- `check_output.txt` — verbatim stdout of the official `verify.py` run on the final files.
- `log.md` — dated UTC work log, including discarded attempts and prior-art checks.
- `README.md` — this file.

## How to Run

Requires Python 3 (tested on Python 3.13.18) and `python-flint` (tested on 0.9.0):

```bash
python -W error -I -B -O verify.py --selftest
```

Optional flag: `--prec <bits>` (integer in `[64, 4096]`, default `192`). Exits with code `0` and prints `VERIFIED` on success, code `1` and `NOT VERIFIED` on a failed check, and code `2` on invalid arguments.

## Sources

1. F. Magniez and S. Zur, *Tight Time-Space Lower Bounds for Collision Finding and Element Distinctness under Label Symmetry*, arXiv:2609.10808v2 (2026).
2. M. Ding and M. Zhandry, *Compressed Oracle Duality: A simple framework for knowing what quantum adversaries know*, arXiv:2611.00609v1 (2026).
3. M. Ding, F. Dong, Q. Liu, K. Wu, T.-Y. Yang, and M. Zhandry, *Fast Quantum Algorithms for Collision Finding Require Exponential Memory*, arXiv:2612.37740v1 (2026).
4. G. Brassard, P. Høyer, and A. Tapp, *Quantum Algorithm for the Collision Problem*, arXiv:quant-ph/9705002v1 (1997).
5. M. Zhandry, *A Note on the Quantum Collision and Set Equality Problems*, arXiv:1312.1027v3 (2013).
6. Y. Hamoudi and F. Magniez, *Quantum Time-Space Tradeoff for Finding Multiple Collision Pairs*, arXiv:2002.08944v5 (2023).
7. S. Aaronson, *Open Problems Related to Quantum Query Complexity*, arXiv:2109.06917v1 (2021).
