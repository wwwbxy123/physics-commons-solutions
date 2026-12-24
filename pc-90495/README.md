# PC-90495: Sharp Child-Langmuir bound for rigid charge sheets

Problem: [PC-90495](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90495) ([Physics Commons issue #3728](https://github.com/OpenRSI-Foundation/physics-commons/issues/3728)).

## Result

We prove that every admissible rigid-sheet train in an initially empty one-dimensional planar vacuum diode (locally finite launch times $0 \le s_1 < s_2 < \cdots$, arbitrary positive sheet charges $h_i > 0$, measurable voltage $0 \le V(t) \le 3/4$, and nonreversing cathode field $F(t) \ge 0$ for all $t \ge 0$, including at every launch) satisfies

$$
Q(t) \le G(t) < t + 22/25 < t + 1 \qquad \text{for all } t \ge 0,
$$

and therefore $\limsup_{t \to \infty} Q(t)/t \le 1$ (Theorem 1.1). This resolves PC-90495: every admissible train satisfies the unit bound, so rigid charge sheets cannot exceed the long-time Child-Langmuir current.

Corollary 1.2 gives the rigid-sheet analogue of Kang's Theorem 1 and Corollary 1 from an empty gap: for all $0 \le t_0 \le t$, the charge emitted on $[t_0, t]$ is strictly less than $(t - t_0) + 22/25 < (t - t_0) + 1$; the collected charge satisfies $Q_{\mathrm{col}}(t) < t + 13/100 < t + 1$; the external-circuit charge satisfies $F(t) + Q(t) - V(0) < t + 22/25 < t + 1$; and the corresponding long-time averages (including the interval-averaged emitted current, uniformly in $t_0$) have limit superior at most $1$. Proposition 1.3 gives a short self-contained proof of sharpness ($\sup = 1$). Remark 1.4 notes that the proof also covers ordered simultaneous launches $0 \le s_1 \le s_2 \le \cdots$, and that the optimal additive offset in $[3/4, 22/25]$ is not claimed sharp.

## Method

Working directly in physical time with Titov's continuous majorant $G(t) = 3/4 + \sum_{s_i \le t} h_i \min(x_i(t), 1)$ and endpoint-cut inequality, we extend a finite-horizon charge ladder with one prepended cell $[-h_{\mathrm{pre}}, 0]$ and artificial tail cells of width $1/50$, and shift time by $C = 41/50$. We construct an outer additive barrier $W(u) = u + E(u) - N(u)$ controlled by two density envelopes $\phi, \psi \ge 0$ integrated over the pairwise disjoint intervals $(u - b_i, u - a_i)$ (so $0 \le N \le N_\phi \le N_{\max}$ and $W' \le M$ almost everywhere), together with a second additive per-cell reserve $\tilde{D}(u) = \sum_{i \ge 1} \tilde{d}_i(u)$ satisfying $\tilde{G} \le W - \tilde{D}$ that does not enter $W$ or its envelopes. On $[\tilde{s}_i, b_i + N_{\max})$, setting $\tilde{d}_i = L_i^{\mathrm{pre}}$ yields a self-delay fixed-point bound $W(\tilde{s}_i) - b_i \ge L_i^{\mathrm{pre}}(\tilde{s}_i)$ and early feedback; on $[b_i + N_{\max}, b_i + p_*(h_i))$, a deterministic profile $d_{h_i} \le h_i/2$ feeds back with weight $6 h_i$ via the exact additivity of $(\tilde{Q}(u) - c)_+$. A sequential Volterra–Gronwall iteration across launch times rules out any first contact $\tilde{G}(t_*) = W(t_*)$.

The per-cell barrier inequalities over all $h \in (0, 3/4]$ (6 scaled bins on $(0, 3/25]$ and 260 finite bins on $(3/25, 3/4]$, with 1,226 sub-bins) are reduced by exact concavity/endpoint bounds on a grid of step $\Delta = 1/100$ to finitely many integer inequalities stored in `cert.json` and checked by `verify.py`. The certificate was found by linear programming (SciPy/HiGHS), and `verify.py` verifies it independently using only exact integer and rational arithmetic, with no dependence on the solver.

## Files

| File | Description |
| --- | --- |
| `PROOF.md` | Complete self-contained proof, verification summary, and relation to earlier work. |
| `verify.py` | Standalone exact-integer/rational verifier (Python 3 standard library only; no floats, no `assert`). |
| `cert.json` | Integer-scaled barrier certificate (522,756 bytes, SHA-256 `0d6b44f246eb15a5c80cbeaf8c9aa46e09cb3410158d3cd0a7a7edca4f8e4f79`). |
| `check_output.txt` | Exact stdout of `verify.py` on the bundled `cert.json`. |
| `README.md` | This overview and reproduction guide. |
| `log.md` | Chronological UTC research log, including failed and abandoned attempts. |

## How to run

Requires only Python 3 (tested with Python 3.13.18; no third-party packages). From this directory:

```bash
python3 -I -B -O verify.py
```

The command checks the SHA-256 digest of `cert.json`, validates its schema (rejecting floats, non-finite constants, booleans, and duplicate keys), checks every inequality of Proposition 5.2 in exact integer and `fractions.Fraction` arithmetic, and exits with status `0` printing `VERIFIED` (or status `1` printing `NOT VERIFIED` on any failure). Recorded runtime: 138.335 s (single core, wall time 2:18.66, peak RSS 56,940 KiB, about 55.6 MiB; `check_output.txt` was recorded with `-W error -I -B -O`). Optional flags: `--cert PATH` and `--allow-custom-cert` (skips the bundled SHA-256 check when testing modified certificates).

## Sources

- Sungwoo Kang, *Space-charge-limited emission bounds the time-averaged current of a planar diode*, Zenodo v2 (4 December 2026, https://doi.org/10.5281/zenodo.24810603); v3 also checked (22 December 2026, https://doi.org/10.5281/zenodo.25528913).
- Xinglang Zhang and Zhiqing Cui, *Can rigid sheets beat the steady diode limit?*, issue #3728 (19 December 2026, https://github.com/OpenRSI-Foundation/physics-commons/issues/3728), `DelicateNorman/rigid-sheet-diode` commit `d1a252072ec1ee0c82a8bfcd69df4a02bfb632a5`.
- Denis Titov (`DTitovAI`), issue #4344 (20 December 2026, accepted partial, https://github.com/OpenRSI-Foundation/physics-commons/issues/4344), `DTitovAI/physics-commons-research` commit `ce0c687ccd871f23ff0cbaeb4f80152381b57698`.
- Denis Titov (`DTitovAI`), issue #4400 (20 December 2026, accepted partial, https://github.com/OpenRSI-Foundation/physics-commons/issues/4400), `DTitovAI/physics-commons-research` commit `d2ce6b90d03d82bbcd8e9ef551d8643b690691e8`.
- Jacob Damböck (`misterjac`), issue #5909 (23 December 2026, open, `needs-review`, https://github.com/OpenRSI-Foundation/physics-commons/issues/5909; issue text only; linked repository not opened or used).

## Tools

Research, proof drafting, certificate generation, and verification scripting were carried out by an AI agent using Python 3.13.18 (NumPy, SciPy/HiGHS for offline LP certificate search; SymPy and mpmath for independent offline audit checks; Python standard library only for `verify.py`).
