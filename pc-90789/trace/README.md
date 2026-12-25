# Working record for PC-90789 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 10:16 | 2026-12-24 11:32 | 241 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 11:24 | 2026-12-24 11:33 | 56 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (30): the step the session was working on, as it described it
- `note` (4): text the session wrote about its work
- `command` (74): shell command, with a short title
- `output` (74): printed result of the command before it
- `output of background command` (15): printed result of a command that ran longer
- `write file` (49): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (18): a change of a file
- `read file` (33): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 5 of the 181 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 10:16 | solver | Reading PC-90789 problem statement and prior spin-wave proofs |
| 12-24 10:16 | solver | Verifying Hamiltonian SOS decomposition and HP-free LSW lower bound |
| 12-24 10:20 | solver | Testing whether pyrochlore XY Hamiltonian admits reflection positivity |
| 12-24 10:22 | solver | Fetching and inspecting primary literature references for order-by-disorder methods |
| 12-24 10:24 | solver | Analyzing zero-point energy landscape F(alpha, phi) across j_a in (0, 4) |
| 12-24 10:26 | solver | Testing exact algebraic moment expansion of Tr((I - Z)^{1/2}) for phi-selection |
| 12-24 10:27 | solver | Computing exact characteristic polynomial P(t; X, Y, Z; alpha, phi) in SymPy |
| 12-24 10:30 | solver | Testing whether d/d(e3) Q_6(s; X, Y, Z; e2, e3) <= 0 universally on [-1,1]^3 x [3,inf) x (-1,2] |
| 12-24 10:32 | solver | Inspecting algebraic structure of Q_6(s; X, Y, Z; e2, e3) and its derivative in e3 |
| 12-24 10:34 | solver | Testing 3rd-order stochastic dominance and spectral structure of the 24 eigenvalues |
| 12-24 10:35 | solver | Analyzing Hadamard form of 3Y and exact polynomial factorization of Q_6 |
| 12-24 10:36 | solver | Testing near-singular corner asymptotics and moment series convergence for Theorem 2 |
| 12-24 10:38 | solver | Benchmarking exact moment convergence and corner analytic bounds for Theorem 2 |
| 12-24 10:39 | solver | Verifying exact PSD domain D in (u, s) plane for our 5-line corner bound |
| 12-24 10:40 | solver | Computing exact moment tail bounds and truncation degree M for Theorem 2 |
| 12-24 10:41 | solver | Computing exact rigorous moment tail bounds at M=30..100 for Theorem 2 |
| 12-24 10:43 | solver | Designing exact truncation M and analytic tail bounds for Theorem 2 certification |
| 12-24 10:44 | solver | Testing exact 2-line telescoping tail bound using mu_M(alpha, phi) directly |
| 12-24 10:46 | solver | Checking exact small-alpha analytic bound to see if all j_a > 0 is equally clean |
| 12-24 10:47 | solver | Prototyping certified flint.arb proof of Theorem 2 on all j_a in (0, 1] |
| 12-24 10:48 | solver | Running end-to-end certified flint.arb proof of Theorem 2 for all j_a in (0, 1] |
| 12-24 10:50 | solver | Testing corrected rigorous d2F tail bound and K=M/2+1 exact speedup |
| 12-24 10:55 | solver | Verifying real-space Fejér open-box HP-free LSW SOS bound numerically |
| 12-24 10:57 | solver | Writing certified verification script release_v1/verify.py |
| 12-24 11:24 | reviewer | Inspecting PC-90789 v1 files and running integrity checks |
| 12-24 11:25 | reviewer | Running static audits, citation checks, and reading PROOF.md line-by-line |
| 12-24 11:25 | reviewer | Running independent numerical audits and verify.py mutation tests |
| 12-24 11:28 | reviewer | Writing hostile worker audit report and posting verdict |
| 12-24 11:33 | reviewer | Auditing PC-90789 v2 diffs, SHA-256, and verify.py |
| 12-24 11:33 | reviewer | Writing PC-90789 v2 ACCEPT report and posting verdict |
