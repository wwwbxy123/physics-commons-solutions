# Working record for PC-90834 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 04:43 | 2026-12-25 07:44 | 297 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-25 07:25 | 2026-12-25 07:49 | 59 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (63): the step the session was working on, as it described it
- `note` (4): text the session wrote about its work
- `command` (83): shell command, with a short title
- `output` (83): printed result of the command before it
- `output of background command` (19): printed result of a command that ran longer
- `write file` (31): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (12): a change of a file
- `read file` (42): a file that was read (name only)
- `web search` (19): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 12 of the 200 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 04:43 | solver | Reading PC-90834 problem statement and rules |
| 12-25 04:44 | solver | Checking issue #6880 comments and reading paper [1] |
| 12-25 04:46 | solver | Downloading Crawford-De Roeck (2018) and searching literature on non-reversible Glauber dynamics |
| 12-25 04:47 | solver | Searching literature for non-reversible phase coexistence and uniqueness techniques |
| 12-25 04:48 | solver | Checking if phase coexistence is known for two-temperature or non-reversible Ising Glauber dynamics |
| 12-25 04:50 | solver | Checking recent 2019-2026 literature for non-reversible Peierls or coexistence breakthroughs |
| 12-25 04:51 | solver | Testing exact finite-block contraction on one-way bonds below Tc |
| 12-25 04:53 | solver | Computing exact continuous-time Wasserstein contraction on one-way bonds and 2x2 blocks below Tc |
| 12-25 04:55 | solver | Testing exact continuous-time and finite-time contraction thresholds on one-way blocks below Tc |
| 12-25 04:57 | solver | Testing exact continuous-time path-coupling contraction on 2x2 one-way blocks below Tc |
| 12-25 04:58 | solver | Testing coupling coalescence of p=1 and p<1 dynamics below Tc on Z^2 |
| 12-25 04:59 | solver | Testing expected Hamming distance E_0(tau) from a single spin flip under anti-synchronized coupling |
| 12-25 05:02 | solver | Testing local Lyapunov functionals and finite-box E_0(tau) below Tc at p=1 |
| 12-25 05:03 | solver | Testing exact linear and local-field Lyapunov functionals below Tc for one-way lattices |
| 12-25 05:04 | solver | Diagnosing the exact contraction mechanism below Tc at p=1 |
| 12-25 05:05 | solver | Checking exact critical temperature of the set-valued dominating process on one-way Z^2 |
| 12-25 05:09 | solver | Checking Maes-Shlosman (1993) finite-box ergodicity criterion and Dobrushin-Shlosman for IPS |
| 12-25 05:09 | solver | Testing exact Bellman/HJB contraction on 5-site diamond and 2x2 block below Tc |
| 12-25 05:10 | solver | Testing exact 3x3 HJB value iteration on one-way square below Tc |
| 12-25 05:12 | solver | Testing exact signed-cancellation / Maes-Shlosman finite-time influence on 2x2 and 3x3 blocks below Tc |
| 12-25 05:14 | solver | Testing optimal continuous-time Markovian coupling on 2x2 block and integral lower bound on 3x3 block |
| 12-25 05:16 | solver | Testing 3x3 marginal-TV integral LB and fixed-boundary vs adversarial-boundary gap below Tc |
| 12-25 05:17 | solver | Diagnosing the gap between 1.337 and 0.681 on the 3x3 one-way square |
| 12-25 05:21 | solver | Checking exact 3x3 cross-coupling threshold temperature and all 6 gauge classes |
| 12-25 05:27 | solver | Testing adversarial h_ext with cross-site coupling on 3x3 square below Tc |
| 12-25 05:38 | solver | Testing full all-9 cross-coupling with adversarial h_ext on 3x3 square at Tc=2.26919 |
| 12-25 05:47 | solver | Checking leakage breakdown, exact LP transport, and Hamming truncation on 3x3 square |
| 12-25 05:48 | solver | Testing exact mixed-norm (block-L2 / global-L1) Walsh-Fourier contraction on one-way Z^2 below Tc |
| 12-25 05:50 | solver | Testing exact Walsh-Fourier resolvent norm //(-L_int)^(-1) L_ext//_inf on 1x2, 2x2, and 3x3 one-way blocks below Tc |
| 12-25 05:51 | solver | Testing exact Walsh-Fourier resolvent norm on 3x3 one-way square below Tc |
| 12-25 05:51 | solver | Testing Walsh-Fourier resolvent across all center-containing subsets and Laplace functions phi(t), psi(t) on 3x3 square |
| 12-25 05:52 | solver | Testing weighted Walsh-Fourier resolvent norm w(/A/) on 3x3 one-way square below Tc |
| 12-25 05:53 | solver | Testing exact diagonalized complex eigenbasis contraction on 1x2, 2x2, and 3x3 one-way blocks below Tc |
| 12-25 05:55 | solver | Checking worst fixed h_ext, Hamming truncation K=3..5 on 3x3, and 13-site diamond LB below Tc |
| 12-25 05:59 | solver | Testing rate-bounded boundary-field Lyapunov V(x,y;h_ext) on 2x2 and 3x3 blocks below Tc |
| 12-25 06:00 | solver | Testing 13-site diamond B2 with Hamming truncation K=3 below Tc=2.26919 |
| 12-25 06:03 | solver | Checking Perron-Frobenius overshoot, weighted 2x2/2x3/3x3 Walsh resolvents, and multi-block Laplace integrals below Tc |
| 12-25 06:04 | solver | Testing weighted r^/A/ Walsh-Fourier resolvent on 2x2 one-way plaquette below Tc=2.26919 |
| 12-25 06:05 | solver | Computing exact //(-I + alpha1*J)^(-1)//_inf * 4/alpha3/ on one-way Z^2 down to T=0 |
| 12-25 07:02 | solver | Verifying exact parameters and rules before drafting PROOF.md |
| 12-25 07:03 | solver | Updating verify.py to certify all upgraded Theorem 2 and Theorem 3 bounds |
| 12-25 07:14 | solver | Writing complete publication-grade PROOF.md for PC-90834 |
| 12-25 07:18 | solver | Writing README.md and log.md for release_v1 |
| 12-25 07:19 | solver | Running comprehensive formatting, AST, 10-gram, and clean-room audit |
| 12-25 07:20 | solver | Applying final mathematical refinements to verify.py, PROOF.md, and log.md |
| 12-25 07:21 | solver | Running final verification suite and freezing release_v1.sha256 |
| 12-25 07:25 | reviewer | Inspecting PC-90834 release files and manifest |
| 12-25 07:26 | reviewer | Reading PROOF.md completely line by line |
| 12-25 07:26 | reviewer | Reading verify.py and running clean-room check |
| 12-25 07:26 | reviewer | Inspecting primary reference PDFs and texts |
| 12-25 07:26 | reviewer | Auditing LS16 Lemma 2.1 and CD18/GJL26 primary texts |
| 12-25 07:31 | reviewer | Writing independent zero-shared-code audit scripts |
| 12-25 07:34 | reviewer | Running independent verification scripts in audit_a/ |
| 12-25 07:34 | reviewer | Verifying ref PDF checksums and bibliographic accuracy |
| 12-25 07:36 | reviewer | Verifying python-flint arb semantics and exact margins |
| 12-25 07:37 | reviewer | Writing complete worker report REPORT_v1.md |
| 12-25 07:40 | solver | Reading audit report to prepare clean release_v2 fixes |
| 12-25 07:40 | solver | Creating release_v2 directory and applying all 7 fixes |
| 12-25 07:44 | solver | Running final audit and freezing release_v2.sha256 |
| 12-25 07:47 | reviewer | Auditing release_v2 manifest, diff, and verification script |
| 12-25 07:47 | reviewer | Reading remainder of v1->v2 diff and checking v2 hygiene |
| 12-25 07:47 | reviewer | Running final stale-notation and formatting check on release_v2 |
| 12-25 07:48 | reviewer | Writing delta worker report REPORT_v2.md |
