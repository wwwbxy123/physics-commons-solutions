# Working record for PC-4354-h18 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 21:24 | 2026-12-26 02:37 | 244 | found the proof, wrote the programs and the text |
| reviewer (v1, part A) | Gemini | 2026-12-26 00:51 | 2026-12-26 01:17 | 67 | separate session, took no part in the solution; audited part A of version 1 and re-ran checks |
| reviewer (v1, part B) | Gemini | 2026-12-26 00:51 | 2026-12-26 01:32 | 82 | separate session, took no part in the solution; audited part B of version 1 and re-ran checks |
| reviewer (v2, diagnostic) | GPT-6.3 Astra | 2026-12-26 02:00 | 2026-12-26 02:07 | 81 | separate read-only session, took no part in the solution; diagnostic-only audit of version 2 (no replacement proof prose) |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (35): the step the session was working on, as it described it
- `note` (4): text the session wrote about its work
- `command` (82): shell command, with a short title
- `output` (82): printed result of the command before it
- `output of background command` (11): printed result of a command that ran longer
- `write file` (10): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (39): a change of a file
- `read file` (187): a file that was read (name only)
- `web search` (24): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 54 of the 423 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.
- two solver intervals (2026-12-26 00:47–01:34 UTC and 01:55–02:25 UTC) and interleaved calls to a separate follow-up script exploring the $T \ge e^{-c/U^2}$ scale (not part of this `release_v3` result), as well as the final `release_v3` packaging/archival commands and the lead session's post-freeze diff-check (`verify.py` and `check_output.txt` are byte-identical between `release_v2` and `release_v3`; final digests are recorded in `../SHA256SUMS`).

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 21:24 | solver | Reading H18 rules, problem statement, and workspace |
| 12-25 21:24 | solver | Auditing BGM 2006 and searching 2006-2026 literature |
| 12-25 21:37 | solver | Auditing BGM 2006 Section 3.1 self-energy proof for Umklapp |
| 12-25 21:57 | solver | Verifying Gevrey-2, N_6 combinatorics, and exact RG identities |
| 12-25 22:50 | solver | Writing certified verifier and drafting PROOF.md |
| 12-25 23:23 | solver | Polishing Sections 1-3 and writing Sections 7-8 |
| 12-26 00:00 | solver | Cleaning Sections 7-8 and writing Sections 9-10 |
| 12-26 00:42 | solver | Assembling and auditing H18 release_v1 package |
| 12-26 00:51 | reviewer (v1, part A) | Inspecting H18 release_v1 manifest and reference files |
| 12-26 00:51 | reviewer (v1, part B) | Inspecting H18 release_v1 files and setup |
| 12-26 00:51 | reviewer (v1, part A) | Reading PROOF.md sections 1-4, 12, and H18 ref_lean |
| 12-26 00:52 | reviewer (v1, part A) | Reading PROOF.md sections 4.2 through 6.3 |
| 12-26 00:52 | reviewer (v1, part B) | Reading §§2, 4 statements and §7 of PROOF.md |
| 12-26 00:52 | reviewer (v1, part B) | Reading §§8 and 9 of PROOF.md in full |
| 12-26 00:52 | reviewer (v1, part A) | Replaying verify.py, scanning hygiene, and checking citations |
| 12-26 00:53 | reviewer (v1, part B) | Reading §§10–12 of PROOF.md and verify.py |
| 12-26 00:53 | reviewer (v1, part B) | Running algebraic, citation, and hygiene checks |
| 12-26 00:56 | reviewer (v1, part A) | Checking §§1-6 interface calls and remaining citation details |
| 12-26 01:21 | reviewer (v1, part B) | Verifying exact lines and edge cases in PROOF.md |
| 12-26 01:28 | reviewer (v1, part B) | Writing review stage 2 Part B audit report |
| 12-26 01:38 | solver | Inspecting target lines for H18 release_v2 audit fixes |
| 12-26 01:40 | solver | Applying all 25 review stage 2 audit fixes for release_v2 |
| 12-26 01:48 | solver | Assembling, verifying, and freezing H18 release_v2 |
| 12-26 02:00 | reviewer (v2, diagnostic) | Checking frozen package and theorem scope |
| 12-26 02:01 | reviewer (v2, diagnostic) | Replaying certificates and checking geometry |
| 12-26 02:01 | reviewer (v2, diagnostic) | Auditing UV expansion and propagator induction |
| 12-26 02:01 | reviewer (v2, diagnostic) | Testing Umklapp and pruned sector counts |
| 12-26 02:01 | reviewer (v2, diagnostic) | Checking improved two-point cluster proof |
| 12-26 02:02 | reviewer (v2, diagnostic) | Checking periodization and source flow estimates |
| 12-26 02:02 | reviewer (v2, diagnostic) | Testing self-energy inversion and sunrise asymptotics |
| 12-26 02:02 | reviewer (v2, diagnostic) | Reviewing canonical bridge and centered expansion |
| 12-26 02:03 | reviewer (v2, diagnostic) | Verifying counterexamples against precise hypotheses |
| 12-26 02:05 | reviewer (v2, diagnostic) | Documenting scope errors and audit verdict |
| 12-26 02:32 | solver | Applying 12 audit fixes for H18 release_v3 |
| 12-26 02:37 | solver | Building, auditing, and freezing H18 release_v3 |
