# Working record for PC-90239 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 23:22 | 2026-12-25 04:40 | 1143 | found the proof, wrote the programs and the text |
| reviewer (targeted checks) | Gemini | 2026-12-25 03:12 | 2026-12-25 05:15 | 103 | separate session, took no part in the solution; ran targeted checks on the finished version |
| second reviewer (targeted checks) | Gemini | 2026-12-25 03:14 | 2026-12-25 05:23 | 131 | separate session, took no part in the solution; second independent set of targeted checks on the finished version |
| solver (revision) | Gemini | 2026-12-25 04:39 | 2026-12-25 05:13 | 76 | separate session; revised the proof or verification script and re-ran the checks |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (71): the step the session was working on, as it described it
- `note` (5): text the session wrote about its work
- `command` (279): shell command, with a short title
- `output` (278): printed result of the command before it
- `output of background command` (82): printed result of a command that ran longer
- `write file` (32): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (105): a change of a file
- `read file` (598): a file that was read (name only)
- `web search` (3): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 36 of the 1105 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 23:22 | solver | Verifying PC-90239 status and prior art before claiming |
| 12-23 23:23 | solver | Designing full proof of PC-90239 (magnetic rectangle) |
| 12-24 00:49 | solver | Writing plan and building Part B generator |
| 12-24 00:55 | solver | Verifying exact Part A1 and A5 constants |
| 12-24 00:58 | solver | Generating Part B certificate and testing Part A3-A5 |
| 12-24 01:16 | solver | Re-running Part B and verifying Part A formulas |
| 12-24 01:36 | solver | Writing and verifying Part A Module A1 in arb |
| 12-24 02:09 | solver | Verifying Part A Modules A2 and A3 (Polya kernel) |
| 12-24 02:20 | solver | Tightening and fixing A3 Polya and MP verifiers |
| 12-24 03:29 | solver | Checking A5 threshold and designing W = U + 1.5 V module |
| 12-24 03:49 | solver | Tightening a1_v and fixing/speeding up a1_phid |
| 12-24 03:59 | solver | Writing Module A4 (work/a4.py) for Pythagoras closure |
| 12-24 04:15 | solver | Running A4 probe and A5, reviewing verify_b and sources |
| 12-24 04:23 | solver | Running A5 and A4 probe while auditing modules |
| 12-24 04:33 | solver | Tightening A1, A2, A3 modules and regenerating P_K certificate |
| 12-24 04:43 | solver | Fixing Part A edits and preparing A4/A5 tightening |
| 12-24 04:55 | solver | Running tightened A4 probe and A5 verification |
| 12-24 05:10 | solver | Running A4 probe (polar R4, eta=0) and full A5 |
| 12-24 05:22 | solver | Upgrading A1-V, A1-int, A2, A3-PK, and A4 for closure |
| 12-24 05:30 | solver | Verifying A1-A3 edits and inspecting a4.py |
| 12-24 05:31 | solver | Applying Upgrade 5 to a4.py and checking helpers |
| 12-24 05:44 | solver | Running A4 probe and sign/AST diagnostics |
| 12-24 06:10 | solver | Inspecting diagnostics and Upgrade 6 targets |
| 12-24 06:48 | solver | Applying Upgrade 6 to a2.py and a4.py |
| 12-24 06:59 | solver | Running A4 low-B probe and auditing modules |
| 12-24 07:15 | solver | Checking A4 low-B log and auditing remaining code slices |
| 12-24 08:04 | solver | Building release_v1 certificate.json and verify.py |
| 12-25 00:46 | solver | Running official verify.py and drafting PROOF.md |
| 12-25 00:59 | solver | Auditing remaining verifier modules and drafting PROOF.md |
| 12-25 01:58 | solver | Running static, mpmath, and mutation audit |
| 12-25 02:04 | solver | Writing PROOF.md sections 1 to 3 |
| 12-25 02:14 | solver | Running audit and official -O verify.py; drafting PROOF.md |
| 12-25 02:47 | solver | Drafting README.md and log.md and verifying PROOF.md tags |
| 12-25 02:54 | solver | Fixing PROOF.md Section 4 and appending Section 7 |
| 12-25 03:01 | solver | Appending PROOF.md Sections 8, 9, and 10 |
| 12-25 03:06 | solver | Updating log.md checksums, running hygiene audit, and freezing release_v1 |
| 12-25 03:09 | solver | Reporting frozen PC-90239 release_v1 and starting non-O replay |
| 12-25 03:12 | reviewer (targeted checks) | Verifying hashes and reading rules and metadata |
| 12-25 03:12 | reviewer (targeted checks) | Reading PROOF.md completely (lines 1-600) |
| 12-25 03:12 | reviewer (targeted checks) | Reading PROOF.md completely (lines 601-1183) |
| 12-25 03:13 | reviewer (targeted checks) | Running AST audit and reading verify.py (lines 1-1600) |
| 12-25 03:13 | reviewer (targeted checks) | Reading ast_scan.out and verify.py (lines 1601-4000) |
| 12-25 03:13 | reviewer (targeted checks) | Reading verify.py (lines 4001-6400) |
| 12-25 03:13 | reviewer (targeted checks) | Reading verify.py (lines 6401-8800) |
| 12-25 03:13 | reviewer (targeted checks) | Reading verify.py (lines 8801-12436) |
| 12-25 03:13 | reviewer (targeted checks) | Running CLI, tamper, AST, citation, and hygiene checks |
| 12-25 03:14 | second reviewer (targeted checks) | Verifying hashes and reading proof package |
| 12-25 03:15 | second reviewer (targeted checks) | Reading remaining PROOF.md and indexing verify.py |
| 12-25 03:15 | reviewer (targeted checks) | Auditing literature citations and writing independent math checks |
| 12-25 03:15 | second reviewer (targeted checks) | Inspecting verify.py AST hazards and reading core modules |
| 12-25 03:16 | second reviewer (targeted checks) | Auditing Part B, A1, A3-polya, A3-pk, A3-mp code |
| 12-25 03:16 | second reviewer (targeted checks) | Auditing Part B Schur, A4, A5, and driver code |
| 12-25 03:18 | second reviewer (targeted checks) | Reading A4/A5/A1 helpers and running independent math checks |
| 12-25 03:20 | second reviewer (targeted checks) | Running independent math verification and selftest |
| 12-25 03:21 | second reviewer (targeted checks) | Completing independent checks and reading remaining helpers |
| 12-25 03:21 | second reviewer (targeted checks) | Running check_math.py, selftest, and arb edge-case tests |
| 12-25 03:21 | second reviewer (targeted checks) | Running fixed verification suite and final code spot-checks |
| 12-25 03:22 | second reviewer (targeted checks) | Running final checks and inspecting verify_a1_F_delta |
| 12-25 03:23 | second reviewer (targeted checks) | Inspecting verify_a1_F_delta psi range and task-76 log |
| 12-25 03:23 | second reviewer (targeted checks) | Confirming _iye/_iy2e decimal test and citation details |
| 12-25 03:23 | second reviewer (targeted checks) | Writing REPORT_v1.md and running final SHA-256 check |
| 12-25 03:39 | solver | Inspecting audit targets and preparing release_v2 |
| 12-25 04:37 | solver | Applying surgical audit fixes to release_v2 |
| 12-25 04:39 | solver (revision) | Verifying release_v1 and reading audit reports |
| 12-25 04:39 | solver (revision) | Inspecting all 11 revision sites in release_v3 |
| 12-25 04:40 | solver (revision) | Applying verified edits to verify.py and PROOF.md |
| 12-25 04:40 | solver (revision) | Running selftest, targeted checks, and AST scan |
| 12-25 04:40 | solver | Running parallel normal and -O full verification on release_v2 |
| 12-25 04:49 | solver (revision) | Running full normal and -O verifications (--jobs 3) |
| 12-25 05:12 | solver (revision) | Comparing outputs and updating docs and checksums |
| 12-25 05:13 | solver (revision) | Freezing release_v3 and verifying integrity checks |
