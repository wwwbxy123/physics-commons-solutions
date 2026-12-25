# Working record for PC-90828 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 04:43 | 2026-12-25 06:11 | 281 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-25 05:48 | 2026-12-25 06:17 | 66 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (39): the step the session was working on, as it described it
- `command` (100): shell command, with a short title
- `output` (100): printed result of the command before it
- `output of background command` (15): printed result of a command that ran longer
- `write file` (6): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (12): a change of a file
- `read file` (56): a file that was read (name only)
- `web search` (19): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 15 of the 210 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 04:43 | solver | Checking issue comments and downloading GSV (2019) reference |
| 12-25 04:44 | solver | Reading GSV 2019 Theorems B, C, D, and E |
| 12-25 04:44 | solver | Searching literature on interval spectra and exploring moth operator numerically |
| 12-25 04:45 | solver | Running numerical exploration of finite-volume edge eigenvalues and Lyapunov exponent |
| 12-25 04:46 | solver | Analyzing GSV 2019 finite-scale localization and edge induction requirements |
| 12-25 04:47 | solver | Mapping global maximum and eigenvalue landscape on T^2 x Z_2 |
| 12-25 04:48 | solver | Downloading GSV (2016) arXiv source to verify 2-sublattice compatibility |
| 12-25 04:52 | solver | Checking GSV 2016/2019 basic tools and Theorem D for 2-sublattice compatibility |
| 12-25 04:52 | solver | Reading GSV 2016 uniform/Poisson/Green proofs and checking GS01/GS08 LDT generality |
| 12-25 04:52 | solver | Downloading Goldstein-Schlag (2008) to verify LDT for determinants on 2-step cocycles |
| 12-25 04:52 | solver | Verifying Goldstein-Schlag (2008) LDT for monodromy entries on 2-step cocycle |
| 12-25 04:52 | solver | Searching for peer-reviewed arXiv sources of multi-frequency SL(2,C) cocycle LDT |
| 12-25 04:53 | solver | Downloading Duarte-Klein (2016/2019) to verify multi-frequency SL(2,C) cocycle LDT |
| 12-25 04:54 | solver | Scanning parameter space for optimal box Q and verifying initial-scale bounds numerically |
| 12-25 04:57 | solver | Testing exact deterministic edge multiscale induction constants numerically |
| 12-25 04:59 | solver | Testing two-scale bootstrap and full infinite induction numerically |
| 12-25 05:00 | solver | Simulating exact multiscale induction constants across all scales s=0..20 |
| 12-25 05:02 | solver | Verifying realistic two-stage bootstrap (L_bulk -> L_0 -> infinity) with exact M0 bounds |
| 12-25 05:03 | solver | Measuring sharp bulk boundary decay and peak core width numerically |
| 12-25 05:04 | solver | Finding optimal box center Q and verifying complete 3-stage chain constants |
| 12-25 05:05 | solver | Verifying complete 3-stage deterministic induction for a=(0.19422, 0.45455) |
| 12-25 05:07 | solver | Prototyping certified python-flint arb verifier for all Stage 0 checks |
| 12-25 05:10 | solver | Running full certified arb prototype including quadtree and exact Hessian certification |
| 12-25 05:12 | solver | Running Check 4a (gap at L_0=100) and Check 4b (Hessian at L_small=36) in arb |
| 12-25 05:12 | solver | Testing sharpened weighted-residual Hessian certification at L_small=36 in arb |
| 12-25 05:16 | solver | Building and testing complete certified arb verification script |
| 12-25 05:22 | solver | Checking verifier run and auditing proof details |
| 12-25 05:36 | solver | Finalizing verify.py and drafting PROOF.md, README.md, log.md |
| 12-25 05:43 | solver | Auditing formatting, permissions, and freezing release_v1 manifest |
| 12-25 05:48 | reviewer | Reading release files and verifying hashes and replay |
| 12-25 05:49 | reviewer | Auditing primary sources and mathematical lemmas |
| 12-25 05:50 | reviewer | Running independent numerical checks on Sections 2-5 and verify.py |
| 12-25 05:56 | reviewer | Running independent tests for Lemmas 3.1-3.7, Check 6, Prop 6.1, and hygiene |
| 12-25 06:03 | reviewer | Writing hostile worker audit report REPORT_v1.md |
| 12-25 06:06 | solver | Reading audit report and preparing clean release_v2 fixes |
| 12-25 06:10 | solver | Running clean-room verification and hygiene audit on release_v2 |
| 12-25 06:14 | reviewer | Running delta-audit of release_v2: hashes, diffs, and replay |
| 12-25 06:15 | reviewer | Running numerical and hygiene checks on release_v2 changes |
| 12-25 06:17 | reviewer | Writing delta-audit report REPORT_v2.md |
