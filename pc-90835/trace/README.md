# Working record for PC-90835 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 04:43 | 2026-12-25 06:07 | 220 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-25 05:46 | 2026-12-25 06:11 | 59 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (27): the step the session was working on, as it described it
- `note` (1): text the session wrote about its work
- `command` (64): shell command, with a short title
- `output` (64): printed result of the command before it
- `output of background command` (14): printed result of a command that ran longer
- `write file` (21): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (18): a change of a file
- `read file` (57): a file that was read (name only)
- `web search` (13): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 6 of the 182 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 04:43 | solver | Reading problem specification and rules for PC-90835 |
| 12-25 04:43 | solver | Downloading key references from arXiv and checking tools |
| 12-25 04:46 | solver | Reading Avni et al. (PRL 2025) and Köppl (2026) references |
| 12-25 04:46 | solver | Exploring exact 1-site and block contraction regions in (J, K) |
| 12-25 04:51 | solver | Testing Walsh-L2/l1 norm contraction across the entire (J, K) plane |
| 12-25 04:54 | solver | Testing 2-site block LP coupling and exact 56-case Walsh operator norm |
| 12-25 05:00 | solver | Testing lp-hybrid Walsh norm and finite-time contraction bounds |
| 12-25 05:03 | solver | Diagnosing Walsh terms and testing finite-time T semigroup contraction |
| 12-25 05:07 | solver | Checking rigorous rapid mixing of 3D ferromagnetic Ising Glauber dynamics up to J_c |
| 12-25 05:09 | solver | Verifying exact peer-reviewed theorems for 3D Ising Glauber mixing up to J_c |
| 12-25 05:09 | solver | Fetching Bauerschmidt-Dagallier (2202.02301) and Duminil-Copin-Tassion (1506.06630) |
| 12-25 05:11 | solver | Mapping exact phase-diagram boundaries and sharing reusable lemmas with worker |
| 12-25 05:14 | solver | Testing certified arb interval covers for strip, wedge, and explicit SAW Theorem 3 bounds |
| 12-25 05:19 | solver | Writing and running comprehensive certified verification script verify_dev.py |
| 12-25 05:25 | solver | Finalizing verified script and release package for PC-90835 |
| 12-25 05:34 | solver | Writing PROOF.md, README.md, and log.md for release_v1 |
| 12-25 05:42 | solver | Freezing release_v1 manifest and running final audit checks |
| 12-25 05:46 | reviewer | Verifying release integrity and reading full package |
| 12-25 05:47 | reviewer | Auditing mathematical proofs and primary sources |
| 12-25 05:47 | reviewer | Writing independent verification scripts for Theorems 1–2 |
| 12-25 05:54 | reviewer | Running independent verification scripts across Theorems 1–4 |
| 12-25 05:55 | reviewer | Running targeted follow-up checks on edge cases and overlaps |
| 12-25 05:57 | reviewer | Writing comprehensive audit report REPORT_v1.md |
| 12-25 06:02 | solver | Revising PC-90835 into clean release_v2 from audit report |
| 12-25 06:09 | reviewer | Verifying release_v2 integrity, replay, and diffs vs release_v1 |
| 12-25 06:09 | reviewer | Running independent delta checks and hygiene audit on release_v2 |
| 12-25 06:10 | reviewer | Writing delta-audit report REPORT_v2.md |
