# Working record for PC-90642 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 08:37 | 2026-12-23 11:57 | 338 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-23 09:30 | 2026-12-23 12:33 | 111 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second check | Opus 5.6 | 2026-12-23 09:31 | 2026-12-23 12:34 | 56 | read the proof and made own computations before the submission |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (13): the step the session was working on, as it described it
- `command` (128): shell command, with a short title
- `output` (128): printed result of the command before it
- `output of background command` (48): printed result of a command that ran longer
- `write file` (45): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (20): a change of a file
- `read file` (101): a file that was read (name only)
- `web search` (22): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 43 of the 430 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 08:43 | solver | Exploring defect geometry, local rigidity, and interfaces |
| 12-23 08:51 | solver | Computing exact block partition functions via transfer matrix |
| 12-23 09:18 | solver | Building certified C++ and Python verifier for release_v1 (u <= 1e-4) |
| 12-23 09:43 | solver | Exploring whether u <= 1e-3 or Milestone 2 (u <= 1e-2) is reachable |
| 12-23 09:43 | reviewer | Inspecting frozen pc90642/release_v1 package |
| 12-23 09:44 | reviewer | Auditing verify_tm.cpp assembly and arXiv citations |
| 12-23 09:54 | reviewer | Writing worker report pc90642_v1.md and posting verdict |
| 12-23 10:00 | solver | Testing vertical-strip method toward u = 1e-2 |
| 12-23 11:01 | solver | Finalizing verify_tm.cpp and starting Rs=11 TM runs |
| 12-23 11:10 | solver | Writing release_v2/verify.py while TM runs execute |
| 12-23 11:18 | solver | Drafting release_v2/PROOF.md Sections 5.2–9 |
| 12-23 11:25 | solver | Running verify.py selftest and checking Rs=11 certificate |
| 12-23 11:37 | solver | Running PC-90642 v2 verification and auditing proof |
