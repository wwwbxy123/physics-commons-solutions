# Working record for PC-90658 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 10:56 | 2026-12-23 14:27 | 341 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-23 14:20 | 2026-12-23 14:44 | 71 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second check | Opus 5.6 | 2026-12-23 14:44 | 2026-12-23 15:08 | 9 | read the proof and made own computations before the submission |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (14): the step the session was working on, as it described it
- `command` (109): shell command, with a short title
- `output` (109): printed result of the command before it
- `output of background command` (55): printed result of a command that ran longer
- `write file` (27): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (70): a change of a file
- `read file` (29): a file that was read (name only)
- `web search` (8): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 24 of the 319 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 10:56 | solver | Claiming PC-90658 and setting up workspace and references |
| 12-23 10:57 | solver | Testing Agmon cylinder-eigenvalue bound for PC-90658 |
| 12-23 11:08 | solver | Computing exact elliptic Feynman-Kac bound Z(alpha, beta) for PC-90658 |
| 12-23 11:20 | solver | Comparing LP supersolutions to exact PDE and computing full delta |
| 12-23 11:25 | solver | Diagnosing LP supersolution errors and testing tighter bases |
| 12-23 12:00 | solver | Writing C++17 directed-rounding interval and Jet3 PDE verifier |
| 12-23 12:41 | solver | Auditing iv.hpp, fixing crosscheck, and preparing g5 certificate |
| 12-23 13:02 | solver | Compiling verify_pde, auditing assembly and evaluators, checking tracker |
| 12-23 13:14 | solver | Running mutation tests and full 80-supersolution PDE verification |
| 12-23 13:38 | solver | Refitting 3 segments and running official release_v1 verification |
| 12-23 14:03 | solver | Finalizing PROOF.md, README.md, log.md, and freezing release_v1 |
| 12-23 14:07 | solver | Scoping PC-90658 Milestone 2 (xi_3(1,1) <= 0.80) in work/v2 |
| 12-23 14:27 | reviewer | Running independent PC-90658 audit script |
| 12-23 14:43 | reviewer | Writing PC-90658 worker report and posting verdict |
