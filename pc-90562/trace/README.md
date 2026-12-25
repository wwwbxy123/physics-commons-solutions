# Working record for PC-90562 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 17:26 | 2026-12-23 21:16 | 279 | found the proof, wrote the programs and the text |
| second check | Opus 5.6 | 2026-12-23 20:42 | 2026-12-23 21:03 | 15 | read the proof and made own computations before the submission |
| reviewer | Gemini | 2026-12-23 20:53 | 2026-12-23 21:34 | 53 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-23 20:56 | 2026-12-23 21:00 | 10 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (14): the step the session was working on, as it described it
- `command` (91): shell command, with a short title
- `output` (91): printed result of the command before it
- `output of background command` (43): printed result of a command that ran longer
- `write file` (10): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (37): a change of a file
- `read file` (71): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 23 of the 298 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 17:26 | solver | Claiming PC-90562 and designing rigorous S3 CAP |
| 12-23 18:17 | solver | Generating PC-90562 certificate and verifying CAP constants |
| 12-23 18:25 | solver | Reviewing and running PC-90562 certificate generator |
| 12-23 18:52 | solver | Writing pure python-flint verifier verify.py |
| 12-23 19:10 | solver | Running verify.py on PC-90562 certificate |
| 12-23 19:23 | solver | Drafting PROOF.md while diagnostics run |
| 12-23 19:46 | solver | Checking PC-90562 test logs and polishing PROOF.md |
| 12-23 19:55 | solver | Adding centered-form tightening and monotone matter bounds |
| 12-23 20:09 | solver | Running official PC-90562 verify.py certification |
| 12-23 20:24 | solver | Running crosscheck, prec-256 check, and tracker check |
| 12-23 20:35 | solver | Finalizing and freezing pc90562/release_v1 |
| 12-23 20:43 | second check | Reading the PC-90562 proof (Einstein–Vlasov) |
| 12-23 20:55 | reviewer | Writing independent audit script for PC-90562 verify.py |
| 12-23 21:04 | reviewer | Running PC-90562 audit script and checking arb comparisons |
