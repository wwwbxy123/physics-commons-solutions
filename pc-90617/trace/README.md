# Working record for PC-90617 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 11:46 | 2026-12-23 16:21 | 394 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-23 13:25 | 2026-12-23 17:30 | 79 | separate session, took no part in the solution; checked the finished version and ran the program again |
| reading of the proof | Opus 5.6 | 2026-12-23 13:48 | 2026-12-23 13:48 | 3 | read the complete proof before the submission |
| second reviewer | Gemini | 2026-12-23 16:37 | 2026-12-23 17:25 | 86 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (18): the step the session was working on, as it described it
- `command` (113): shell command, with a short title
- `output` (113): printed result of the command before it
- `output of background command` (48): printed result of a command that ran longer
- `write file` (42): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (68): a change of a file
- `read file` (155): a file that was read (name only)
- `web search` (5): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 31 of the 436 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 11:46 | solver | Reading Koch renormalization papers for PC-90617 |
| 12-23 11:58 | solver | Probing PC-90617 renormalization domains and scaling |
| 12-23 12:28 | solver | Writing full rigorous PC-90617 verifier prototype |
| 12-23 12:57 | solver | Building release_v1/verify.py and certifying L=0.9716354 |
| 12-23 13:24 | solver | Freezing pc90617/release_v1 and computing SHA-256s |
| 12-23 13:25 | reviewer | Auditing PC-090617 release_v1 package |
| 12-23 13:38 | solver | Writing STATUS.md and piloting PC-90617 upper bound |
| 12-23 13:49 | solver | Running renormalized converse KAM and 2D shear pilots |
| 12-23 14:11 | solver | Writing rigorous FE_UPWARD C++ converse-KAM engine |
| 12-23 14:21 | solver | Writing 3D K-dependent RG verifier verify.py |
| 12-23 14:32 | solver | Running full rigorous upper-bound verifier for U = 0.9716355 |
| 12-23 14:38 | solver | Diagnosing IndexError in PC-90617 verify.py |
| 12-23 15:13 | solver | Running pre-flight audit and S=2 verification test |
| 12-23 15:22 | solver | Running official PC-90617 verification for U=0.9716355 |
| 12-23 15:49 | solver | Finalizing PROOF.md and running full audit suite |
| 12-23 16:21 | solver | Finalizing log.md and freezing PC-90617 release_v2 |
| 12-23 16:37 | second reviewer | Reading pc90617 problem.md and release_v2 files |
| 12-23 16:37 | second reviewer | Reading pc90617/release_v2/PROOF.md in full |
