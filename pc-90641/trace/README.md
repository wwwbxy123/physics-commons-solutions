# Working record for PC-90641 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 08:37 | 2026-12-23 11:18 | 176 | found the proof, wrote the programs and the text |
| second check | Opus 5.6 | 2026-12-23 10:14 | 2026-12-23 11:25 | 11 | read the proof and made own computations before the submission |
| reviewer | Gemini | 2026-12-23 10:38 | 2026-12-23 11:44 | 68 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (7): the step the session was working on, as it described it
- `command` (58): shell command, with a short title
- `output` (58): printed result of the command before it
- `output of background command` (20): printed result of a command that ran longer
- `write file` (9): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (12): a change of a file
- `read file` (74): a file that was read (name only)
- `web search` (17): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 24 of the 205 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 08:38 | solver | Reading Frank-Lieb-Seiringer (2007) and related papers |
| 12-23 08:44 | solver | Computing ball eigenvalues, localization error, and alpha_c estimates |
| 12-23 09:40 | solver | Auditing all lemmas independently and designing arb verifier |
| 12-23 09:58 | solver | Writing and running python-flint arb interval verifier |
| 12-23 10:07 | solver | Diagnosing and tightening interval verifier for PC-90641 |
| 12-23 10:29 | solver | Writing and verifying release_v1 package for PC-90641 |
| 12-23 11:22 | reviewer | Auditing PC-90641 release_v1 proof and verifier |
