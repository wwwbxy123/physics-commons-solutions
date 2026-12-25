# Working record for PC-90643 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 08:37 | 2026-12-23 10:44 | 213 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-23 09:30 | 2026-12-23 10:07 | 37 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second check | Opus 5.6 | 2026-12-23 09:30 | 2026-12-23 10:08 | 31 | read the proof and made own computations before the submission |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (9): the step the session was working on, as it described it
- `command` (86): shell command, with a short title
- `output` (86): printed result of the command before it
- `output of background command` (28): printed result of a command that ran longer
- `write file` (12): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (8): a change of a file
- `read file` (40): a file that was read (name only)
- `web search` (12): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 35 of the 202 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 08:38 | solver | Checking literature and estimating limits of proof directions |
| 12-23 09:15 | solver | Testing combinatorial decomposition against direct CA simulation |
| 12-23 09:24 | solver | Building and certifying release_v1 for p_c >= 1/98 > 1/100 |
| 12-23 09:44 | solver | Writing release_v1 proof, docs, and diagnostics |
| 12-23 09:58 | solver | Handing in release_v1 and exploring Milestone 2 |
| 12-23 10:00 | reviewer | Inspecting frozen pc90643/release_v1 package |
| 12-23 10:00 | reviewer | Running pc90643 verify.py and checking redaction/sources |
| 12-23 10:34 | solver | Testing Branch 2a, E1/E4, tp=23, and untruncated LPP tails |
| 12-23 10:44 | solver | Saving PC-90643 note and fetching sources for 3 candidate problems |
