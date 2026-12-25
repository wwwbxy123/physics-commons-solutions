# Working record for PC-90708 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 05:54 | 2026-12-24 08:43 | 95 | found the proof, wrote the programs and the text |
| reviewer | Opus 4.6 | 2026-12-24 08:45 | 2026-12-24 09:22 | 205 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (18): the step the session was working on, as it described it
- `note` (55): text the session wrote about its work
- `command` (77): shell command, with a short title
- `output` (77): printed result of the command before it
- `output of background command` (14): printed result of a command that ran longer
- `write file` (15): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (9): a change of a file
- `read file` (35): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 19 of the 158 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 05:54 | solver | Reading PC-90708 problem statement and checking tracker |
| 12-24 08:03 | solver | Writing and running certified verify.py for PC-90708 |
| 12-24 08:45 | reviewer | Reading rules and problem files for PC-90708 audit |
| 12-24 08:45 | reviewer | Verifying SHA256 checksums and reading release files |
| 12-24 08:45 | reviewer | Reading remaining PROOF.md and verify.py content |
| 12-24 08:45 | reviewer | Running verify.py and reading remaining proof sections |
| 12-24 08:45 | reviewer | Reading remaining PROOF.md sections 8-10 and log.md |
| 12-24 08:47 | reviewer | Resuming PC-90708 v1 hostile worker audit |
| 12-24 08:48 | reviewer | Running AST scan and adversarial numerical tests |
| 12-24 08:50 | reviewer | Hostile line-by-line verification of Theorems 1-4 |
| 12-24 08:51 | reviewer | Running mutation tests and writing report |
| 12-24 08:54 | reviewer | Resuming PC-90708 v1 worker audit |
| 12-24 08:54 | reviewer | Running verify.py at --prec 192, fixing mutation tests |
| 12-24 08:55 | reviewer | Writing 50-dps mpmath verification script |
| 12-24 08:57 | reviewer | Verifying cited sources and checking task progress |
| 12-24 08:58 | reviewer | Verifying formatting, LaTeX delimiters, equation tags |
| 12-24 09:18 | reviewer | Fixing ED test bugs and re-running corrected tests |
| 12-24 09:20 | reviewer | Writing complete worker report |
