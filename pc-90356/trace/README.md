# Working record for PC-90356 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| reviewer | Gemini | 2026-12-23 22:05 | 2026-12-24 06:49 | 64 | separate session, took no part in the solution; checked the finished version and ran the program again |
| solver | Gemini | 2026-12-23 22:25 | 2026-12-24 05:08 | 679 | found the proof, wrote the programs and the text |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (6): the step the session was working on, as it described it
- `command` (193): shell command, with a short title
- `output` (193): printed result of the command before it
- `output of background command` (71): printed result of a command that ran longer
- `write file` (13): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (69): a change of a file
- `read file` (198): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 13 of the 489 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 22:42 | solver | Claiming PC-90356 and analyzing quadrilateral maximizers |
| 12-24 01:20 | solver | Compiling and benchmarking PC-90356 verifier |
| 12-24 02:16 | solver | Profiling and optimizing PC-90356 Step B verifier |
| 12-24 02:57 | solver | Checking benchmark and profiling results for PC-90356 |
| 12-24 04:12 | solver | Running full 128-tile PC-90356 verification |
| 12-24 05:08 | solver | Freezing PC-90356 release_v1 and reporting done |
