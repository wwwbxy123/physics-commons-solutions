# Working record for PC-90685 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 19:34 | 2026-12-24 06:55 | 710 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 04:37 | 2026-12-24 04:57 | 83 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (8): the step the session was working on, as it described it
- `command` (165): shell command, with a short title
- `output` (165): printed result of the command before it
- `output of background command` (76): printed result of a command that ran longer
- `write file` (92): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (52): a change of a file
- `read file` (235): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 21 of the 568 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 19:48 | solver | Claiming PC-90685 and piloting hard-hexagon Peierls bound |
| 12-23 20:13 | solver | Resuming PC-90685 hard-hexagon Peierls bound |
| 12-23 21:11 | solver | Checking 2-row band pilot and closing PC-90685 bound |
| 12-23 23:20 | solver | Compiling and probing verify_hex.cpp on PC-090685 |
| 12-24 00:20 | solver | Checking probe output and preparing PC-090685 release_v1 |
| 12-24 00:39 | solver | Running PC-090685 z>=100 verification and audits |
| 12-24 01:16 | solver | Freezing PC-090685 release_v1 and checking v2b probe |
| 12-24 01:17 | solver | Developing PC-090685 release_v2 toward z>=25 |
