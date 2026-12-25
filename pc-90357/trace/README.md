# Working record for PC-90357 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 23:45 | 2026-12-24 04:30 | 380 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 05:15 | 2026-12-24 06:11 | 109 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (12): the step the session was working on, as it described it
- `command` (125): shell command, with a short title
- `output` (125): printed result of the command before it
- `output of background command` (41): printed result of a command that ran longer
- `write file` (14): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (53): a change of a file
- `read file` (118): a file that was read (name only)
- `web search` (1): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 18 of the 390 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 23:54 | solver | Claiming PC-90357 and prototyping proof architecture |
| 12-24 00:16 | solver | Building PC-90357 verifier (iv.hpp, verify_core.cpp, verify.py) |
| 12-24 00:40 | solver | Writing verify_core.cpp and verify.py for PC-90357 |
| 12-24 01:33 | solver | Compiling and probing PC-90357 verifier |
| 12-24 01:49 | solver | Upgrading PC-90357 verifier with linearized Cert and Part B fix |
| 12-24 02:00 | solver | Testing upgraded PC-90357 verifier and Part B |
| 12-24 02:24 | solver | Applying targeted fixes to verify_core.cpp |
| 12-24 02:27 | solver | Compiling, auditing, and timing verify_core parts |
| 12-24 02:54 | solver | Running compiler-flag, sanitizer, and pre-freeze checks |
| 12-24 03:09 | solver | Running official 2-thread PC-90357 verification |
| 12-24 03:35 | solver | Running 1-thread reproducibility, crosscheck, and mutations |
| 12-24 04:30 | solver | Finalizing log, tracker check, and freezing release_v1 |
