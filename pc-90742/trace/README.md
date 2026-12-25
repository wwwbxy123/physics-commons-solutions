# Working record for PC-90742 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 20:26 | 2026-12-23 21:00 | 83 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-23 21:10 | 2026-12-23 21:24 | 39 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second check | Opus 5.6 | 2026-12-23 21:37 | 2026-12-23 21:38 | 2 | read the proof and made own computations before the submission |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (6): the step the session was working on, as it described it
- `command` (28): shell command, with a short title
- `output` (28): printed result of the command before it
- `output of background command` (9): printed result of a command that ran longer
- `write file` (5): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (5): a change of a file
- `read file` (41): a file that was read (name only)
- `web search` (2): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 9 of the 93 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 20:26 | solver | Evaluating next problem (#5749 and open list) |
| 12-23 20:26 | solver | Claiming #5749 and checking KdS photon-orbit inequality |
| 12-23 20:33 | solver | Cross-checking KdS QNMs numerically and reading sources |
| 12-23 20:42 | solver | Writing #5749 PROOF.md and updating verify.py |
| 12-23 20:52 | solver | Running #5749 audit and final proof verification |
| 12-23 20:59 | solver | Freezing kds5749/release_v1 and updating logs |
