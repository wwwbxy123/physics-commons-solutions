# Working record for PC-90728 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | GPT-6.3 Astra | 2026-12-24 15:52 | 2026-12-24 16:06 | 45 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 16:18 | 2026-12-24 16:21 | 29 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (7): the step the session was working on, as it described it
- `note` (3): text the session wrote about its work
- `command` (12): shell command, with a short title
- `output` (12): printed result of the command before it
- `output of background command` (1): printed result of a command that ran longer
- `write file` (4): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (9): a change of a file
- `read file` (9): a file that was read (name only)
- `web search` (17): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 1 of the 78 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 15:52 | solver | Checking the Gade singularity milestones |
| 12-24 15:52 | solver | Testing dimer and gauge estimates |
| 12-24 15:59 | solver | Verifying triangular dimer comparison bounds |
| 12-24 16:01 | solver | Checking reflection and augmentation combinatorics |
| 12-24 16:04 | solver | Verifying the stronger boundary comparison |
| 12-24 16:04 | solver | Auditing the proof and finite checks |
| 12-24 16:18 | reviewer | Auditing PC-90728 triangle_bound.md proof |
