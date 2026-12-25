# Working record for PC-90591 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 14:27 | 2026-12-23 16:35 | 232 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-23 15:40 | 2026-12-23 18:04 | 158 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second check | Opus 5.6 | 2026-12-23 19:12 | 2026-12-23 19:12 | 5 | read the proof and made own computations before the submission |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (10): the step the session was working on, as it described it
- `command` (93): shell command, with a short title
- `output` (93): printed result of the command before it
- `output of background command` (27): printed result of a command that ran longer
- `write file` (24): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (55): a change of a file
- `read file` (91): a file that was read (name only)
- `web search` (2): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 45 of the 319 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 14:27 | solver | Setting up PC-90591 and checking KS literature |
| 12-23 14:44 | solver | Building PC-90591 M1 certificate and arb verifier |
| 12-23 15:19 | solver | Finalizing PC-90591 M1 release and building M2 chain |
| 12-23 15:34 | solver | Checking PC-90591 M1 verification and M2 chain tasks |
| 12-23 15:34 | solver | Finalizing PC-90591 M1 release_v1 and checking tracker |
| 12-23 15:39 | solver | Freezing PC-90591 M1 and building M2/M3 chaos certificate |
| 12-23 15:40 | reviewer | Reading problem statement and pc90591 release_v1 files |
| 12-23 15:59 | solver | Running official PC-90591 M1+M2+M3 verification pipeline |
| 12-23 16:21 | reviewer | Writing worker report pc90591_v1.md |
| 12-23 16:35 | solver | Finalizing and freezing PC-90591 release_v2 (M1+M2+M3) |
