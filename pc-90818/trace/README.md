# Working record for PC-90818 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 18:45 | 2026-12-24 21:09 | 390 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 20:24 | 2026-12-24 21:32 | 141 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (14): the step the session was working on, as it described it
- `command` (151): shell command, with a short title
- `output` (151): printed result of the command before it
- `output of background command` (35): printed result of a command that ran longer
- `write file` (8): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (23): a change of a file
- `read file` (136): a file that was read (name only)
- `web search` (13): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 28 of the 363 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 19:52 | solver | Writing and running full certified verify.py draft |
| 12-24 19:57 | solver | Running verification script and checking references |
| 12-24 20:08 | solver | Drafting complete self-contained proof (PROOF.md) |
| 12-24 20:14 | solver | Running clean replay and finalizing release files |
| 12-24 20:23 | solver | Finalizing log, cross-checks, and SHA-256 checksums |
| 12-24 20:24 | reviewer | Checking manifest and reading PC-90818 release files |
| 12-24 20:25 | reviewer | Replaying verify.py and inspecting reference texts and hygiene |
| 12-24 20:54 | reviewer | Writing audit_a/REPORT_v1.md worker report |
| 12-24 21:01 | solver | Reading audit report and preparing release_v2 fixes |
| 12-24 21:06 | solver | Polishing release_v2 docs while verify.py replays |
| 12-24 21:08 | solver | Running full release_v2 hygiene and checksum checks |
| 12-24 21:14 | reviewer | Reading #871 and checking PC-90818 release_v2 manifest and diff |
| 12-24 21:18 | reviewer | Completing release_v2 diff review and verification checks |
| 12-24 21:27 | reviewer | Writing audit_a/REPORT_v2.md and finalizing verdict |
