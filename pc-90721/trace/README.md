# Working record for PC-90721 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 19:18 | 2026-12-24 20:35 | 141 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 20:40 | 2026-12-24 20:55 | 70 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (14): the step the session was working on, as it described it
- `command` (42): shell command, with a short title
- `output` (42): printed result of the command before it
- `output of background command` (6): printed result of a command that ran longer
- `write file` (3): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (15): a change of a file
- `read file` (60): a file that was read (name only)
- `web search` (29): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 25 of the 179 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 19:18 | solver | Reading rules, problem statement, and issue metadata |
| 12-24 19:19 | solver | Searching prior art and fetching Gomes (2018) |
| 12-24 19:53 | solver | Writing PROOF.md (Sections 1-3) |
| 12-24 20:01 | solver | Reviewing draft PROOF.md and reference citations |
| 12-24 20:05 | solver | Writing Section 4 of PROOF.md (mixed QE and Theorem 2) |
| 12-24 20:12 | solver | Writing Sections 5–6 and References of PROOF.md |
| 12-24 20:22 | solver | Polishing PROOF.md and writing verify.py |
| 12-24 20:27 | solver | Running verify.py and drafting log.md |
| 12-24 20:33 | solver | Finalizing log.md and freezing release_v1 |
| 12-24 20:40 | reviewer | Verifying checksums, replaying verify.py, reading release files |
| 12-24 20:40 | reviewer | Reading PROOF.md (lines 901-2078) and checking reference SHAs |
| 12-24 20:40 | reviewer | Reading truncated lines, checking citations and hygiene |
| 12-24 20:41 | reviewer | Checking remaining citations and running independent verification |
| 12-24 20:54 | reviewer | Writing audit_a/REPORT_v1.md |
