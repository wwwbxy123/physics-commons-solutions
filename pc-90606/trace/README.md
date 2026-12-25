# Working record for PC-90606 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 15:18 | 2026-12-23 18:01 | 277 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-23 18:04 | 2026-12-23 18:20 | 38 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second check | Opus 5.6 | 2026-12-23 19:13 | 2026-12-23 19:14 | 4 | read the proof and made own computations before the submission |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (12): the step the session was working on, as it described it
- `command` (85): shell command, with a short title
- `output` (85): printed result of the command before it
- `output of background command` (25): printed result of a command that ran longer
- `write file` (8): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (20): a change of a file
- `read file` (77): a file that was read (name only)
- `web search` (7): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 21 of the 230 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 15:41 | solver | Claiming PC-90606 and proving small-fugacity bound |
| 12-23 16:31 | solver | Writing and running PC-90606 certified verify.py |
| 12-23 16:43 | solver | Fixing verify.py and checking analytic lemma constants |
| 12-23 16:49 | solver | Running verify.py and checking analytic bounds |
| 12-23 16:53 | solver | Diagnosing the 19 verify.py failures and L5.1/L5.4 bounds |
| 12-23 16:58 | solver | Updating verify.py with cancellation-free bounds and new checks |
| 12-23 17:05 | solver | Running updated verify.py and checking remaining citations |
| 12-23 17:15 | solver | Applying k=2 convex-mix and F'' fix to verify.py and running checks |
| 12-23 17:18 | solver | Writing PROOF.md (Sections 1–4) |
| 12-23 17:28 | solver | Testing (2,3) and (2,5..8) and writing PROOF.md (Sections 5–7) |
| 12-23 17:40 | solver | Running official verify.py and finishing PROOF.md, README.md, log.md |
| 12-23 17:47 | solver | Finalizing PC-90606 proof and verification |
