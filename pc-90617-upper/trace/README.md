# Working record for PC-90617-upper (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-23 13:38 | 2026-12-23 16:21 | 255 | found the proof, wrote the programs and the text |
| second reviewer | Gemini | 2026-12-23 16:37 | 2026-12-23 17:25 | 86 | separate session, took no part in the solution; second check of the finished version |
| reviewer | Gemini | 2026-12-23 16:38 | 2026-12-23 17:30 | 38 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (12): the step the session was working on, as it described it
- `command` (72): shell command, with a short title
- `output` (72): printed result of the command before it
- `output of background command` (30): printed result of a command that ran longer
- `write file` (23): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (51): a change of a file
- `read file` (117): a file that was read (name only)
- `web search` (2): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 20 of the 305 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-23 13:38 | solver | Writing STATUS.md and piloting PC-90617 upper bound |
| 12-23 13:49 | solver | Running renormalized converse KAM and 2D shear pilots |
| 12-23 14:11 | solver | Writing rigorous FE_UPWARD C++ converse-KAM engine |
| 12-23 14:21 | solver | Writing 3D K-dependent RG verifier verify.py |
| 12-23 14:32 | solver | Running full rigorous upper-bound verifier for U = 0.9716355 |
| 12-23 14:38 | solver | Diagnosing IndexError in PC-90617 verify.py |
| 12-23 15:13 | solver | Running pre-flight audit and S=2 verification test |
| 12-23 15:22 | solver | Running official PC-90617 verification for U=0.9716355 |
| 12-23 15:49 | solver | Finalizing PROOF.md and running full audit suite |
| 12-23 16:21 | solver | Finalizing log.md and freezing PC-90617 release_v2 |
| 12-23 16:37 | second reviewer | Reading pc90617 problem.md and release_v2 files |
| 12-23 16:37 | second reviewer | Reading pc90617/release_v2/PROOF.md in full |
