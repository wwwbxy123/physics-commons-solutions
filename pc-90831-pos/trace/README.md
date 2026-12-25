# Working record for PC-90831-pos (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 04:43 | 2026-12-25 09:34 | 293 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-25 08:22 | 2026-12-25 08:44 | 78 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-25 08:22 | 2026-12-25 09:37 | 80 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (26): the step the session was working on, as it described it
- `note` (49): text the session wrote about its work
- `command` (96): shell command, with a short title
- `output` (96): printed result of the command before it
- `output of background command` (45): printed result of a command that ran longer
- `write file` (43): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (18): a change of a file
- `read file` (78): a file that was read (name only)

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 17 of the 271 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 04:43 | solver | Investigating dev.json physics and resummation methods for P1/P2/FULL |
| 12-25 06:21 | solver | Checking blind dataset generation and drafting release_v2 |
| 12-25 08:08 | solver | Evaluating frozen rule.py on 100%-blind 24-per-cluster datasets |
| 12-25 08:09 | solver | Running clean-room verify.py replay and finalizing release_v2 |
| 12-25 08:19 | solver | Reporting verified FULL + 1%-noise PC-90831 release_v2 to lead agent |
| 12-25 08:22 | reviewer | Inspecting PC-90831 release v2 and baseline files |
| 12-25 08:22 | second reviewer | Reading problem, baseline repo, and release v2 files |
| 12-25 08:22 | second reviewer | Writing and launching blind dataset generator |
| 12-25 08:22 | reviewer | Checking manifests, timestamps, and upstream files |
| 12-25 08:23 | reviewer | Running untouched transfer.py and building independent audit scripts |
| 12-25 08:23 | second reviewer | Writing adversarial stress and PROOF.md verification scripts |
| 12-25 08:25 | reviewer | Running independent math, compliance, and literature audits |
| 12-25 08:31 | second reviewer | Checking progress of stress, tables, and blind-gen tasks |
| 12-25 08:32 | reviewer | Deep-diving negative-alpha basin and Parseval constant sensitivity |
| 12-25 08:37 | second reviewer | Inspecting math audit results and running ED recomputations |
| 12-25 08:40 | reviewer | Checking Parseval RHS sensitivity and channel d subsample details |
| 12-25 08:42 | reviewer | Writing independent worker A audit report REPORT_v1.md |
| 12-25 08:44 | second reviewer | Auditing rule.py AST and Table 1 completeness |
| 12-25 09:25 | second reviewer | Running live blind evaluation on brand-new seeds |
| 12-25 09:26 | second reviewer | Computing exact unrounded stats and miss breakdown on brand-new seeds |
| 12-25 09:26 | second reviewer | Writing final worker B audit report REPORT_v1.md |
| 12-25 09:30 | solver | Verifying minor-fix numbers and preparing release_v3 |
| 12-25 09:34 | solver | Linting, freezing, and verifying release_v3 package |
| 12-25 09:34 | solver | Reporting frozen prose-tightened release_v3 to lead agent |
| 12-25 09:36 | second reviewer | Auditing prose-only delta release_v2 to release_v3 |
| 12-25 09:36 | second reviewer | Writing delta sign-off report REPORT_v2.md |
