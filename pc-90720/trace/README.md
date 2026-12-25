# Working record for PC-90720 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 17:13 | 2026-12-24 19:46 | 225 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 18:15 | 2026-12-24 20:04 | 156 | separate session, took no part in the solution; checked the finished version and ran the program again |
| second reviewer | Gemini | 2026-12-24 18:15 | 2026-12-24 19:56 | 112 | separate session, took no part in the solution; second check of the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (32): the step the session was working on, as it described it
- `command` (83): shell command, with a short title
- `output` (83): printed result of the command before it
- `output of background command` (14): printed result of a command that ran longer
- `write file` (13): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (29): a change of a file
- `read file` (198): a file that was read (name only)
- `web search` (41): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 34 of the 404 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 18:15 | reviewer | Inspecting release manifest and reading PC-90720 files |
| 12-24 18:15 | second reviewer | Auditing PC-90720 files and checksums |
| 12-24 18:15 | second reviewer | Reading verify.py and PROOF.md in full |
| 12-24 18:15 | second reviewer | Running verify.py, inspecting refs, and auditing math |
| 12-24 18:16 | reviewer | Auditing references, hygiene, and algebraic identities |
| 12-24 18:16 | second reviewer | Checking PDE/ODE identities and verify.py rigor |
| 12-24 18:17 | second reviewer | Cross-checking Theorem 2, minor typos, and RYL ODE |
| 12-24 18:20 | reviewer | Checking full RYL ODE and Beirão da Veiga (2004) citation |
| 12-24 18:22 | second reviewer | Posting final [ACCEPT] worker verdict |
| 12-24 18:36 | reviewer | Writing worker report and finalizing verdict |
| 12-24 18:58 | solver | Reading audit report and inspecting release_v2 files |
| 12-24 18:59 | solver | Applying v2 edits to log.md, README.md, and PROOF.md §§1–3 |
| 12-24 19:05 | solver | Applying v2 edits to PROOF.md §§4 and 5.1–5.3 |
| 12-24 19:07 | solver | Applying v2 edits to PROOF.md §§5.4–7 and References |
| 12-24 19:12 | solver | Running comprehensive audit and hygiene checks on release_v2 |
| 12-24 19:13 | solver | Verifying final hashes and freezing release_v2.sha256 |
| 12-24 19:14 | second reviewer | Auditing PC-90720 release_v2 diffs and verify.py |
| 12-24 19:14 | second reviewer | Checking v2 PROOF.md §§3-5 and verifying opened ref PDFs |
| 12-24 19:14 | second reviewer | Verifying Lemma 5.4a, star-shapedness, and §6.2 algebra |
| 12-24 19:14 | reviewer | Auditing PC-90720 release_v2 diffs, files, and verify.py |
| 12-24 19:15 | second reviewer | Posting final [ACCEPT] verdict for release_v2 |
| 12-24 19:18 | reviewer | Auditing release_v2 metadata, diff hunks, and references |
| 12-24 19:20 | reviewer | Running symbolic and numerical checks on release_v2 |
| 12-24 19:40 | solver | Reading REPORT_v2.md and lead agent #825 for release_v3 |
| 12-24 19:42 | solver | Editing README.md, log.md, and checking C&M Definition 3.1 |
| 12-24 19:42 | solver | Applying surgical v3 edits to release_v3/PROOF.md |
| 12-24 19:46 | solver | Auditing release_v3, checking V1/V4 math, and freezing checksums |
| 12-24 19:55 | second reviewer | Auditing PC-90720 release_v3 delta against release_v2 |
| 12-24 19:55 | reviewer | Auditing release_v3 delta, manifests, and metadata |
| 12-24 19:55 | second reviewer | Verifying release_v3 diffs and reference theorems |
| 12-24 19:56 | second reviewer | Writing REPORT_v3.md and finalizing verdict |
| 12-24 19:59 | reviewer | Verifying release_v3 proof edits and replay results |
