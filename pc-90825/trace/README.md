# Working record for PC-90825 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 00:45 | 2026-12-25 03:52 | 68 | found the proof, wrote the programs and the text |
| solver (revision) | Gemini | 2026-12-25 04:43 | 2026-12-25 04:52 | 70 | separate session; revised the proof or verification script and re-ran the checks |
| reviewer | Gemini | 2026-12-25 04:53 | 2026-12-25 05:14 | 61 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (32): the step the session was working on, as it described it
- `note` (5): text the session wrote about its work
- `command` (40): shell command, with a short title
- `output` (40): printed result of the command before it
- `output of background command` (7): printed result of a command that ran longer
- `write file` (4): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (14): a change of a file
- `read file` (46): a file that was read (name only)
- `web search` (11): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 13 of the 134 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 00:45 | solver | Reading PC-90825 problem statement, rules, and issue comments |
| 12-25 00:47 | solver | Searching literature on rigorous 3D Holstein, Eliashberg, and Fermi liquids |
| 12-25 02:05 | solver | Fetching and verifying SW00 and PS08 primary sources |
| 12-25 02:47 | solver | Fetching PS08 and writing STATUS.md and PROOF.md Sections 1-2 |
| 12-25 02:55 | solver | Checking PS08, fetching FLLS13, and writing PROOF.md Sections 3-4 |
| 12-25 03:09 | solver | Cleaning up PROOF.md sections 1-4 and fetching MBM20 |
| 12-25 03:15 | solver | Writing PROOF.md Section 5 (Theorem B) |
| 12-25 03:26 | solver | Writing PROOF.md Section 6 (Theorem C) |
| 12-25 03:40 | solver | Writing PROOF.md Sections 7-8 (Theorem D, Corollary E, References) |
| 12-25 03:45 | solver | Polishing PROOF.md and writing verify.py and README.md |
| 12-25 04:43 | solver (revision) | Copying release_v1 and inspecting verification inputs |
| 12-25 04:43 | solver (revision) | Fixing verify.py line 238 and auditing PROOF.md |
| 12-25 04:43 | solver (revision) | Running verify.py under isolated normal and -O modes |
| 12-25 04:45 | solver (revision) | Diagnosing all verify.py checks in one pass |
| 12-25 04:48 | solver (revision) | Applying SymPy Piecewise/trig/tanh fixes to verify.py |
| 12-25 04:48 | solver (revision) | Running isolated verify.py (normal, -O, --extra) |
| 12-25 04:49 | solver (revision) | Checking 1-site Holstein tail and sections 3-6 |
| 12-25 04:49 | solver (revision) | Increasing Holstein truncation n_bos to 80 and running verify.py |
| 12-25 04:50 | solver (revision) | Fixing coth rewrite(sp.exp) and running full verify.py suite |
| 12-25 04:52 | solver (revision) | Cross-checking PROOF.md/README.md and gathering SHA-256s for log.md |
| 12-25 04:52 | solver (revision) | Writing release_v2/log.md |
| 12-25 04:52 | solver (revision) | Verifying log.md, permissions, and release_v2.sha256 |
| 12-25 04:52 | solver (revision) | Posting completion summary to lead agent |
| 12-25 04:53 | reviewer | Verifying release integrity and reading core documents |
| 12-25 04:54 | reviewer | Auditing PROOF.md lines 1-440 line by line |
| 12-25 04:54 | reviewer | Auditing PROOF.md lines 441-847 line by line |
| 12-25 04:54 | reviewer | Verifying external theorems in sw00.txt and ps08.txt |
| 12-25 04:56 | reviewer | Reading verify.py and checking context files |
| 12-25 04:56 | reviewer | Spot-checking context sources and companion submission #6904 |
| 12-25 05:07 | reviewer | Running verify.py, source checks, and formatting audit |
| 12-25 05:08 | reviewer | Running verify.py in venv and creating independent audit scripts |
| 12-25 05:13 | reviewer | Writing audit report REPORT_v2.md |
