# Working record for PC-90824 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-25 00:45 | 2026-12-25 04:11 | 158 | found the proof, wrote the programs and the text |
| reviewer (targeted checks) | Gemini | 2026-12-25 03:54 | 2026-12-25 04:14 | 73 | separate session, took no part in the solution; ran targeted checks on the finished version |
| second reviewer (targeted checks) | Gemini | 2026-12-25 03:54 | 2026-12-25 04:14 | 79 | separate session, took no part in the solution; second independent set of targeted checks on the finished version |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (26): the step the session was working on, as it described it
- `command` (80): shell command, with a short title
- `output` (80): printed result of the command before it
- `output of background command` (19): printed result of a command that ran longer
- `write file` (14): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (15): a change of a file
- `read file` (69): a file that was read (name only)
- `web search` (7): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 20 of the 219 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-25 00:45 | solver | Reading rules, problem statement, and issue comments |
| 12-25 00:45 | solver | Fetching cited arXiv sources and checking literature |
| 12-25 00:49 | solver | Checking BCH expansion and 1D/2D ratchet current numerically |
| 12-25 01:05 | solver | Testing 2D Reeb-strip mechanism and 2D benchmark PDE |
| 12-25 02:26 | solver | Writing release_v1/verify.py and checking 2D PDE |
| 12-25 02:39 | solver | Writing PROOF.md Sections 1-5 (Part 1 and universal bounds) |
| 12-25 03:44 | solver | Freezing release_v1 and verifying checksums |
| 12-25 03:54 | reviewer (targeted checks) | Verifying manifest and reading core files |
| 12-25 03:54 | reviewer (targeted checks) | Reading PROOF.md lines 1-420 and checking sources |
| 12-25 03:54 | second reviewer (targeted checks) | Verifying manifest and reading PC-90824 submission files |
| 12-25 03:54 | reviewer (targeted checks) | Reading PROOF.md lines 421-844 |
| 12-25 03:54 | reviewer (targeted checks) | Reading entire verify.py (lines 1-1745) |
| 12-25 03:54 | second reviewer (targeted checks) | Reading verify.py Section A for certified checks |
| 12-25 03:54 | reviewer (targeted checks) | Auditing sources, AST, arb usage, and hygiene |
| 12-25 03:54 | second reviewer (targeted checks) | Running independent symbolic and numerical checks on PC-90824 |
| 12-25 03:54 | reviewer (targeted checks) | Checking source citations, 10-gram overlap, and hygiene details |
| 12-25 03:54 | reviewer (targeted checks) | Verifying source digests and writing independent checks |
| 12-25 03:55 | reviewer (targeted checks) | Running independent SymPy/mpmath checks and §9 comparison |
| 12-25 03:55 | reviewer (targeted checks) | Checking exact line numbers for report citations |
| 12-25 03:57 | reviewer (targeted checks) | Verifying cited line numbers and final manifest checksum |
| 12-25 03:57 | reviewer (targeted checks) | Writing Audit A REPORT_v1.md |
| 12-25 04:03 | second reviewer (targeted checks) | Writing Audit B report and checking final manifest |
| 12-25 04:13 | second reviewer (targeted checks) | Auditing PC-90824 release_v2 manifest and diff |
| 12-25 04:13 | reviewer (targeted checks) | Verifying release_v2 manifest and reading full diff |
| 12-25 04:13 | reviewer (targeted checks) | Running format checks and writing REPORT_v2.md |
| 12-25 04:14 | reviewer (targeted checks) | Writing Audit A REPORT_v2.md |
