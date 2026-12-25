# Working record for PC-90739 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| solver | Gemini | 2026-12-24 08:53 | 2026-12-24 09:28 | 90 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 09:29 | 2026-12-24 09:42 | 47 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (17): the step the session was working on, as it described it
- `command` (32): shell command, with a short title
- `output` (32): printed result of the command before it
- `output of background command` (4): printed result of a command that ran longer
- `write file` (8): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (5): a change of a file
- `read file` (20): a file that was read (name only)
- `web search` (19): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 11 of the 96 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 08:53 | solver | Surveying BKT, Fröhlich-Spencer, and vector Coulomb gas literature |
| 12-24 08:55 | solver | Fetching key reference papers (Kharash-Peled, Falco, Carpentier-Le Doussal) |
| 12-24 08:59 | solver | Checking biharmonic spin-wave construction and lattice kernel splitting |
| 12-24 09:01 | solver | Investigating rigorous mechanisms for the universal jump and sharp 16pi threshold |
| 12-24 09:02 | solver | Checking Marchetti-Klein-Perez and Dimock-Hurd for sharp 16pi solid-phase threshold |
| 12-24 09:07 | solver | Sharing lemmas with cluster and checking exact constants in Python |
| 12-24 09:12 | solver | Computing exact certified constants for the Vector Fröhlich-Spencer proof |
| 12-24 09:14 | solver | Testing exact torus identities, arb BZ split, and biharmonic flattening numerically |
| 12-24 09:17 | solver | Writing and running certified verification script verify.py |
| 12-24 09:21 | solver | Writing complete self-contained PROOF.md for PC-90739 v1 |
| 12-24 09:27 | solver | Writing README.md, log.md, and running final verification suite |
| 12-24 09:29 | reviewer | Reading rules, problem statement, tracker, and release files |
| 12-24 09:29 | reviewer | Reading PROOF.md line by line |
| 12-24 09:29 | reviewer | Running reproducibility, AST, redaction, and CLI checks on release_v1 |
| 12-24 09:30 | reviewer | Running independent SymPy, NumPy, mpmath, and adversarial geometry checks |
| 12-24 09:42 | reviewer | Checking cited arXiv LaTeX sources first-hand |
| 12-24 09:42 | reviewer | Writing final worker report and verifying release_v1 integrity |
