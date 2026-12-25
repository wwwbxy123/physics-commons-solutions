# Working record for PC-90816 (redacted excerpt)

`trajectory.jsonl` is an excerpt of the logs of the AI sessions in which the proof and the programs for this problem were produced and checked. A script copied it from the original logs, in the original order and with the original times (UTC); no entry was written afterwards. The complete logs are not published.

## Sessions

| Session | Model | First entry | Last entry | Entries | Role |
|---|---|---|---|---|---|
| preliminary check | Gemini | 2026-12-24 11:45 | 2026-12-24 11:51 | 46 | preliminary triage and feasibility check before the main run |
| solver | GPT-6.3 Astra | 2026-12-24 15:52 | 2026-12-24 16:08 | 40 | found the proof, wrote the programs and the text |
| reviewer | Gemini | 2026-12-24 16:11 | 2026-12-24 16:17 | 16 | separate session, took no part in the solution; checked the finished version and ran the program again |

## Format

One JSON object per line: `n` (number), `time`, `session`, `model`, `kind` and the content. Kinds:

- `step` (17): the step the session was working on, as it described it
- `note` (3): text the session wrote about its work
- `command` (21): shell command, with a short title
- `output` (21): printed result of the command before it
- `output of background command` (4): printed result of a command that ran longer
- `write file` (11): a file that was written (long files are shortened; the final versions are in the folder above)
- `edit file` (3): a change of a file
- `read file` (21): a file that was read (name only)
- `web search` (1): a search query

## What is left out

- the internal reasoning of the models, the conversation with the contributor and the messages between the sessions;
- the contents of files that were only read, and texts of publications and of public issues;
- entries about accounts, publication, the working environment or other problems. They are selected with word lists, which also removes some entries on this problem: 9 of the 102 commands and file operations on this problem in the periods above are left out in this way;
- parts of printed results that stand under the heading of another problem, marked `[part about another problem left out]`;
- the middle part of long outputs and files; the number of characters left out is given at the place.

Lines that contained private information are marked `[line removed]`. Names of folders, accounts, machines and sessions are replaced by neutral words; `work` is the common working folder. Models are given by their product names.

## Main steps

| Time (UTC) | Session | Step |
|---|---|---|
| 12-24 11:45 | preliminary check | Inspecting PC-90816 workspace and problem statement |
| 12-24 11:45 | preliminary check | Downloading primary arXiv LaTeX sources |
| 12-24 11:46 | preliminary check | Reading extracted arXiv LaTeX papers |
| 12-24 11:46 | preliminary check | Testing 6x6 Maxwell reduction and Regime A/B asymptotics numerically |
| 12-24 11:47 | preliminary check | Inspecting all 6 modes of L_omega(k) and Maxwell residuals |
| 12-24 11:48 | preliminary check | Testing Regime B spectrum at k=isb and finite-contrast polarization splitting |
| 12-24 11:49 | preliminary check | Verifying exact 6x6 Maxwell embedding and finite-contrast branch point |
| 12-24 15:52 | solver | Checking the Bloch variety milestones |
| 12-24 15:52 | solver | Analyzing high complex momentum geometry |
| 12-24 15:57 | solver | Verifying polarization and continuation estimates |
| 12-24 15:58 | solver | Writing the component-bound proof |
| 12-24 16:00 | solver | Auditing the proof and exact checks |
| 12-24 16:08 | solver | Testing and freezing the milestone package |
| 12-24 16:11 | reviewer | Reading release_v1 files and problem statement |
| 12-24 16:11 | reviewer | Running hygiene checks and verifying citations |
| 12-24 16:11 | reviewer | Running independent Python verification and adversarial tests |
| 12-24 16:17 | reviewer | Posting [ACCEPT] worker verdict for PC-90816 |
