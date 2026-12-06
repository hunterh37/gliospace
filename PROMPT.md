# Research session prompt

Launcher line to paste into a new Claude Code session opened in /Users/hunter/Dev/OpenAstro:

    Read PROMPT.md and execute it in full. Use a workflow: run the saved workflow research-cycle for each cycle. Work for up to 6 hours.

To spread the run across wake-ups, prefix the same line with `/loop`.

---

## Mission
Produce research results on Dan's case that a neuro-oncologist and the Research to the People grant reviewers can check,
then show the data and each result in 3D on iPhone and Vision Pro. The target is at least one result at tier `finding` on `python3
harness/ledger.py gate`. A session that ends with every hypothesis refuted, with clean evidence for each, has also
done its job; report it that way. Do not present a candidate or a lead as a finding anywhere.

Read first, in order: CLAUDE.md, notes/CONTEXT.md, notes/HANDOFF.md, viz/SPEC.md. They are the shared context.
Do not re-research what they state.

## Phase 0. Setup (target 20 minutes)
1. `python3 -m unittest tests/test_harness.py` must pass.
2. `uv sync`. If a dependency has no wheel, pin Python 3.12 in pyproject.toml and retry once.
3. Data. Run `python3 harness/inventory.py` and read notes/DATA_INVENTORY.md. If data/dan is empty or partial, follow
   notes/HANDOFF.md "Data" to finish the download. Read data/dan README.md and DATA_NOTES.md in full; they override
   assumptions in this repo. Then edit harness/datakeys.json so every key matches real file names, and rerun the inventory.
4. Public cohorts. Fetch what `public:` hypotheses need into data/public/ (see notes/CONTEXT.md). These run even if
   patient data is blocked.
5. Write what you learned about the data (formats, units, caveats from DATA_NOTES.md) into notes/CONTEXT.md under a
   new heading "Data notes". Subagents read it from there.

## Phase 1. Research cycles (repeat until time is up)
Each cycle:
1. `python3 harness/ledger.py next --n 3` lists runnable hypotheses by priority.
2. For each one not yet preregistered, write the prediction, the kill criterion and the analysis plan from
   notes/CONTEXT.md and the data documentation only. Do not open that hypothesis's data values first.
   `python3 harness/ledger.py prereg H### --prediction ... --kill ... --plan ...`
   A good prediction names a quantity, a direction and a threshold. A good kill criterion is a result that would
   make you drop the claim. The plan names the control and the second method.
3. Run the saved workflow `research-cycle` with args `{"ids": ["H###", ...]}`. It runs one analyst at a time, then a
   statistics skeptic, a biology skeptic and a literature sourcer per result.
4. `python3 harness/ledger.py gate`. For each candidate, read the unmet list and the skeptics' missing checks. If a
   missing check is cheap, add it to the analysis and rerun that hypothesis once. If a skeptic refuted it and the
   refutation holds, leave it as a candidate with the reason recorded.
5. New hypotheses. Results suggest follow-ups; add them with `ledger.py add` (state the parent in the rationale).
   Prefer hypotheses that join two data types nobody has joined: imaging with immune draws, peptides with cell states,
   copy number with expression. Cap at 6 new hypotheses per cycle.
6. Append three lines to notes/LOG.md: cycle number, hypotheses closed with status, what changed in the plan.
   Update notes/HANDOFF.md so a fresh session could continue.

Order of attack: H002 and H006 first (single-cell only, fast, high value), then H001, H004, H010, H012, then the
public replications H003, H007, H008, then the rest. If patient data is blocked, run the public track and the
literature hypothesis H018 while waiting.

Rules that keep the result real:
- An analysis that fails to run is `blocked` with the error. It is never reported as inconclusive.
- Probe-based single-cell data: confirm a probe exists for a gene before reading its zeros.
- Report n, effect, interval and detection limit for every result, negative ones included.
- One tumor sample from 2023. Say so in every summary that generalizes to the current tumor.
- If a result looks like a breakthrough, the next step is a harder attempt to break it: a third review with a new
  lens, a second dataset, a permutation test. Record all of it.

## Phase 2. 3D visualization (start when 4 hypotheses are closed, or at hour 3, whichever is first)
Follow viz/SPEC.md. Order:
1. Data explorer: the Cells scene from the `cells3d` export, then the Scan scene from the `scan` export.
2. Finding pieces: for each result at tier finding or candidate, design one 3D scene from that result and build it.
   Write two sentences in notes/LOG.md on what the scene shows that a flat figure does not. If you cannot, skip it.
Decoders live in a Swift package with headless tests. One build through buildq at the end of the phase, iOS simulator
destination, then one visionOS build only if the iOS build is clean. No captures.

## Phase 3. Report (last 30 minutes)
1. notes/REPORT.md: for each closed hypothesis, the claim, the preregistered prediction, the result with numbers, the
   controls, the replication, both reviews, tier, and what a clinician could do to check it outside this data.
   Then the open questions. Then a methods section that lets someone rerun everything. This file holds patient-level
   results and stays local.
2. notes/SUBMISSION.md: the same structure with patient-level values removed, for the public repo and the grant note.
3. `python3 harness/ledger.py gate` output pasted at the top of both.
4. Final chat line: gate counts, path to notes/REPORT.md, build result.

## Stop conditions
- 6 hours elapsed, or `ledger.py next` is empty and no new hypothesis survives a one-paragraph plausibility check.
- A missing credential or data access that no public-track work can route around. Record it in notes/HANDOFF.md.
