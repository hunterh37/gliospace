# OpenAstro

Auto-researcher harness for one open patient case (Dan, grade 4 IDH-mutant astrocytoma), with 3D visualization
of the data and of each result on iPhone and Vision Pro.
Read notes/CONTEXT.md and notes/HANDOFF.md before any work. Do not re-explore what they already state.

## Patient data (hard)
- Patient files live in data/, research/out/ and viz/Bundle/private/. Both are gitignored. Never move patient content elsewhere.
- No patient content leaves the machine: no uploads, no pastes into web searches, no Artifacts, no remote git.
- Web searches use gene names, drug names and general terms. harness/cite.py sends a PMID and nothing else.
- Public facts are the ones in research/seed/case.public.json (from openastrocytoma.com). Anything else is private.
- The Drive link is in data/ACCESS.local.md. Never copy it into a tracked file.
- No git remote and no push without a request from the user.

## Evidence standard (hard)
- Every hypothesis is a file in research/ledger/. Use harness/ledger.py for every change; never hand-edit status.
- Order: add, prereg (prediction, kill criterion, plan), start, result, review, cite, novelty. The CLI enforces it.
- The prediction and kill criterion are written before the data for that hypothesis is opened, and never edited after.
- A refuted or inconclusive result is recorded and reported with the same care as a supported one.
- "Finding" means `ledger.py gate` prints tier finding: preregistered, effect with uncertainty, a control,
  a replication, two adversarial reviews with no refutation, a verbatim-verified citation, a novelty search.
  Anything less is a candidate or a lead and is named that way everywhere, including the 3D views.
- One tumor, one patient. No causal or treatment claims. Outputs are leads for a neuro-oncologist to evaluate.
- Report detection limits with every negative result.
- No invented numbers. A value that was not computed or read from a file is written as unknown.

## Compute
- Python env: `uv sync` once, then `.venv/bin/python`. Harness scripts are stdlib-only and run on any python3.
- Analyses are CPU-bound. One process at a time. No background fan-out. Heavy jobs (over ~1 minute) go through
  `~/.claude/scripts/buildq -- .venv/bin/python <script>`.
- Each analysis is research/analyses/H###_<slug>.py and writes only to research/out/H###/.
- Seeds are fixed. Each script prints the input file hashes it used.

## Subagents
- Main session orchestrates: picks hypotheses, preregisters, launches the saved workflow `research-cycle`, reads the gate.
- One subagent, one hypothesis or one 3D scene. Subagents never spawn subagents.
- Analysts never preregister. Skeptics never run the analysis they judge.

## Visualization
- Spec: viz/SPEC.md. Research first; no Swift code before a hypothesis is closed with exports on disk.
- Bundle ID org.dicyaninlabs.openastro. XcodeGen. iOS first, visionOS second, shared SwiftUI and RealityKit.
- The app displays exported files. It computes nothing about the patient.
- Global build policy applies: one build per prompt, through buildq, when the change set is complete.
