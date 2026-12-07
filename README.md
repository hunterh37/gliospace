# Gliospace

AI research on one open brain tumor case, with an iPhone and Vision Pro app to see the data and results in 3D.

The first case is Dan, who has a grade 4 IDH-mutant astrocytoma and has shared his medical data at
[openastrocytoma.com](https://www.openastrocytoma.com/). The research engine (OpenAstro) and the 3D app (Gliospace)
are written so the same steps can run on another patient's open data.

Research use only. Nothing here is medical advice.

## What we built

**OpenAstro, the research engine.** Each idea goes into a ledger as a hypothesis. Before the data for it is opened,
the hypothesis gets a written prediction and a kill test: a result that would make us drop it. An analysis script
runs, two AI reviewers (statistics and biology) try to refute the result, and a citation is checked word for word
against PubMed. The ledger gate then assigns a tier: refuted, inconclusive, candidate or finding. A finding needs a
control, a replication and two reviews with no refutation.

![Research loop](docs/pipeline.svg)

**Gliospace, the 3D app.** One SwiftUI and RealityKit app for iPhone and Vision Pro. It loads the analysis exports
from a local folder and shows:

- the MRI lesion surface across 20 scans, colored by how far it moved between scans;
- every single cell from the tumor sample as a 3D point cloud, colored by cell type or by any exported gene;
- T-cell responses per peptide pool and blood draw as 3D bars;
- the ledger, with each hypothesis and its tier.

On Vision Pro the brain volume can be placed at true size in the room. The app computes nothing about the patient and
makes no network calls.

## What we found in Dan's data

Nine hypotheses were closed in the first session. None reached tier finding. Two are candidates.

![Ledger tiers](docs/tiers.svg)

The work followed one question: can Dan's immune system see the tumor, and by which route?

![Chain of reasoning](docs/chain.svg)

| ID | Hypothesis | Tier | Result in one line |
|---|---|---|---|
| H001 | Class I loss is not explained by a genetic lesion | inconclusive | No damaging variant or deletion at the class I genes; the allelic-imbalance test could not run. |
| H002 | Class I expression depends on tumor cell state | inconclusive | HLA-A, B and C have no probes in the single-cell panel; on the genes present the direction fits. |
| H004 | The peptide visibility chain breaks before the tumor | refuted | Few class I peptides had a broken link, far below the predicted count. |
| H005 | The CD4 (class II) route is open | candidate | Immune cells express the class II machinery; class II peptides respond more often than class I. |
| H006 | The bulk NK estimate is a neural-lineage artifact | refuted | No NK-score gene qualified under the preregistered rule. |
| H009 | Vaccine responses change at treatment boundaries | inconclusive | The rise rests on one pool in one draw; the median fell. |
| H010 | The lesion boundary moves within measurement noise | inconclusive | No interval crossed the band, but an injected bulge was rarely detected, so the test is weak. |
| H012 | The RNA disagreement between two labs is technical | inconclusive | Gene length and GC content do not explain it. |
| H019 | The class II advantage holds per pool and draw | candidate | Class II pools respond by CD4 more often than class I pools by CD8, in every draw. |

All tissue results come from one tumor sample taken at one timepoint. They describe that sample, not the current
tumor, and support no causal or treatment claim. They are leads for a neuro-oncologist to evaluate. Numeric effects,
intervals and detection limits stay in the local report because they are patient-level values.

## Next

- Replicate H002 and H005 in public IDH-mutant astrocytoma cohorts (hypotheses H003, H007, H008).
- Test class I loss directly (HLA loss of heterozygosity) when raw sequencing reads are available.
- Run the same engine and app on another open case.

## Run it

```sh
uv sync                                   # Python 3.12 env for analyses
python3 -m unittest tests/test_harness.py # harness tests
python3 harness/ledger.py gate            # tiers for every hypothesis
python3 harness/ledger.py next --n 3      # what to run next
```

App: `cd viz && xcodegen generate`, open `OpenAstro.xcodeproj`, run on an iOS 26 or visionOS 26 simulator, then
`viz/tools/stage_exports.sh` copies local exports into the simulator. Decoder tests: `swift test` in `viz/OpenAstroKit`.

## Repo layout

| Path | Contents |
|---|---|
| `harness/` | Ledger CLI, PubMed citation check, data inventory, bundle export (stdlib Python) |
| `research/analyses/` | One script per hypothesis, fixed seeds |
| `viz/App/` | SwiftUI and RealityKit app for iPhone and Vision Pro |
| `viz/OpenAstroKit/` | Swift package that decodes the exports, with headless tests |
| `docs/` | Diagrams in this README |
| `PROMPT.md`, `CLAUDE.md` | The research session prompt and the rules every session follows |

## Data and privacy

Patient data, analysis outputs, the ledger with results and the notes are kept on the local machine and are not in
this repository. Web searches use gene and drug names only, and the citation check sends a PubMed ID and nothing else.
