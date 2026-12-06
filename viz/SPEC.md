# 3D visualization spec

Research comes first. No Swift code is written until at least one hypothesis is closed with real exports on disk.
Two things get built after that, in one iPhone and Vision Pro target.

## Target
- One SwiftUI multiplatform app target `OpenAstro`, iOS 26 and visionOS 26, XcodeGen `viz/project.yml`,
  bundle ID `org.dicyaninlabs.openastro`. RealityKit on both platforms.
- It loads files exported by the analyses. It computes nothing about the patient and makes no network calls.
- Patient exports are imported at runtime from a local folder and excluded from backup. Nothing patient-derived is an app resource.

## A. Data explorer
Two 3D scenes over the raw data. No tabs for anything else.
- Scan. The MRI series in 3D across the 20 studies: brain surface, FLAIR, enhancing and cavity surfaces from the masks,
  a time scrubber, a cut plane, sequence toggle. iPhone: orbit and pinch, AR placement at 1:1. Vision Pro: volume at
  1:1 and 4x. Start with meshes. A Metal ray-marched volume is a later step.
- Cells. All single cells as a 3D point cloud (3D UMAP), colored by cell state or by any searched gene.

## B. Finding pieces
One purpose-built 3D scene per result that reaches tier `finding` or `candidate` on the gate. The scene is designed
from the result, after the result exists. It shows the measured quantity in the geometry where it lives (on the lesion
surface, on the cell cloud, along a chromosome) and states tier, effect, uncertainty and the kill criterion in one
panel. A refuted hypothesis can get a piece too when the refutation is the informative part.

## Exports written by analyses (research/out/H###/)
Binary files are little-endian with a JSON sidecar of the same name giving counts, units and value ranges.
- `scan`: per study `mesh_<studyDate>_<label>.bin` = float32 positions (xyz, mm, scanner RAS), uint32 triangle indices,
  float32 per-vertex scalar (NaN where undefined). Labels: brain, flair, enhancing, cavity.
- `cells3d`: `cells.bin` = float32 xyz, uint8 state index per cell; `genes/<GENE>.bin` = float32 expression per cell.
- `chain`, `karyotype`, `timeline`: JSON tables; shape is chosen by the analysis and documented in its sidecar.

## Rules
- Tier words appear exactly as `harness/ledger.py gate` prints them.
- Every number shown links to its source file and analysis script.
- No decorative 3D, no props, no subtitles under titles. First-launch notice: research use, no medical advice.
- DEBUG builds wire DicyaninStageDirector routes, one per scene. One build per prompt through buildq.
