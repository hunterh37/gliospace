#!/usr/bin/env python3
"""Build the visualization bundle from the ledger and seed facts.

  bundle.py public   -> viz/Bundle/public/case.json   (public facts only; safe to ship)
  bundle.py private  -> viz/Bundle/private/case.json  (adds results and artifact paths; gitignored)
"""
import json, pathlib, shutil, sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ledger


def main(mode):
    if mode not in ("public", "private"):
        ledger.die("mode is public or private")
    seed = ROOT / "research" / "seed"
    case = json.loads((seed / "case.public.json").read_text())
    out = ROOT / "viz" / "Bundle" / mode
    (out / "artifacts").mkdir(parents=True, exist_ok=True)
    hyps = []
    for h in ledger.everything():
        tier, unmet = ledger.gate_one(h)
        row = {"id": h["id"], "title": h["title"], "question": h.get("question", ""), "claim": h["claim"],
               "track": h["track"], "status": h["status"], "tier": tier, "viz": h.get("viz", ""),
               "prediction": h.get("prediction", ""), "kill_criterion": h.get("kill_criterion", "")}
        if mode == "private" or h["track"] == "public":
            r = h.get("result", {})
            row.update(summary=r.get("summary", ""), effect=r.get("effect", ""), uncertainty=r.get("uncertainty", ""),
                       controls=r.get("controls", []), replication=r.get("replication", ""), unmet=unmet,
                       citations=[c for c in h.get("citations", []) if c["verified"]],
                       reviews=h.get("reviews", []), artifacts=[])
            for f in r.get("artifacts", []):
                src = ROOT / f
                if src.is_file() and src.stat().st_size < 64 * 1024 * 1024:
                    shutil.copy2(src, out / "artifacts" / src.name)
                    row["artifacts"].append("artifacts/" + src.name)
        hyps.append(row)
    case["hypotheses"] = hyps
    case["bundle_mode"] = mode
    case["generated_at"] = ledger.now()
    (out / "case.json").write_text(json.dumps(case, indent=2) + "\n")
    print(out / "case.json", len(hyps), "hypotheses")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "public")
