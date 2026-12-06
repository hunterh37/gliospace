#!/usr/bin/env python3
"""Hypothesis ledger. Stdlib only. One JSON file per hypothesis in research/ledger/.

Order is enforced: add -> prereg -> start -> result -> review. A result cannot be
recorded without a preregistered prediction and kill criterion, and artifacts must exist.
"""
import argparse, datetime, glob, json, os, pathlib, sys

ROOT = pathlib.Path(os.environ.get("HARNESS_ROOT", pathlib.Path(__file__).resolve().parents[1]))
LEDGER = pathlib.Path(os.environ.get("HARNESS_LEDGER", ROOT / "research" / "ledger"))
DATAKEYS = pathlib.Path(__file__).resolve().parent / "datakeys.json"
OPEN = ("proposed", "preregistered", "running", "blocked")
CLOSED = ("supported", "refuted", "inconclusive")


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="microseconds")


def die(msg):
    print("error: " + msg, file=sys.stderr)
    sys.exit(2)


def path(hid):
    return LEDGER / (hid + ".json")


def load(hid):
    p = path(hid)
    if not p.exists():
        die("no hypothesis " + hid)
    return json.loads(p.read_text())


def save(h, event):
    h.setdefault("history", []).append({"at": now(), "event": event})
    LEDGER.mkdir(parents=True, exist_ok=True)
    path(h["id"]).write_text(json.dumps(h, indent=2) + "\n")


def everything():
    return [json.loads(p.read_text()) for p in sorted(LEDGER.glob("H*.json"))]


def have(key):
    if key == "none":
        return True
    globs = json.loads(DATAKEYS.read_text()).get(key)
    if globs is None:
        die("unknown data key %s (edit harness/datakeys.json)" % key)
    return any(glob.glob(str(ROOT / g), recursive=True) for g in globs)


def missing_needs(h):
    return [k for k in h.get("needs", []) if not have(k)]


def gate_one(h):
    """Returns (tier, list of unmet conditions). Tiers: finding, candidate, lead, refuted, inconclusive."""
    st = h["status"]
    if st in ("refuted", "inconclusive"):
        return st, []
    if st != "supported":
        return "lead", ["status is " + st]
    unmet = []
    r = h.get("result", {})
    if not h.get("prereg_at") or h["prereg_at"] >= r.get("at", ""):
        unmet.append("preregistration must precede result")
    if not r.get("effect") or not r.get("uncertainty"):
        unmet.append("effect and uncertainty required")
    if not r.get("controls"):
        unmet.append("at least one negative or positive control")
    if not r.get("replication"):
        unmet.append("replication by a second method or dataset")
    if not r.get("artifacts"):
        unmet.append("artifact files")
    rv = h.get("reviews", [])
    if len(rv) < 2:
        unmet.append("two adversarial reviews (have %d)" % len(rv))
    if any(x["refuted"] for x in rv):
        unmet.append("a review refuted it")
    cites = h.get("citations", [])
    if not cites:
        unmet.append("at least one verified citation")
    if any(not c["verified"] for c in cites):
        unmet.append("unverified citation")
    if "novelty" not in h:
        unmet.append("novelty search")
    return ("finding" if not unmet else "candidate"), unmet


def next_id():
    ids = [int(p.stem[1:]) for p in LEDGER.glob("H*.json")]
    return "H%03d" % (max(ids) + 1 if ids else 1)


def cmd_add(a):
    h = {"id": next_id(), "title": a.title, "track": a.track, "question": a.question, "claim": a.claim,
         "rationale": a.rationale or "", "needs": a.needs or ["none"], "priority": a.priority,
         "status": "proposed", "viz": a.viz or ""}
    save(h, "added")
    print(h["id"])


def cmd_seed(a):
    if list(LEDGER.glob("H*.json")) and not a.force:
        die("ledger not empty; pass --force to append")
    for s in json.loads(pathlib.Path(a.file).read_text()):
        h = dict(s, id=next_id(), status="proposed")
        h.setdefault("needs", ["none"])
        save(h, "seeded")
        print(h["id"], h["title"])


def cmd_list(a):
    for h in everything():
        tier, _ = gate_one(h)
        miss = missing_needs(h)
        print("%s p%d %-13s %-9s %s%s" % (h["id"], h["priority"], h["status"], tier, h["title"],
                                         "  [needs " + ",".join(miss) + "]" if miss else ""))


def cmd_show(a):
    print(json.dumps(load(a.id), indent=2))


def cmd_next(a):
    rows = [h for h in everything() if h["status"] in ("proposed", "preregistered", "running") and not missing_needs(h)]
    rows.sort(key=lambda h: (-h["priority"], h["id"]))
    out = [{"id": h["id"], "title": h["title"], "status": h["status"], "priority": h["priority"]} for h in rows[:a.n]]
    print(json.dumps(out))


def cmd_prereg(a):
    h = load(a.id)
    if "result" in h:
        die("result already recorded; preregistration is closed")
    h.update(prediction=a.prediction, kill_criterion=a.kill, analysis_plan=a.plan, prereg_at=now(), status="preregistered")
    save(h, "preregistered")


def cmd_start(a):
    h = load(a.id)
    if not h.get("prereg_at"):
        die("preregister first")
    if missing_needs(h):
        die("missing data: " + ",".join(missing_needs(h)))
    h["status"] = "running"
    save(h, "started")


def cmd_block(a):
    h = load(a.id)
    h["status"] = "blocked"
    h["blocked_reason"] = a.reason
    save(h, "blocked: " + a.reason)


def cmd_result(a):
    h = load(a.id)
    if not h.get("prereg_at"):
        die("preregister first")
    for f in a.artifact or []:
        if not (ROOT / f).exists():
            die("artifact not found: " + f)
    h["result"] = {"at": now(), "summary": a.summary, "effect": a.effect or "", "uncertainty": a.uncertainty or "",
                   "n": a.n or "", "artifacts": a.artifact or [], "controls": a.control or [],
                   "replication": a.replication or ""}
    h["status"] = a.status
    h["reviews"] = []
    save(h, "result: " + a.status)


def cmd_review(a):
    h = load(a.id)
    if "result" not in h:
        die("no result to review")
    h.setdefault("reviews", []).append({"at": now(), "lens": a.lens, "refuted": a.refuted == "yes",
                                        "reason": a.reason, "missing": a.missing or []})
    save(h, "review %s refuted=%s" % (a.lens, a.refuted))


def cmd_cite(a):
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    import cite
    h = load(a.id)
    ok, why = cite.verify(a.pmid, a.quote)
    h.setdefault("citations", []).append({"pmid": a.pmid, "quote": a.quote, "verified": ok, "checked_at": now()})
    save(h, "citation %s verified=%s" % (a.pmid, ok))
    print("verified" if ok else "NOT verified: " + why)
    sys.exit(0 if ok else 1)


def cmd_novelty(a):
    h = load(a.id)
    h["novelty"] = {"searched_at": now(), "known": a.known == "yes", "notes": a.notes}
    save(h, "novelty known=%s" % a.known)


def cmd_gate(a):
    rows = []
    for h in everything():
        tier, unmet = gate_one(h)
        rows.append({"id": h["id"], "title": h["title"], "status": h["status"], "tier": tier, "unmet": unmet})
    if a.json:
        print(json.dumps(rows, indent=2))
        return
    counts = {}
    for r in rows:
        counts[r["tier"]] = counts.get(r["tier"], 0) + 1
        if r["tier"] in ("finding", "candidate"):
            print("%s %-9s %s" % (r["id"], r["tier"], r["title"]))
            for u in r["unmet"]:
                print("      unmet: " + u)
    print(" ".join("%s=%d" % kv for kv in sorted(counts.items())))


def main():
    p = argparse.ArgumentParser(prog="ledger")
    s = p.add_subparsers(dest="cmd", required=True)
    x = s.add_parser("add"); x.add_argument("--title", required=True); x.add_argument("--claim", required=True)
    x.add_argument("--track", choices=["dan", "public"], required=True); x.add_argument("--question", default="")
    x.add_argument("--rationale"); x.add_argument("--needs", action="append"); x.add_argument("--priority", type=int, default=3)
    x.add_argument("--viz"); x.set_defaults(f=cmd_add)
    x = s.add_parser("seed"); x.add_argument("file"); x.add_argument("--force", action="store_true"); x.set_defaults(f=cmd_seed)
    x = s.add_parser("list"); x.set_defaults(f=cmd_list)
    x = s.add_parser("show"); x.add_argument("id"); x.set_defaults(f=cmd_show)
    x = s.add_parser("next"); x.add_argument("--n", type=int, default=3); x.set_defaults(f=cmd_next)
    x = s.add_parser("prereg"); x.add_argument("id"); x.add_argument("--prediction", required=True)
    x.add_argument("--kill", required=True); x.add_argument("--plan", required=True); x.set_defaults(f=cmd_prereg)
    x = s.add_parser("start"); x.add_argument("id"); x.set_defaults(f=cmd_start)
    x = s.add_parser("block"); x.add_argument("id"); x.add_argument("--reason", required=True); x.set_defaults(f=cmd_block)
    x = s.add_parser("result"); x.add_argument("id"); x.add_argument("--status", choices=CLOSED, required=True)
    x.add_argument("--summary", required=True); x.add_argument("--effect"); x.add_argument("--uncertainty"); x.add_argument("--n")
    x.add_argument("--artifact", action="append"); x.add_argument("--control", action="append"); x.add_argument("--replication")
    x.set_defaults(f=cmd_result)
    x = s.add_parser("review"); x.add_argument("id"); x.add_argument("--lens", required=True)
    x.add_argument("--refuted", choices=["yes", "no"], required=True); x.add_argument("--reason", required=True)
    x.add_argument("--missing", action="append"); x.set_defaults(f=cmd_review)
    x = s.add_parser("cite"); x.add_argument("id"); x.add_argument("--pmid", required=True); x.add_argument("--quote", required=True)
    x.set_defaults(f=cmd_cite)
    x = s.add_parser("novelty"); x.add_argument("id"); x.add_argument("--known", choices=["yes", "no"], required=True)
    x.add_argument("--notes", required=True); x.set_defaults(f=cmd_novelty)
    x = s.add_parser("gate"); x.add_argument("--json", action="store_true"); x.set_defaults(f=cmd_gate)
    a = p.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
