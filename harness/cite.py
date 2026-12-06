#!/usr/bin/env python3
"""Verify that a quote appears verbatim in a PubMed title or abstract. Sends only the PMID."""
import re, sys, urllib.request

URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=%s&rettype=abstract&retmode=text"


def norm(s):
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def fetch(pmid):
    if not re.fullmatch(r"\d{1,9}", str(pmid)):
        raise ValueError("PMID must be digits")
    with urllib.request.urlopen(URL % pmid, timeout=30) as r:
        return r.read().decode("utf-8", "replace")


def verify(pmid, quote, text=None):
    if len(norm(quote).split()) < 4:
        return False, "quote under 4 words"
    try:
        text = text if text is not None else fetch(pmid)
    except Exception as e:
        return False, "fetch failed: %s" % e
    return (True, "") if norm(quote) in norm(text) else (False, "quote not in abstract")


if __name__ == "__main__":
    ok, why = verify(sys.argv[1], sys.argv[2])
    print("verified" if ok else "NOT verified: " + why)
    sys.exit(0 if ok else 1)
