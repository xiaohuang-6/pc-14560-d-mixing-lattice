#!/usr/bin/env python3
"""Pure-stdlib schema & internal-consistency validator for data/errata_ledger.json."""
from __future__ import annotations

import json
import sys
from pathlib import Path

REQUIRED_KEYS = {"id", "source", "location", "severity", "summary", "correction", "verification_method"}
VALID_SEVERITIES = {"major", "moderate", "minor"}


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    ledger_path = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "data" / "errata_ledger.json"
    data = json.loads(ledger_path.read_text())
    entries = data["entries"]
    assert isinstance(entries, list) and len(entries) > 0, "Empty errata ledger"
    assert data["count"] == len(entries), "Count mismatch in errata_ledger.json"

    seen = set()
    sev_counts = {"major": 0, "moderate": 0, "minor": 0}
    for e in entries:
        missing = REQUIRED_KEYS - set(e.keys())
        assert not missing, f"{e.get('id')} missing keys: {missing}"
        eid = e["id"]
        assert eid not in seen, f"Duplicate erratum id: {eid}"
        seen.add(eid)
        sev = e["severity"]
        assert sev in VALID_SEVERITIES, f"Invalid severity {sev} for {eid}"
        sev_counts[sev] += 1
        assert e["source"] and e["location"] and e["summary"] and e["correction"], f"Blank field in {eid}"
        assert e["literal_verified"] is True, f"Unverified erratum {eid}"

    assert data["severity_counts"] == sev_counts, f"Severity counts mismatch: {sev_counts}"
    refs = data.get("suggested_refinements", [])
    assert isinstance(refs, list), "suggested_refinements must be a list"
    assert data.get("suggested_refinement_count", len(refs)) == len(refs), "suggested_refinement_count mismatch"
    ref_ids = []
    for r in refs:
        missing = REQUIRED_KEYS - set(r.keys())
        assert not missing, f"{r.get('id')} missing keys: {missing}"
        rid = r["id"]
        assert rid not in seen, f"Duplicate id across errata/refinements: {rid}"
        seen.add(rid)
        assert r["severity"] == "suggested_refinement", f"Invalid refinement severity for {rid}"
        assert r.get("status") == "withdrawn_as_erratum_offered_as_suggested_refinement", f"Unexpected status for {rid}"
        assert r.get("reason_withdrawn"), f"Missing reason_withdrawn for {rid}"
        assert r["source"] and r["location"] and r["summary"] and r["correction"], f"Blank field in {rid}"
        assert r["literal_verified"] is True, f"Unverified refinement {rid}"
        ref_ids.append(rid)
    ref_tag = f" suggested_refinements={len(refs)}" + (f" (withdrawn_from_errata={','.join(ref_ids)})" if ref_ids else "")
    print(f"ERRATA_LEDGER_VALIDATED={len(entries)}/{len(entries)} major={sev_counts['major']} moderate={sev_counts['moderate']} minor={sev_counts['minor']}{ref_tag}")


if __name__ == "__main__":
    main()
