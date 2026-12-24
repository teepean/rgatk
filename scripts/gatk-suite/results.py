#!/usr/bin/env python3
"""List the test results of a run: results.py LOG_DIR (reads its report/testng-results.xml)."""
import collections, sys
import xml.etree.ElementTree as ET

rows = collections.OrderedDict()
for m in ET.parse(sys.argv[1] + "/report/testng-results.xml").iter("test-method"):
    if m.get("is-config") == "true":
        continue
    e = m.find("exception")
    msg = "" if e is None else e.get("class").split(".")[-1] + ": " + " ".join((e.findtext("message") or "").split())
    rows.setdefault((m.get("name"), m.get("status")), []).append(msg)
for (name, status), msgs in sorted(rows.items(), key=lambda r: (r[0][1], r[0][0])):
    print(f"{status}\t{len(msgs)}\t{name}\t" + " || ".join(sorted(set(x[:170] for x in msgs))[:4]))
