#!/usr/bin/env python3
"""Replace Git LFS pointer files of a GATK checkout with their content.

usage: fetch-lfs.py GATK_CHECKOUT PATTERN_FILE [--dry-run]

PATTERN_FILE has one path or fnmatch pattern per line, relative to the checkout; '#' starts a
comment. Uses the LFS batch API of broadinstitute/gatk directly, so git-lfs is not needed. Files
already fetched are skipped, and every download is checked against its pointer's SHA-256.
"""
import fnmatch, hashlib, json, os, re, sys, urllib.request

API = "https://github.com/broadinstitute/gatk.git/info/lfs/objects/batch"
MEDIA = "application/vnd.git-lfs+json"


def pointer(path):
    if os.path.islink(path) or os.path.getsize(path) > 200:
        return None
    with open(path, "rb") as f:
        text = f.read()
    m = re.fullmatch(rb"version https://git-lfs\S+\noid sha256:([0-9a-f]{64})\nsize (\d+)\n", text)
    return (m[1].decode(), int(m[2])) if m else None


def main():
    args = [a for a in sys.argv[1:] if a != "--dry-run"]
    if len(args) != 2:
        sys.exit(__doc__)
    root, patterns = args[0], []
    with open(args[1]) as f:
        for line in f:
            line = line.split("#")[0].strip()
            if line:
                patterns.append(line)
    files = []
    for top in ("src/test/resources/large", "src/main/resources/large"):
        for d, _, names in os.walk(os.path.join(root, top)):
            files += [os.path.relpath(os.path.join(d, n), root) for n in names]
    wanted = {}
    for p in patterns:
        hits = fnmatch.filter(files, p)
        if not hits:
            sys.exit(f"no file matches {p}")
        for h in hits:
            ptr = pointer(os.path.join(root, h))
            if ptr:
                wanted[h] = ptr
    print(f"{len(wanted)} files to fetch, {sum(s for _, s in wanted.values()) / 1e6:.1f} MB", flush=True)
    if "--dry-run" in sys.argv:
        for n, (_, s) in sorted(wanted.items(), key=lambda x: -x[1][1]):
            print(f"{s / 1e6:9.1f} MB  {n}")
        return
    items = sorted(wanted.items())
    for i in range(0, len(items), 50):
        chunk = items[i:i + 50]
        body = json.dumps({"operation": "download", "transfers": ["basic"],
                           "objects": [{"oid": o, "size": s} for _, (o, s) in chunk]}).encode()
        req = urllib.request.Request(API, body, {"Accept": MEDIA, "Content-Type": MEDIA})
        with urllib.request.urlopen(req) as r:
            links = {o["oid"]: o for o in json.load(r)["objects"]}
        for name, (oid, size) in chunk:
            if "actions" not in links[oid]:
                sys.exit(f"{name}: {links[oid].get('error')}")
            act = links[oid]["actions"]["download"]
            dest = os.path.join(root, name)
            tmp = dest + ".part"
            h = hashlib.sha256()
            with urllib.request.urlopen(urllib.request.Request(act["href"], headers=act.get("header", {}))) as r, \
                    open(tmp, "wb") as out:
                while block := r.read(1 << 20):
                    h.update(block)
                    out.write(block)
            if h.hexdigest() != oid:
                sys.exit(f"{name}: SHA-256 mismatch, left as {tmp}")
            os.replace(tmp, dest)
            print(f"{size / 1e6:9.1f} MB  {name}", flush=True)


main()
