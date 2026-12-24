#!/usr/bin/env python3
"""Compare the calls of a GATK run and an rgatk run of the suite: compare.py GATK_LOG RGATK_LOG

One line per call: same, refused, DIFFERENT, BOTH_FAIL, ONLY_GATK_FAILS or ONLY_RGATK_FAILS.
Headers and records are compared as text, without the ##GATKCommandLine line.
"""
import collections, gzip, os, sys


def text(d):
    for name in ("output.vcf", "output.vcf.gz"):
        p = os.path.join(d, name)
        if os.path.exists(p):
            with (gzip.open if p.endswith(".gz") else open)(p, "rt") as f:
                lines = [l for l in f if not l.startswith("##GATKCommandLine")]
            return [l for l in lines if l[0] == "#"], [l for l in lines if l[0] != "#"]
    return None


def read(d, name):
    p = os.path.join(d, name)
    return open(p, errors="replace").read().strip() if os.path.exists(p) else ""


def main():
    a, b = sys.argv[1:3]
    count = collections.Counter()
    for call in sorted(set(os.listdir(a)) | set(os.listdir(b))):
        x, y = os.path.join(a, call), os.path.join(b, call)
        if not (os.path.isdir(x) and os.path.isdir(y)):
            verdict, note = "ONE_SIDE", "in " + (a if os.path.isdir(x) else b)
        elif read(y, "args").split("\n")[0] not in ("HaplotypeCaller", "GenotypeGVCFs"):
            continue
        else:
            ex, ey, note = read(x, "exit"), read(y, "exit"), ""
            err = [l for l in read(y, "stderr").split("\n") if l]
            if ey == "2":
                verdict, note = "refused", err[0] if err else ""
            elif ex != "0" or ey != "0":
                verdict = ("BOTH_FAIL" if ex != "0" and ey != "0" else
                           "ONLY_GATK_FAILS" if ex != "0" else "ONLY_RGATK_FAILS")
                note = f"gatk: {read(x, 'stderr')[:150]} | rgatk: {err[-1][:150] if err else ''}"
            else:
                tx, ty = text(x), text(y)
                if tx is None or ty is None:
                    verdict, note = "NO_OUTPUT", f"gatk {tx is not None}, rgatk {ty is not None}"
                elif tx == ty:
                    verdict, note = "same", f"{len(tx[1])} records"
                else:
                    ca, cb = collections.Counter(tx[1]), collections.Counter(ty[1])
                    verdict = "DIFFERENT"
                    note = (f"{len(tx[1])} records, {sum((ca - cb).values())} only gatk, "
                            f"{sum((cb - ca).values())} only rgatk, header {'same' if tx[0] == ty[0] else 'differs'}")
        count[verdict] += 1
        print(f"{verdict}\t{call}\t{note}")
    print(dict(count))


main()
