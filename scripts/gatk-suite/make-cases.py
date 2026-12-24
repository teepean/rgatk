#!/usr/bin/env python3
"""Turn the commands of a baseline run into rgatk's own case list.

usage: make-cases.py GATK_CHECKOUT RGATK OUT_DIR GATK_LOG...

Every distinct HaplotypeCaller and GenotypeGVCFs command GATK ran is run with rgatk and sorted:
same:GOLDEN (records and header equal GATK's), refused (exit 2 whatever the files hold),
refused-input (an input outside rgatk's scope), error (both fail) or DIFFERENT. Writes
OUT_DIR/cases.tsv (name, expectation, arguments with {SUITE} for the test resources) and GATK's
outputs, OUT_DIR/GOLDEN, once each; prints the commands that need attention.
"""
import collections, concurrent.futures, glob, os, re, subprocess, sys, tempfile

SCOPE = re.compile(r"supports single-sample gVCFs|gendb|sites-only|has no samples|more than one sample")


def lines(path):
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return [l for l in f if not l.startswith("##GATKCommandLine")]


def main():
    root, rgatk, out, *logs = (os.path.abspath(a) for a in sys.argv[1:])
    res = root + "/src/test/resources"
    cases, seen = [], set()
    calls = [(log, c) for log in logs for c in os.listdir(log)]
    for log, call in sorted(calls, key=lambda c: (re.sub(r"\d+$", "", c[1]), int((re.findall(r"\d+$", c[1]) or [0])[0]))):
        d = os.path.join(log, call)
        if not os.path.exists(d + "/args"):
            continue
        args = open(d + "/args").read().rstrip("\n").split("\n")
        if args[0] not in ("HaplotypeCaller", "GenotypeGVCFs"):
            continue
        norm, i, compressed = [args[0]], 1, False
        while i < len(args):
            a = args[i]
            if re.fullmatch(r"-{1,2}(O|output)", a):
                compressed = args[i + 1].endswith(".gz")
                i += 2
            elif re.fullmatch(r"-{1,2}(pairHMM|pair-hmm-implementation)", a) and args[i + 1] == "LOGLESS_CACHING":
                i += 2  # rgatk's only PairHMM
            elif a == "--verbosity":
                i += 2
            else:
                a = re.sub(r"(?:(?:file://)?" + re.escape(root) + r"/)?src/test/resources", "{SUITE}", a)
                norm.append(re.sub(r"\S*/var/folders/\S*/", "{TMP}/", a))
                i += 1
        key = tuple(re.sub(r"\{TMP\}/\S+", "{TMP}/x", a) for a in norm)
        if key in seen:
            continue
        seen.add(key)
        cases.append((re.sub("IntegrationTest", "", call), list(key), d, compressed))

    tmp = tempfile.mkdtemp(prefix="gatk-suite-")

    def run(case):
        name, args, d, compressed = case
        vcf = f"{tmp}/{name}.vcf"
        cmd = [rgatk] + [a.replace("{SUITE}", res) for a in args] + ["-O", vcf]
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
        msg = p.stdout.strip().split("\n")[0]
        gatk_ok = open(d + "/exit").read().strip() == "0"
        if p.returncode == 2:
            none = [a.replace("{SUITE}", tmp + "/none") for a in args]
            q = subprocess.run([rgatk] + none + ["-O", vcf], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return name, "refused" if q.returncode == 2 else "refused-input", args, msg
        if p.returncode == 1 and SCOPE.search(p.stdout):
            return name, "refused-input", args, msg
        if p.returncode != 0:
            return name, "error" if not gatk_ok else "DIFFERENT", args, msg
        if not gatk_ok:
            return name, "DIFFERENT", args, "GATK fails: " + open(d + "/stderr").read()[:200]
        if compressed:
            return name, "DIFFERENT", args, "compressed output: compare by hand"
        a, b = lines(d + "/output.vcf"), lines(vcf)
        if a == b:
            return name, "same", args, ""
        ra, rb = ([l for l in x if l[0] != "#"] for x in (a, b))
        return name, "DIFFERENT", args, f"records {'same' if ra == rb else 'differ'}, header {'same' if [l for l in a if l[0] == '#'] == [l for l in b if l[0] == '#'] else 'differs'}"

    with concurrent.futures.ThreadPoolExecutor(4) as ex:
        results = list(ex.map(run, cases))
    os.makedirs(out, exist_ok=True)
    for old in glob.glob(out + "/*.vcf"):
        os.remove(old)
    goldens, dirs = {}, {c[0]: c[2] for c in cases}
    for i, (name, verdict, args, msg) in enumerate(results):
        if verdict == "same":
            text = "".join(lines(dirs[name] + "/output.vcf"))
            golden = goldens.setdefault(text, name + ".vcf")
            results[i] = (name, "same:" + golden, args, msg)
    for text, golden in goldens.items():
        with open(f"{out}/{golden}", "w") as f:
            f.write(text)
    with open(out + "/cases.tsv", "w") as f:
        f.write("# name\texpect\targuments (make-cases.py)\n")
        for name, verdict, args, _ in results:
            f.write("\t".join([name, verdict] + args) + "\n")
    for name, verdict, args, msg in results:
        if verdict == "DIFFERENT":
            print(name, "|", msg, "|", " ".join(args))
    print(dict(collections.Counter((a[0], v.split(":")[0]) for _, v, a, _ in results)))


main()
