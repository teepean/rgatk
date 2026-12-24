#!/usr/bin/env python3
"""GenotypeGVCFs cases without the option GATK's test helper adds to nearly every command.

usage: derive-ggvcf.py GATK_CHECKOUT CASES_TSV RGATK GATK_COMMAND LOG_DIR

--allow-old-rms-mapping-quality-annotation-data only matters for gVCFs with the old RAW_MQ. For
every refused command that has it, run rgatk without it; when rgatk takes the input, run GATK on the same
command and save it to LOG_DIR in the layout make-cases.py reads.
"""
import os, re, subprocess, sys, tempfile

SCOPE = re.compile(r"supports single-sample gVCFs|sites-only|has no samples")
FLAG = "--allow-old-rms-mapping-quality-annotation-data"
root, cases, rgatk, gatk, log = (os.path.abspath(a) for a in sys.argv[1:6])
tmp = tempfile.mkdtemp(prefix="gatk-suite-")
seen = set()
for line in open(cases):
    name, verdict, *args = line.rstrip("\n").split("\t")
    if verdict != "refused" or args[0] != "GenotypeGVCFs" or FLAG not in args or "{TMP}" in line:
        continue
    args = [a.replace("{SUITE}", root + "/src/test/resources") for a in args if a != FLAG]
    if tuple(args) in seen:
        continue
    seen.add(tuple(args))
    p = subprocess.run([rgatk] + args + ["-O", tmp + "/r.vcf"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode == 2 or SCOPE.search(p.stdout):
        print("refused", name, p.stdout.strip().split("\n")[0][:170])
        continue
    d = os.path.join(log, name.replace(".", "NoOldMq.", 1))
    os.makedirs(d, exist_ok=True)
    with open(d + "/args", "w") as f:
        f.write("\n".join(args + ["-O", d + "/output.vcf"]) + "\n")
    g = subprocess.run([gatk] + args + ["-O", d + "/output.vcf"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    open(d + "/exit", "w").write(("0" if g.returncode == 0 else "1") + "\n")
    err = [l for l in g.stdout.split("\n") if "USER ERROR" in l or "Exception" in l]
    open(d + "/stderr", "w").write("\n".join(err[:3]) + "\n")
    print(f"gatk {g.returncode} rgatk {p.returncode}", name, (err or [""])[0][:170], flush=True)
