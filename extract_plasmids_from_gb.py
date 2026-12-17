#!/usr/bin/env python3
"""Extract plasmid records from GenBank files, one file per plasmid.

A record is kept when it carries a /plasmid qualifier in its source
feature. Output is written to <outdir>/<sample>_<plasmid>.gbk, where
<sample> comes from the input file name.

Usage: extract_plasmids_from_gb.py file.gbk [file2.gbk ...] [-o OUTDIR]
"""

import argparse
import os
import re
from collections import defaultdict

PLASMID_RE = re.compile(r'^\s+/plasmid="([^"]+)"', re.MULTILINE)

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("gbk", nargs="+", help="annotated genomes in GenBank format")
parser.add_argument("-o", "--outdir", default="gb_plasmid",
                    help="output directory (default: gb_plasmid)")
args = parser.parse_args()

os.makedirs(args.outdir, exist_ok=True)

for in_gbk in args.gbk:
    sample = re.sub(r"\.(gbk|gbff|gb)$", "", os.path.basename(in_gbk))

    with open(in_gbk) as handle:
        text = handle.read()

    # Normalise line endings and make sure the file ends with a record separator
    text = text.replace("\r\n", "\n")
    if not text.endswith("\n"):
        text += "\n"

    # Each GenBank record ends with a line containing only //
    plasmids = defaultdict(list)
    for record in text.split("\n//\n"):
        if not record.strip():
            continue
        match = PLASMID_RE.search(record)
        if match:
            name = re.sub(r"[^A-Za-z0-9._-]", "_", match.group(1))
            plasmids[name].append(record + "\n//\n")

    for name, records in sorted(plasmids.items()):
        out_gbk = os.path.join(args.outdir, f"{sample}_{name}.gbk")
        with open(out_gbk, "w") as out:
            out.writelines(records)
        print(f"{out_gbk}\t{len(records)} record(s)")
