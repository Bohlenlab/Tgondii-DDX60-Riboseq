#!/usr/bin/env python3
"""Sparse P-site table per transcriptome BAM.

P-site = read 5' end + 12 nt (offset verified on this dataset: 5'-end peak at -12
from the AUG for every footprint length 22-31 nt, CDS in frame 0).
Only forward-strand alignments of footprint length 25-31 nt are used. All alignments
(including BBMap ambiguous=all secondaries) are kept, as in the counting scripts.

usage: psite_tables.py <bam> <out.tsv.gz> [--offset 12] [--minlen 25] [--maxlen 31]
output columns: Transcript_ID, psite (1-based transcript coordinate), length, count
"""
import argparse
import gzip
from collections import Counter

import pysam

ap = argparse.ArgumentParser()
ap.add_argument("bam")
ap.add_argument("out")
ap.add_argument("--offset", type=int, default=12)
ap.add_argument("--minlen", type=int, default=25)
ap.add_argument("--maxlen", type=int, default=31)
a = ap.parse_args()


def clean_ref(name):
    return name.strip().replace('"', "").split("|")[0].split()[0]


bam = pysam.AlignmentFile(a.bam, "rb")
refs = [clean_ref(r) for r in bam.references]
c = Counter()
n_used = n_rev = 0
for r in bam.fetch(until_eof=True):
    if r.is_unmapped:
        continue
    if r.is_reverse:
        n_rev += 1
        continue
    L = r.query_length
    if L < a.minlen or L > a.maxlen:
        continue
    n_used += 1
    c[(r.reference_id, r.reference_start + 1 + a.offset, L)] += 1
bam.close()

with gzip.open(a.out, "wt") as fh:
    fh.write("Transcript_ID\tpsite\tlength\tcount\n")
    for (rid, p, L), k in sorted(c.items()):
        fh.write(f"{refs[rid]}\t{p}\t{L}\t{k}\n")
print(f"{a.bam}\tused_alignments={n_used}\treverse_skipped={n_rev}\tpositions={len(c)}")
