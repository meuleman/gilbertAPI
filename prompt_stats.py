#!/usr/bin/env python3
"""
Shows how big each prompt is and which parts take the space, so you know what to cut.
Token counts are rough estimates (about 4 characters per token for English text,
somewhat worse for gene names and numbers).   Usage:  python prompt_stats.py [prompts/file.txt ...]
"""
import glob
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
files = sys.argv[1:] or sorted(glob.glob(os.path.join(here, "prompts", "*.txt")))


def tokens(n_chars):
    return round(n_chars / 4)


for path in files:
    text = open(path, encoding="utf-8").read()
    i = max(text.find("\nExamples\n"), text.find("\nExample\n"))
    j = text.find("\nTask\n")
    print(f"\n=== {os.path.relpath(path, here)}: {len(text):,} chars, about {tokens(len(text)):,} tokens")
    if i < 0 or j < 0:
        print("  (no 'Examples' / 'Task' sections found)")
        continue
    print(f"  instructions: {i:>7,} chars (~{tokens(i):,} tokens)")
    print(f"  examples:     {j - i:>7,} chars (~{tokens(j - i):,} tokens)")
    print(f"  task block:   {len(text) - j:>7,} chars")
    block = text[i:j]
    pairs = re.findall(r"^Query: (.*)\nSummary: (.*)$", block, flags=re.M)
    print(f"  {len(pairs)} examples (biggest first):")
    for n, (q, s) in sorted(enumerate(pairs, 1), key=lambda x: -len(x[1][0])):
        genes = len(re.findall(r"GENE_(?:OVL|ADJ)", q))
        gos = len(re.findall(r"\bGO ", q))
        print(f"    example {n}: query {len(q):>6,} chars (~{tokens(len(q)):,} tokens; {genes} genes, {gos} GO terms), summary {len(s)} chars")
