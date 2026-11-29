#!/usr/bin/env python
"""
Summarizes token use and estimated cost from the request logs (the `usage` field of each record).

  python usage_report.py ~/data/gilbertAPI/pubmed_summary/logs/requests/requests-2026-*.jsonl \\
      --price-in 0.10 --price-out 0.50

Prices are USD per million tokens (check your provider's price page; defaults are Claude Haiku 5.5 for
prompts up to 100k tokens). Cache reads are priced at 0.1x input, cache writes at 1.25x (5m) input.
"""
import argparse
import json
import statistics


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--price-in", type=float, default=0.10)
    ap.add_argument("--price-out", type=float, default=0.50)
    ap.add_argument("--cache-write-factor", type=float, default=1.25)
    a = ap.parse_args()
    rows = [json.loads(l) for f in a.files for l in open(f, encoding="utf-8") if l.strip()]
    calls = [r for r in rows if r.get("usage")]
    print(f"{len(rows)} requests, {len(rows) - len(calls)} answered from cache or without usage data, {len(calls)} model calls")
    if not calls:
        return
    tot = lambda k: sum((r["usage"].get(k) or 0) for r in calls)
    inp, out, cr, cw = tot("input_tokens"), tot("output_tokens"), tot("cache_read_tokens"), tot("cache_write_tokens")
    # Anthropic reports input_tokens *excluding* cached tokens; OpenAI-style counts include them (not handled separately)
    cost = (inp * a.price_in + out * a.price_out + cr * a.price_in * 0.1 + cw * a.price_in * a.cache_write_factor) / 1e6
    print(f"uncached input {inp:,} tok | cache read {cr:,} | cache write {cw:,} | output {out:,}")
    print(f"per call: input {(inp + cr + cw) / len(calls):,.0f} tok (median {statistics.median((r['usage'].get('input_tokens') or 0) + (r['usage'].get('cache_read_tokens') or 0) + (r['usage'].get('cache_write_tokens') or 0) for r in calls):,.0f}), output {out / len(calls):,.0f} tok")
    print(f"estimated cost: ${cost:.4f} total, ${cost / len(calls):.5f} per model call")


if __name__ == "__main__":
    main()
