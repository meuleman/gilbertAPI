#!/usr/bin/env python
"""
Compare narration setups (prompt file x model x effort) side by side on a fixed set of queries.

  python compare.py --env-file ~/gilbert.env \\
      --setup "current:prompt=prompts/single_region.txt,model=claude-haiku-5-5" \\
      --setup "proposed:prompt=prompts/proposed/single_region.txt,model=claude-haiku-5-5" \\
      --setup "proposed-med:prompt=prompts/proposed/single_region.txt,model=claude-haiku-5-5,effort=medium"

Options of a setup (after "name:"), comma separated:  prompt=<file> (required), model=, effort=,
provider= (anthropic|openai), max_tokens=.  Anything not given comes from the environment / --env-file.

  --cases eval/cases.jsonl   one JSON object per line: {"id", "type": "single_region"|"region_set",
                             "query", optional "reference" (e.g. an earlier GPT summary)}
  --type single_region       only cases of this type (default: single_region; a setup's prompt must match)
  --blind                    hide setup names: each case shows the outputs as A, B, C... in a random order
                             (key saved next to the report) so you can pick the best without bias
  --limit N                  only the first N cases (cheap smoke test)

Writes eval/out/<timestamp>.md (the report) and, with --blind, <timestamp>.key.json. Real API calls
are made: ~1-2k input tokens per call with the proposed prompts, ~7k with the current ones.
"""
import argparse
import json
import os
import random
import sys
import time
from contextlib import contextmanager
from datetime import datetime

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import llm  # noqa: E402

OPTION_ENV = {"model": "LLM_MODEL", "effort": "LLM_EFFORT", "provider": "LLM_PROVIDER", "max_tokens": "LLM_MAX_TOKENS"}


def load_env_file(path):
    for line in open(os.path.expanduser(path), encoding="utf-8"):
        line = line.strip()
        if line and not line.startswith("#") and "=" in line:
            k, v = line.split("=", 1)
            os.environ.setdefault(k.strip(), v.strip().strip('"').strip("'"))


def parse_setup(spec):
    name, _, rest = spec.partition(":")
    opts = dict(item.split("=", 1) for item in rest.split(",") if item)
    if not name or "prompt" not in opts:
        raise SystemExit(f"bad --setup {spec!r}: expected name:prompt=FILE[,model=..,effort=..]")
    unknown = set(opts) - set(OPTION_ENV) - {"prompt"}
    if unknown:
        raise SystemExit(f"unknown option(s) {sorted(unknown)} in --setup {spec!r}")
    return {"name": name, "prompt": opts.pop("prompt"), "env": {OPTION_ENV[k]: v for k, v in opts.items()}}


@contextmanager
def env_override(values):
    old = {k: os.environ.get(k) for k in values}
    os.environ.update(values)
    try:
        yield
    finally:
        for k, v in old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def run_one(setup, query):
    template = open(setup["prompt"], encoding="utf-8").read()
    with env_override(setup["env"]):
        start = time.time()
        try:
            text = llm.generate(llm.render_prompt(template, query=query))
        except Exception as e:  # keep going: one failed call should not lose the whole comparison
            text = f"[ERROR: {e}]"
        return {"text": text, "seconds": round(time.time() - start, 1), "backend": llm.describe_backend(),
                "usage": llm.last_usage() or {}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--setup", action="append", required=True)
    ap.add_argument("--cases", default=os.path.join(HERE, "eval", "cases.jsonl"))
    ap.add_argument("--type", default="single_region")
    ap.add_argument("--env-file")
    ap.add_argument("--blind", action="store_true")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args(argv)

    if args.env_file:
        load_env_file(args.env_file)
    setups = [parse_setup(s) for s in args.setup]
    cases = [json.loads(l) for l in open(args.cases, encoding="utf-8") if l.strip()]
    cases = [c for c in cases if c.get("type", "single_region") == args.type][: args.limit]
    rng = random.Random(args.seed)
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    out_dir = os.path.join(HERE, "eval", "out")
    os.makedirs(out_dir, exist_ok=True)

    report, key = [f"# Narration comparison {stamp}", ""], {}
    if args.blind:
        report.append("Blind mode: outputs are labelled A, B, C... in a random order per case.\n")
    else:
        for s in setups:
            report.append(f"- **{s['name']}**: prompt `{s['prompt']}` {s['env'] or ''}")
        report.append("")
    totals = {s["name"]: 0.0 for s in setups}
    tokens = {s["name"]: [0, 0] for s in setups}  # input (incl. cached), output

    for n, case in enumerate(cases, 1):
        print(f"[{n}/{len(cases)}] {case['id']} ...", file=sys.stderr, flush=True)
        results = [(s, run_one(s, case["query"])) for s in setups]
        for s, r in results:
            totals[s["name"]] += r["seconds"]
            u = r["usage"]
            tokens[s["name"]][0] += sum(u.get(k) or 0 for k in ("input_tokens", "cache_read_tokens", "cache_write_tokens"))
            tokens[s["name"]][1] += u.get("output_tokens") or 0
        if args.blind:
            rng.shuffle(results)
        head = case["query"] if len(case["query"]) < 700 else case["query"][:700] + f" ... [{len(case['query'])} chars]"
        report += [f"## {n}. {case['id']}", "", "```", head, "```", ""]
        if case.get("reference"):
            report += [f"**Earlier output (reference):** {case['reference']}", ""]
        for i, (s, r) in enumerate(results):
            label = chr(65 + i) if args.blind else s["name"]
            meta = f"{r['seconds']}s, {len(r['text'].split())} words" if not args.blind else f"{len(r['text'].split())} words"
            report += [f"**{label}** ({meta}): {r['text']}", ""]
            if args.blind:
                key.setdefault(case["id"], {})[label] = s["name"]
    report.append("---")
    if not args.blind:  # latency and token counts would give the setups away
        n_cases = max(len(cases), 1)
        report.append("Per case, average: " + "; ".join(
            f"{k}: {totals[k] / n_cases:.1f}s, {tokens[k][0] / n_cases:,.0f} input + {tokens[k][1] / n_cases:,.0f} output tokens" for k in totals))
    text = "\n".join(report)
    path = os.path.join(out_dir, f"{stamp}.md")
    open(path, "w", encoding="utf-8").write(text + "\n")
    print(text)
    if args.blind:
        kp = os.path.join(out_dir, f"{stamp}.key.json")
        json.dump(key, open(kp, "w"), indent=1)
        print(f"\nreport: {path}\nkey (open after choosing): {kp}", file=sys.stderr)
    else:
        print(f"\nreport: {path}", file=sys.stderr)


if __name__ == "__main__":
    main()
