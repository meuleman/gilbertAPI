# NarrativeGenomics
region_narration: Narrating the human genome through similarity search with different genomic data sets. 

annotation_improvement: Improving genomic annotations by denoising DHS and GWAS data patterns.


## Narration summaries (LLM)

The `/pubmedSummary/*` endpoints turn a textual description of a region (or region set) into a one-sentence narrative with an LLM.
There is no retrieval step: the prompt contains only the instructions, a few examples and the query.

- **Prompts** are plain text files in `prompts/` (`single_region.txt`, `region_set.txt`), read on every request, so edits apply
  immediately. `python prompt_stats.py` shows how big each part is. Requests cannot supply their own prompt; only `query` is used.
- **Backend** is chosen in `gilbert.env` (template: `gilbert.env.example`): `LLM_PROVIDER=anthropic` for Claude (`llm_anthropic.py`),
  or `openai` (default) for OpenAI or any OpenAI-compatible server (`llm.py`). If the model is unavailable the endpoints answer
  `503` and the web app shows that no narration is available.
- **Logs** are one JSON object per line, one file per day, in `$DATA_PATH/pubmed_summary/logs/{requests,feedback}/` (`logger.py`).
  Read them with `pandas.read_json(path, lines=True)` or `jq`. Each request record has the query, the summary, the backend
  (`anthropic:claude-haiku-5-5`), the latency, and a fingerprint of the prompt file used. (The earlier Parquet logs were corrupted
  by concurrent writers and stopped in May 2025.)
- **Dependencies:** `pip install anthropic` (Claude) and/or `openai`, plus `flask`, `flask-cors` and `jinja2`.

Abuse protection is not in this repo: set a monthly spend limit in the Anthropic console, and rate-limit the endpoint in nginx, e.g.

```nginx
# in the http {} context (e.g. /etc/nginx/nginx.conf):
limit_req_zone $binary_remote_addr zone=gilbert_summary:10m rate=30r/m;
# in gilbert.conf, before the general `location /api/` block:
location /api/pubmedSummary/ {
    limit_req zone=gilbert_summary burst=20 nodelay;
    proxy_pass http://127.0.0.1:5001/;
    proxy_set_header Host $host;
    proxy_set_header X-Real-IP $remote_addr;
}
```

Tests (no data files or model needed): `pip install pytest flask openai anthropic && pytest tests`

### Comparing prompts / models

`compare.py` runs the same queries (`eval/cases.jsonl`: real logged queries with the earlier GPT output as
reference) through several setups and writes a side-by-side report to `eval/out/` (ignored by git):

    python compare.py --env-file ~/gilbert.env --blind \
      --setup "current:prompt=prompts/single_region.txt,model=claude-haiku-5-5" \
      --setup "proposed:prompt=prompts/proposed/single_region.txt,model=claude-haiku-5-5"

`--blind` hides the setup names (random A/B order per case; the key goes to `*.key.json`). Setup options:
`prompt=`, `model=`, `effort=`, `provider=`, `max_tokens=`. Use `--limit 3` for a cheap smoke test.

### Cost

`python usage_report.py <requests-*.jsonl> [--price-in 0.10 --price-out 0.50]` sums the token usage that is
logged with every request and estimates the cost. For Claude the fixed part of each prompt (instructions and
examples, everything before the "Task" block) is sent as a cache breakpoint (`LLM_CACHE=5m|1h|off`, default 5m).
