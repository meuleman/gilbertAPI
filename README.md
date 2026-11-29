# gilbertAPI

Back-end API for [Gilbert](https://github.com/meuleman/gilbert), a web application for exploring and narrating genomic
datasets along the genome. The API is a small [Flask](https://flask.palletsprojects.com/) service that serves the data
queries the front-end needs and generates short natural-language summaries of genomic regions.

## What it does

- **Region and track queries:** looks up annotations (chromatin states, accessibility, motifs, GWAS traits, genes and
  gene sets) for genomic regions at different scales.
- **Enrichment and filtering:** gene-set and region-set enrichment, and filtering of regions by their annotations.
- **Summaries:** turns a structured description of a region, or of a set of regions, into a short narrative using a
  language model. The prompts live in `prompts/` as plain text files, and the model provider is configurable.

## Layout

| Path | Purpose |
|---|---|
| `region_narration.py`, `wsgi.py` | Flask app and entry point |
| `csns.py`, `gwas.py`, `genes.py`, `geneset_enrichment.py`, `region_set_enrichment.py`, `data_filtering.py`, `filtering_without_order.py` | Data endpoints |
| `pubmed_summary.py`, `llm*.py`, `prompts.py`, `prompts/` | Summary endpoints, model clients and prompt files |
| `compare.py`, `usage_report.py`, `prompt_stats.py`, `eval/` | Small command-line tools for working on prompts |
| `tests/` | Automated tests |

## Running locally

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.20250516.txt   # pinned versions; add `anthropic` for Claude
cp gilbert.env.example gilbert.env      # then edit: data location and model settings
set -a; source gilbert.env; set +a
flask --app region_narration run
```

The data files the endpoints read are not part of this repository; `DATA_PATH` points to where they are stored.
Settings are read from environment variables (see `gilbert.env.example`). Summaries need a configured model
provider; without one the summary endpoints report that no summary is available and the rest of the API works.

## Tests

```bash
pip install pytest flask openai anthropic
pytest tests
```

The tests use local fake servers instead of real model services.

## License

GPL-3.0, see [LICENSE](LICENSE).
