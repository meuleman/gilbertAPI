"""
Prompt templates for the narration summaries.

The prompts are plain text files in the `prompts/` directory (Jinja syntax; the only variable
is `{{ query }}`). They are read on every request, so edits take effect immediately -- no restart.

  prompts/single_region.txt   summary for one selected / hovered region
  prompts/region_set.txt      summary for a set of regions

Layout of each file: instructions, then "Examples" (pairs of `Query:` / `Summary:` lines), then
the "Task" block ending in `Query: {{ query }}`. To shorten a prompt, delete examples (both
lines of a pair) or shorten the long GENE_/GO lists inside them. `python prompt_stats.py` shows
how big each part is.

Prompts come only from these files: requests cannot supply their own. Each logged request records
a short fingerprint of the prompt it used (see `fingerprint`), so a summary can be traced back to
the exact prompt text.
"""
import hashlib
import os

PROMPT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "prompts")


def load_prompt(name):
    with open(os.path.join(PROMPT_DIR, f"{name}.txt"), encoding="utf-8") as f:
        return f.read()


def fingerprint(name, template):
    """e.g. 'single_region@3f2a9c1d0b7e': the file name plus the first 12 hex digits of the text's SHA-256."""
    return f"{name}@{hashlib.sha256(template.encode('utf-8')).hexdigest()[:12]}"
