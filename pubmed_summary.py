from flask import Blueprint, request
import hashlib
import json
import os
import threading
import time
import uuid
from collections import OrderedDict

from logger import JsonlLogger
from constants import LOGGING_DIR
import llm
import prompts

# NOTE: this module (and URL prefix) is still called "pubmed_summary" because the frontend calls
# /pubmedSummary/..., but summaries are no longer grounded in retrieved PubMed abstracts: the
# narration is generated from the query alone (prompt files: see prompts.py). The `results` field
# of the responses is kept (always empty) for compatibility with older frontends.
#
# The prompt is chosen by the server only. The request carries just the `query`; a `prompt` or
# `narration` sent by an (older or malicious) client is ignored.

# guard rail: real queries are a few hundred to ~20k characters
MAX_QUERY_CHARS = 50_000

# Create a Blueprint
pubmed_summary_bp = Blueprint('pubmed_summary_bp', __name__)

# append-only JSONL logs, safe with several worker processes (see logger.py)
request_logger = JsonlLogger(os.path.join(LOGGING_DIR, "requests"), prefix="requests")
feedback_logger = JsonlLogger(os.path.join(LOGGING_DIR, "feedback"), prefix="feedback")


def json_response(payload, status=200):
    return json.dumps(payload), status, {"Content-Type": "application/json"}


# Identical prompts (re-selecting a region, a stuck client re-sending the same query) are answered from a
# small per-process cache instead of paying for another model call. Prompt text is part of the key, so
# editing a prompt file naturally invalidates it.
CACHE_SIZE = 512
_cache = OrderedDict()
_cache_lock = threading.Lock()
# at most this many model calls in flight per worker process (x5 uWSGI processes)
MAX_PARALLEL_LLM_CALLS = int(os.environ.get("LLM_MAX_PARALLEL", "4"))
MAX_WAIT_FOR_SLOT_S = 10
_llm_slots = threading.BoundedSemaphore(MAX_PARALLEL_LLM_CALLS)


def _cache_get(key):
    with _cache_lock:
        if key in _cache:
            _cache.move_to_end(key)
            return _cache[key]
    return None


def _cache_put(key, value):
    with _cache_lock:
        _cache[key] = value
        while len(_cache) > CACHE_SIZE:
            _cache.popitem(last=False)


def summarize(request_type, prompt_name):
    """
    Shared implementation of the two summary endpoints. Expects JSON {query}
    """
    request_info = request.get_json(silent=True)
    query = request_info.get("query") if isinstance(request_info, dict) else None

    if not isinstance(query, str) or not query.strip():
        return json_response({"error": "A non-empty 'query' is required."}, 400)
    if len(query) > MAX_QUERY_CHARS:
        return json_response({"error": "Query too long."}, 413)
    print("🔍🗣️ query", query, flush=True)

    start = time.time()
    try:
        template = prompts.load_prompt(prompt_name)
        prompt = llm.render_prompt(template, query=query)
        key = hashlib.sha256(prompt.encode("utf-8")).hexdigest()
        summary = _cache_get(key)
        cached = summary is not None
        if not cached:
            # bounded parallelism: a flood waits briefly, then gets 503, instead of piling up paid calls
            if not _llm_slots.acquire(timeout=MAX_WAIT_FOR_SLOT_S):
                return json_response({"error": "Summary generation is busy, try again shortly."}, 503)
            try:
                summary = llm.generate(prompt)
            finally:
                _llm_slots.release()
            _cache_put(key, summary)
    except (llm.LLMError, OSError) as e:
        # not logged as a request: there is no summary. 503 lets the frontend show "unavailable"
        print(f"⚠️ summary generation failed: {e}", flush=True)
        return json_response({"error": "Summary generation is currently unavailable."}, 503)
    elapsed = time.time() - start
    print(f"\tSummary time: {elapsed:.2f}s{' (cached)' if cached else ''}", flush=True)

    request_id = str(uuid.uuid4())
    request_logger.log_request({
        "request_id": request_id,
        "type": request_type,
        "query": query,
        "prompt": prompts.fingerprint(prompt_name, template),  # which prompt text was used, not the 6k tokens of it
        "backend": llm.describe_backend(),
        "latency_s": round(elapsed, 2),
        "summary": summary,
        "cached": cached,
        "usage": None if cached else llm.last_usage(),  # tokens billed for this request
    })

    return json_response({"summary": summary, "results": [], "request_id": request_id})


@pubmed_summary_bp.route("pubmed_summary", methods=["POST"])
def pubmed_summary():
    """
    Endpoint for generating a summary for a single region's query
    """
    return summarize("single_region", "single_region")


@pubmed_summary_bp.route("pubmed_region_set_summary", methods=["POST"])
def pubmed_region_set_summary():
    """
    Endpoint for generating a summary for a set of regions
    """
    return summarize("region_set", "region_set")


@pubmed_summary_bp.route("feedback", methods=["POST"])
def feedback():
    """
    Endpoint for providing feedback on a summary
    """
    request_info = request.get_json(silent=True)
    if not isinstance(request_info, dict) or "request_id" not in request_info or "feedback" not in request_info:
        return json_response({"error": "'request_id' and 'feedback' are required."}, 400)

    feedback_logger.log_request({
        "request_id": str(request_info["request_id"])[:100],
        "feedback": str(request_info["feedback"])[:1000],
    })
    return json_response({"status": "success"})
