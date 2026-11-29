"""
Claude backend (Anthropic Messages API) for the narration summaries; selected with LLM_PROVIDER=anthropic.
Kept separate from llm.py, which speaks the OpenAI-compatible chat-completions protocol.

  LLM_MODEL        Required, e.g. claude-haiku-5-5 (fast and cheap: $0.10 / $0.50 per million input / output tokens
                   for prompts under 100k tokens). No default on purpose: pricing differs a lot between models.
  LLM_API_KEY      API key. Falls back to ANTHROPIC_API_KEY.
  LLM_EFFORT       Thinking effort: low | medium | high | xhigh | max (default low; set empty to leave to the model).
  LLM_MAX_TOKENS   Cap on generated tokens, including thinking (default 1024).
  LLM_TIMEOUT      Seconds to wait for a response (default 120).

Not used: LLM_TEMPERATURE (current Claude models reject non-default sampling parameters).
"""
import os

from llm_errors import LLMError, describe, set_usage

DEFAULT_MAX_TOKENS = 1024  # a narration is 1-2 sentences; this also bounds what abuse can cost
DEFAULT_TIMEOUT = 120.0
DEFAULT_EFFORT = "low"


def get_config(environ=None):
    env = os.environ if environ is None else environ
    model = (env.get("LLM_MODEL") or "").strip() or None
    if model is None:
        raise LLMError("LLM_MODEL must be set when LLM_PROVIDER=anthropic (e.g. claude-haiku-5-5).")
    api_key = (env.get("LLM_API_KEY") or env.get("ANTHROPIC_API_KEY") or "").strip() or None
    if api_key is None:
        raise LLMError("No API key: set LLM_API_KEY or ANTHROPIC_API_KEY.")
    effort = env.get("LLM_EFFORT")
    effort = DEFAULT_EFFORT if effort is None else effort.strip() or None  # empty string = do not send
    return {
        "model": model,
        "api_key": api_key,
        "effort": effort,
        "timeout": float(env.get("LLM_TIMEOUT") or DEFAULT_TIMEOUT),
        "max_tokens": int(env.get("LLM_MAX_TOKENS") or DEFAULT_MAX_TOKENS),
        "cache": (env.get("LLM_CACHE") or "5m").strip().lower(),
        # tests and proxies can point the client elsewhere; unset = api.anthropic.com
        "base_url": (env.get("ANTHROPIC_BASE_URL") or "").strip() or None,
    }


_clients = {}

# Replies are tiny, so do not negotiate brotli/zstd compression: a mismatched `brotli` package in the
# venv breaks httpx's decoder ("Decompressor.decompress() got an unexpected keyword argument
# 'output_buffer_limit'") and every call then fails with a connection error.
NO_BROTLI = {"Accept-Encoding": "gzip, deflate"}


def _get_client(config):
    key = (config["api_key"], config["timeout"], config["base_url"])
    if key not in _clients:
        import anthropic  # imported here so that the app starts even if the package is missing
        _clients[key] = anthropic.Anthropic(
            api_key=config["api_key"],
            timeout=config["timeout"],
            max_retries=1,
            default_headers=NO_BROTLI,
            **({"base_url": config["base_url"]} if config["base_url"] else {}),
        )
    return _clients[key]


# The prompt files end with a "Task" block holding the query; everything before it (instructions and
# examples, several thousand tokens) is identical for every request, so it can be cached: later
# requests read it at a tenth of the input price. LLM_CACHE=5m|1h|off (default 5m).
TASK_MARKER = "\nTask\n--------\n"


def build_content(prompt, cache):
    head, marker, tail = prompt.rpartition(TASK_MARKER)
    if cache == "off" or not marker:
        return prompt
    control = {"type": "ephemeral"} if cache == "5m" else {"type": "ephemeral", "ttl": "1h"}
    return [{"type": "text", "text": head + marker, "cache_control": control},
            {"type": "text", "text": tail}]


def generate(prompt):
    """Sends `prompt` as a single user message and returns the stripped text of the reply."""
    config = get_config()
    kwargs = {
        "model": config["model"],
        "max_tokens": config["max_tokens"],
        "messages": [{"role": "user", "content": build_content(prompt, config["cache"])}],
    }
    if config["effort"]:
        kwargs["output_config"] = {"effort": config["effort"]}

    try:
        response = _get_client(config).messages.create(**kwargs)
    except Exception as e:  # network errors, timeouts, auth, rate limits, overloaded, ...
        raise LLMError(describe(e)) from e

    u = getattr(response, "usage", None)
    if u is not None:
        set_usage({"input_tokens": getattr(u, "input_tokens", None), "output_tokens": getattr(u, "output_tokens", None),
                   "cache_read_tokens": getattr(u, "cache_read_input_tokens", None),
                   "cache_write_tokens": getattr(u, "cache_creation_input_tokens", None)})
    if response.stop_reason == "refusal":
        raise LLMError(f"The model declined to answer (stop_details: {getattr(response, 'stop_details', None)}).")
    # thinking blocks may precede the answer: keep only the text blocks
    text = "".join(block.text for block in response.content if block.type == "text").strip()
    if not text:
        raise LLMError(f"The model returned no text (stop_reason: {response.stop_reason}).")
    return text
