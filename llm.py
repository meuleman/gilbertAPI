"""
LLM backend for the narration summaries.

Two providers, chosen with LLM_PROVIDER (see gilbert.env.example for everything):

  LLM_PROVIDER=anthropic   Claude, through the Anthropic API (see llm_anthropic.py)
  LLM_PROVIDER=openai      (default) any OpenAI-compatible chat-completions endpoint: OpenAI
                           itself, another hosted API, or a local server (llama.cpp
                           `llama-server`, Ollama, vLLM, ...). Settings for this provider:

  LLM_BASE_URL     Base URL of the endpoint, e.g. http://localhost:8080/v1.
                   Unset = the official OpenAI API.
  LLM_API_KEY      API key. Falls back to OPENAI_API_KEY. Local servers usually
                   ignore it, so it may be left unset when LLM_BASE_URL is set.
  LLM_MODEL        Model name sent with each request (required with LLM_BASE_URL).
  LLM_TIMEOUT      Seconds to wait for a response (default 120).
  LLM_MAX_TOKENS   Cap on generated tokens (default 400).
  LLM_TEMPERATURE  Sampling temperature (default: server/model default).
"""
import os

from jinja2.sandbox import SandboxedEnvironment

from llm_errors import LLMError, describe, set_usage, last_usage  # noqa: F401  (LLMError is re-exported: callers use llm.LLMError)

DEFAULT_OPENAI_MODEL = "gpt-6-luna"
DEFAULT_TIMEOUT = 120.0
DEFAULT_MAX_TOKENS = 400


def get_config(environ=None):
    """Reads the LLM configuration from the environment. Re-read on every call, so it is easy to test."""
    env = os.environ if environ is None else environ
    base_url = (env.get("LLM_BASE_URL") or "").strip() or None
    api_key = (env.get("LLM_API_KEY") or env.get("OPENAI_API_KEY") or "").strip() or None
    model = (env.get("LLM_MODEL") or "").strip() or None

    if base_url is None:
        # official OpenAI API
        model = model or DEFAULT_OPENAI_MODEL
        if api_key is None:
            raise LLMError("No LLM configured: set LLM_BASE_URL (and LLM_MODEL) for a local/other server, or LLM_API_KEY/OPENAI_API_KEY for OpenAI.")
    else:
        if model is None:
            raise LLMError("LLM_MODEL must be set when LLM_BASE_URL is set.")
        # local servers generally do not check the key, but the client library requires a non-empty one
        api_key = api_key or "not-needed"

    temperature = env.get("LLM_TEMPERATURE")
    return {
        "base_url": base_url,
        "api_key": api_key,
        "model": model,
        "timeout": float(env.get("LLM_TIMEOUT") or DEFAULT_TIMEOUT),
        "max_tokens": int(env.get("LLM_MAX_TOKENS") or DEFAULT_MAX_TOKENS),
        "temperature": float(temperature) if temperature not in (None, "") else None,
    }


_clients = {}

# Replies are tiny, so do not negotiate brotli/zstd compression: a mismatched `brotli` package in the
# venv breaks httpx's decoder ("Decompressor.decompress() got an unexpected keyword argument
# 'output_buffer_limit'") and every call then fails with a connection error.
NO_BROTLI = {"Accept-Encoding": "gzip, deflate"}


def _get_client(config):
    """One client per distinct (base_url, key, timeout), created lazily so importing this module stays cheap."""
    key = (config["base_url"], config["api_key"], config["timeout"])
    if key not in _clients:
        from openai import OpenAI  # imported here so that the app starts even if the package is missing
        _clients[key] = OpenAI(
            base_url=config["base_url"],
            api_key=config["api_key"],
            timeout=config["timeout"],
            max_retries=1,
            default_headers=NO_BROTLI,
        )
    return _clients[key]


def get_provider(environ=None):
    env = os.environ if environ is None else environ
    provider = (env.get("LLM_PROVIDER") or "openai").strip().lower()
    if provider not in ("openai", "anthropic"):
        raise LLMError(f"Unknown LLM_PROVIDER {provider!r} (expected 'openai' or 'anthropic').")
    return provider


def generate(prompt):
    """Sends `prompt` as a single user message and returns the stripped text of the reply."""
    set_usage(None)
    if get_provider() == "anthropic":
        import llm_anthropic
        return llm_anthropic.generate(prompt)
    config = get_config()
    kwargs = {
        "model": config["model"],
        "messages": [{"role": "user", "content": prompt}],
    }
    # newer OpenAI models reject `max_tokens` (they want `max_completion_tokens`), while
    # llama.cpp / Ollama / vLLM and most other servers still expect `max_tokens`
    kwargs["max_completion_tokens" if config["base_url"] is None else "max_tokens"] = config["max_tokens"]
    if config["temperature"] is not None:
        kwargs["temperature"] = config["temperature"]
    try:
        completion = _get_client(config).chat.completions.create(**kwargs)
    except Exception as e:  # network errors, timeouts, auth, model not found, ...
        raise LLMError(describe(e)) from e

    u = getattr(completion, "usage", None)
    if u is not None:
        details = getattr(u, "prompt_tokens_details", None)
        set_usage({"input_tokens": getattr(u, "prompt_tokens", None), "output_tokens": getattr(u, "completion_tokens", None),
                   "cache_read_tokens": getattr(details, "cached_tokens", None)})
    text = completion.choices[0].message.content if completion.choices else None
    if not text or not text.strip():
        raise LLMError("The model returned an empty response.")
    return text.strip()


# Prompt templates are server-side files (prompts/*.txt) and never come from a request. They are
# still rendered in a sandbox as defense in depth: no access to Python internals from a template.
_jinja = SandboxedEnvironment(trim_blocks=True, lstrip_blocks=True, keep_trailing_newline=True)


def render_prompt(template, **variables):
    """Renders a Jinja prompt template, e.g. 'Query: {{ query }}'. Raises LLMError for a broken template."""
    try:
        return _jinja.from_string(template).render(**variables)
    except Exception as e:
        raise LLMError(f"Could not render the prompt template: {type(e).__name__}: {e}") from e


def describe_backend():
    """e.g. 'anthropic:claude-haiku-5-5', for the request log. Never raises."""
    try:
        provider = get_provider()
        model = (os.environ.get("LLM_MODEL") or "").strip() or (DEFAULT_OPENAI_MODEL if provider == "openai" else "")
        return f"{provider}:{model}"
    except Exception:
        return "unknown"
