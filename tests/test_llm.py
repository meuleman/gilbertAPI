"""Unit tests for llm.py (no network, no heavy dependencies): pytest tests/test_llm.py"""
import os
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import llm  # noqa: E402


def test_openai_default_requires_a_key():
    with pytest.raises(llm.LLMError):
        llm.get_config({})


def test_openai_default_uses_openai_key_and_default_model():
    c = llm.get_config({"OPENAI_API_KEY": "sk-test"})
    assert c["base_url"] is None
    assert c["api_key"] == "sk-test"
    assert c["model"] == llm.DEFAULT_OPENAI_MODEL


def test_llm_api_key_wins_over_openai_key():
    c = llm.get_config({"LLM_API_KEY": "a", "OPENAI_API_KEY": "b"})
    assert c["api_key"] == "a"


def test_local_server_needs_model_but_not_key():
    with pytest.raises(llm.LLMError):
        llm.get_config({"LLM_BASE_URL": "http://localhost:8080/v1"})
    c = llm.get_config({"LLM_BASE_URL": "http://localhost:8080/v1", "LLM_MODEL": "qwen"})
    assert c["model"] == "qwen"
    assert c["api_key"]  # placeholder, the client library insists on a non-empty key


def test_numeric_settings_and_blank_values():
    c = llm.get_config({
        "LLM_BASE_URL": "http://x/v1", "LLM_MODEL": "m",
        "LLM_TIMEOUT": "30", "LLM_MAX_TOKENS": "99", "LLM_TEMPERATURE": "0.2",
    })
    assert (c["timeout"], c["max_tokens"], c["temperature"]) == (30.0, 99, 0.2)
    blank = llm.get_config({"LLM_BASE_URL": "", "LLM_MODEL": "", "LLM_API_KEY": "k", "LLM_TEMPERATURE": ""})
    assert blank["base_url"] is None and blank["temperature"] is None


class FakeClient:
    def __init__(self, content="  A summary.  ", error=None):
        self.calls = []
        self.content, self.error = content, error
        self.chat = SimpleNamespace(completions=SimpleNamespace(create=self._create))

    def _create(self, **kwargs):
        self.calls.append(kwargs)
        if self.error:
            raise self.error
        return SimpleNamespace(choices=[SimpleNamespace(message=SimpleNamespace(content=self.content))])


def use_client(monkeypatch, client, env):
    for k in ("LLM_BASE_URL", "LLM_API_KEY", "LLM_MODEL", "LLM_TIMEOUT", "LLM_MAX_TOKENS", "LLM_TEMPERATURE", "OPENAI_API_KEY"):
        monkeypatch.delenv(k, raising=False)
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    monkeypatch.setattr(llm, "_get_client", lambda config: client)


def test_generate_local_uses_max_tokens(monkeypatch):
    client = FakeClient()
    use_client(monkeypatch, client, {"LLM_BASE_URL": "http://x/v1", "LLM_MODEL": "m", "LLM_MAX_TOKENS": "50"})
    assert llm.generate("hello") == "A summary."
    call = client.calls[0]
    assert call["model"] == "m" and call["max_tokens"] == 50 and "max_completion_tokens" not in call
    assert call["messages"] == [{"role": "user", "content": "hello"}]


def test_generate_openai_uses_max_completion_tokens(monkeypatch):
    client = FakeClient()
    use_client(monkeypatch, client, {"OPENAI_API_KEY": "sk"})
    llm.generate("hello")
    call = client.calls[0]
    assert "max_completion_tokens" in call and "max_tokens" not in call


def test_backend_errors_and_empty_replies_become_llm_error(monkeypatch):
    use_client(monkeypatch, FakeClient(error=TimeoutError("slow")), {"OPENAI_API_KEY": "sk"})
    with pytest.raises(llm.LLMError):
        llm.generate("x")
    use_client(monkeypatch, FakeClient(content="   "), {"OPENAI_API_KEY": "sk"})
    with pytest.raises(llm.LLMError):
        llm.generate("x")


def test_render_prompt_basic_and_tolerates_old_abstract_loops():
    assert llm.render_prompt("Query: {{ query }}\nSummary:", query="abc") == "Query: abc\nSummary:"
    old = "{% for abstract in abstracts %}Title: {{ abstract.full_title }}{% endfor %}Q: {{ query }}"
    assert llm.render_prompt(old, query="q") == "Q: q"


def test_render_prompt_is_sandboxed():
    with pytest.raises(llm.LLMError):
        llm.render_prompt("{{ ''.__class__.__mro__[1].__subclasses__() }}", query="q")
    with pytest.raises(llm.LLMError):
        llm.render_prompt("{% if %}", query="q")


def test_provider_selection(monkeypatch):
    monkeypatch.delenv("LLM_PROVIDER", raising=False)
    assert llm.get_provider({}) == "openai"
    assert llm.get_provider({"LLM_PROVIDER": " Anthropic "}) == "anthropic"
    with pytest.raises(llm.LLMError):
        llm.get_provider({"LLM_PROVIDER": "gemini"})


def test_anthropic_config():
    import llm_anthropic
    with pytest.raises(llm.LLMError):
        llm_anthropic.get_config({"ANTHROPIC_API_KEY": "k"})  # no model
    with pytest.raises(llm.LLMError):
        llm_anthropic.get_config({"LLM_MODEL": "claude-haiku-5-5"})  # no key
    c = llm_anthropic.get_config({"LLM_MODEL": "claude-haiku-5-5", "ANTHROPIC_API_KEY": "k"})
    assert (c["effort"], c["max_tokens"]) == ("low", 4096)
    c = llm_anthropic.get_config({"LLM_MODEL": "m", "LLM_API_KEY": "k", "ANTHROPIC_API_KEY": "other", "LLM_EFFORT": "", "LLM_MAX_TOKENS": "99"})
    assert (c["api_key"], c["effort"], c["max_tokens"]) == ("k", None, 99)
