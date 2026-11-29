import threading

_local = threading.local()


def set_usage(usage):
    """Token usage of the most recent call in this thread (dict or None); logged with each request."""
    _local.usage = usage


def last_usage():
    return getattr(_local, "usage", None)


class LLMError(Exception):
    """Raised when a summary cannot be generated (misconfiguration, timeout, backend down, ...)."""


def describe(e):
    """'APIConnectionError: Connection error. <- ConnectError: [Errno -2] Name or service not known':
    the exception plus its underlying causes (the client libraries wrap the useful part)."""
    parts, seen = [], set()
    while e is not None and id(e) not in seen:
        seen.add(id(e))
        parts.append(f"{type(e).__name__}: {e}")
        e = e.__cause__ or e.__context__
    return " <- ".join(parts)
