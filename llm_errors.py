class LLMError(Exception):
    """Raised when a summary cannot be generated (misconfiguration, timeout, backend down, ...)."""
