"""
Request logging for the summary endpoints: one JSON object per line, one file per day.

    <log_dir>/<prefix>-YYYY-MM-DD.jsonl

This replaces the earlier Parquet logger, which re-read and re-wrote a single Parquet file on every
request. With several uWSGI worker *processes* (a threading lock cannot protect those) that corrupted
the file; every later flush then failed, and logging silently stopped (the last record in the old
file is from 2025-05-19).

Appending with a single os.write() on an O_APPEND descriptor is atomic with respect to other
processes appending to the same file, so no locks, rewrites or flush() calls are needed.

Reading: `pandas.read_json(path, lines=True)`, `jq`, or `python -c "import json; ..."`.
"""
import json
import os
import datetime
import logging
from pathlib import Path
from typing import Any, Dict


class JsonlLogger:
    def __init__(self, log_dir, prefix: str = "requests"):
        self.log_dir = Path(log_dir)
        self.prefix = prefix
        try:
            self.log_dir.mkdir(parents=True, exist_ok=True)
        except OSError as e:
            logging.error(f"Could not create log directory {self.log_dir}: {e}")

    def _current_file(self, now: datetime.datetime) -> Path:
        return self.log_dir / f"{self.prefix}-{now:%Y-%m-%d}.jsonl"

    def log_request(self, data: Dict[str, Any]) -> bool:
        """Appends one record. Never raises: a logging problem must not break the request."""
        now = datetime.datetime.now(datetime.timezone.utc)
        record = {"timestamp": now.isoformat(timespec="microseconds"), **data}
        try:
            line = (json.dumps(record, ensure_ascii=False, default=str) + "\n").encode("utf-8")
            fd = os.open(self._current_file(now), os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
            try:
                os.write(fd, line)  # one syscall = one atomic append
            finally:
                os.close(fd)
            return True
        except Exception as e:
            logging.error(f"Failed to write {self.prefix} log record: {e}")
            return False
