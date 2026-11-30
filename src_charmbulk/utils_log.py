"""Process-wide singleton logger with auto-timing, auto-module detection, and clean file output."""
from collections import deque
import logging
import os
from pathlib import Path
import re
import sys
import threading
import time

_START_TIME = time.monotonic()
_LOCK = threading.Lock()

ANSI_RE = re.compile(r'\033\[[0-9;]*[A-Za-z]')
STYLES = {
    'DEBUG':    ('\033[34m',   '🐛'),  # blue
    'INFO':     ('\033[32m',   '🚀'),  # green
    'WARNING':  ('\033[33m',   '🚧'),  # yellow
    'ERROR':    ('\033[31m',   '🚨'),  # red
    'CRITICAL': ('\033[1;31m', '💀'),  # bold red
}
# STYLES = {
#     'DEBUG':    ('\033[34m', '🔍'),  # blue
#     'INFO':     ('\033[32m', '✨'),  # green
#     'WARNING':  ('\033[33m', '⚡'),  # yellow
#     'ERROR':    ('\033[31m', '❌'),  # red
#     'CRITICAL': ('\033[1;31m', '💥'),  # red
# }
RESET = '\033[0m'


def strip_ansi(text: str) -> str:
    return ANSI_RE.sub('', text)


def fmt_time(seconds: float) -> str:
    m, s = divmod(max(0, int(seconds)), 60)
    h, m = divmod(m, 60)
    return f'{h:02d}:{m:02d}:{s:02d}' if h else f'{m:02d}:{s:02d}'


def elapsed(since: float | None = None) -> str:
    """Elapsed time since `since` (defaults to module import time)."""
    return fmt_time(time.monotonic() - (_START_TIME if since is None else since))


def read_tail(path: str | Path, lines: int = 15, prefix: str = '  | ') -> str:
    p = Path(path)
    if not p.is_file():
        return ''
    with p.open(encoding='utf-8', errors='replace') as f:
        return ''.join(prefix + line for line in deque(f, maxlen=lines))


class _Formatter(logging.Formatter):
    def __init__(self, use_color: bool = False):
        super().__init__(datefmt='%Y-%m-%d %H:%M:%S')
        self.use_color = use_color

    def format(self, record: logging.LogRecord) -> str:
        ts = self.formatTime(record, self.datefmt)
        msg = strip_ansi(record.getMessage())
        color, icon = STYLES.get(record.levelname, ('', ''))
        prefix = f'{icon} ' if (self.use_color and icon) else ''
        line = f'{ts} | {prefix}{record.levelname:<7} | {record.module} | {msg}'
        if record.exc_info:
            line += '\n' + self.formatException(record.exc_info)
        return f'{color}{line}{RESET}' if (self.use_color and color) else line


def _init_logger() -> logging.Logger:
    logging_logger = logging.getLogger(__name__)
    logging_logger.propagate = False
    if not logging_logger.handlers:
        configured = getattr(logging, os.environ.get('CAS_LOG_LEVEL', 'INFO').upper(), logging.INFO)
        logging_logger.setLevel(min(configured, logging.WARNING))

        sh = logging.StreamHandler(sys.stdout)
        sh.setLevel(logging.DEBUG)
        sh.addFilter(lambda record: record.levelno < logging.WARNING)
        sh.setFormatter(_Formatter(use_color=sys.stdout.isatty()))
        logging_logger.addHandler(sh)

        eh = logging.StreamHandler(sys.stderr)
        eh.setLevel(logging.WARNING)
        eh.setFormatter(_Formatter(use_color=sys.stderr.isatty()))
        logging_logger.addHandler(eh)
    return logging_logger


logger = _init_logger()


def set_log_file(path: str | Path, level: str | None = None) -> None:
    """Attach (or switch) a plain-text log file for the current process (main process only)."""
    target = Path(path).resolve()
    with _LOCK:
        if level is not None:
            logger.setLevel(getattr(logging, level.upper(), logging.INFO))
        for h in list(logger.handlers):
            if isinstance(h, logging.FileHandler):
                logger.removeHandler(h)
                h.close()
        target.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(target, mode='a', encoding='utf-8')
        fh.setFormatter(_Formatter(use_color=False))
        logger.addHandler(fh)