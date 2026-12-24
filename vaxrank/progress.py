"""Progress reporting for the slow steps of a run.

Bars go to stderr and switch themselves off when stderr is not a terminal, so a
redirected or CI log gets the INFO status lines but no carriage-return spam
(openvax/vaxrank#460). In Jupyter notebooks, ``tqdm.auto`` renders notebook
progress bars even though ``sys.stderr.isatty()`` is ``False`` (#783).
"""

import logging
import sys
import time
from contextlib import contextmanager

def _in_jupyter_notebook() -> bool:
    """Return True when running inside an active Jupyter notebook kernel."""
    ipython = sys.modules.get("IPython")
    if ipython is None:
        return False
    get_ipython = getattr(ipython, "get_ipython", None)
    if not callable(get_ipython):
        return False
    shell = get_ipython()
    return shell is not None and type(shell).__name__ == "ZMQInteractiveShell"


def progress(iterable, desc, unit, **kwargs):
    """``tqdm`` with vaxrank's defaults: stderr only, auto-disabled off a terminal,
    and enabled in Jupyter notebooks."""
    if _in_jupyter_notebook():
        from tqdm.auto import tqdm as auto_tqdm
        kwargs.setdefault("disable", False)
        return auto_tqdm(iterable, desc=desc, unit=unit, **kwargs)
    from tqdm import tqdm
    kwargs.setdefault("file", sys.stderr)
    kwargs.setdefault("disable", None)
    return tqdm(iterable, desc=desc, unit=unit, **kwargs)


class TqdmLoggingHandler(logging.StreamHandler):
    """Console handler that emits via ``tqdm.write`` so active progress bars stay intact."""

    def __init__(self, stream=None, tqdm_class=None):
        super().__init__(stream=stream)
        self._tqdm_class = tqdm_class

    def emit(self, record):
        try:
            msg = self.format(record)
            tqdm_class = self._tqdm_class
            if tqdm_class is None:
                from tqdm import tqdm as tqdm_class
            tqdm_class.write(msg, file=self.stream)
            self.flush()
        except (KeyboardInterrupt, SystemExit):
            raise
        except Exception:
            self.handleError(record)


def is_console_logging_handler(handler: logging.Handler) -> bool:
    """Return True when *handler* writes to stdout or stderr (not a file)."""
    return (
        isinstance(handler, logging.StreamHandler)
        and not isinstance(handler, logging.FileHandler)
        and getattr(handler, "stream", None) in (sys.stdout, sys.stderr)
    )


@contextmanager
def redirect_logging_for_progress(loggers=None):
    """Route console log lines through ``tqdm.write`` while preserving handler levels (#1178)."""
    from tqdm import tqdm as std_tqdm

    target_loggers = [logging.root] if loggers is None else list(loggers)
    original_handlers_list = [logger.handlers for logger in target_loggers]
    try:
        for target in target_loggers:
            if not any(is_console_logging_handler(h) for h in target.handlers):
                continue
            new_handlers = []
            for handler in target.handlers:
                if is_console_logging_handler(handler):
                    tqdm_handler = TqdmLoggingHandler(
                        stream=getattr(handler, "stream", sys.stderr),
                        tqdm_class=std_tqdm,
                    )
                    tqdm_handler.setLevel(handler.level)
                    tqdm_handler.setFormatter(handler.formatter)
                    for log_filter in handler.filters:
                        tqdm_handler.addFilter(log_filter)
                    new_handlers.append(tqdm_handler)
                else:
                    new_handlers.append(handler)
            target.handlers = new_handlers
        yield
    finally:
        for target, original_handlers in zip(target_loggers, original_handlers_list):
            target.handlers = original_handlers


@contextmanager
def timed_step(logger, start_message, done_message, *args):
    """Log ``start_message`` now and ``done_message`` with the elapsed time after.

    ``done_message`` is a %-format string that receives ``args`` followed by the
    elapsed seconds, so it should end with ``%.0fs``.
    """
    logger.info(start_message, *args, stacklevel=3)
    started = time.monotonic()
    yield
    logger.log(logging.INFO, done_message, *args, time.monotonic() - started, stacklevel=3)
