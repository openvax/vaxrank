"""Regression tests for safe programmatic --log-path configuration (#1285)."""

import logging
import sys
from types import SimpleNamespace

from vaxrank.cli.entry_point import configure_logging, preserve_logging_state


def test_configure_logging_does_not_eval_log_path(tmp_path):
    """Crafted --log-path with quotes/expressions must be treated literally, never eval()-ed."""
    marker = tmp_path / "pwned_marker"
    # On POSIX/Windows, single quotes and parentheses are valid filename characters.
    crafted_name = "eval_' + str(1+1) + '_literal.log"
    log_file = tmp_path / crafted_name
    args = SimpleNamespace(log_path=str(log_file), verbose=False)

    with preserve_logging_state():
        configure_logging(args)
        logging.getLogger("vaxrank").info("safe_literal_log_1285")

    assert log_file.is_file()
    assert not (tmp_path / "eval_2_literal.log").exists()
    assert not marker.exists()
    assert "safe_literal_log_1285" in log_file.read_text(encoding="utf-8")


def test_configure_logging_handles_percent_and_quotes_in_path(tmp_path):
    """Paths containing '%' and single quotes must not raise ConfigParser/SyntaxError."""
    log_file = tmp_path / "patient's_100%_run.log"
    args = SimpleNamespace(log_path=str(log_file), verbose=False)

    with preserve_logging_state():
        configure_logging(args)
        logging.getLogger("vaxrank").info("percent_and_quote_ok")

    assert log_file.is_file()
    assert "percent_and_quote_ok" in log_file.read_text(encoding="utf-8")


def test_configure_logging_creates_missing_parent_directories(tmp_path):
    """Nested non-existent parent directories for --log-path are created automatically."""
    log_file = tmp_path / "nested" / "logs" / "vaxrank.log"
    assert not log_file.parent.exists()
    args = SimpleNamespace(log_path=str(log_file), verbose=True)

    with preserve_logging_state():
        configure_logging(args)
        vax_logger = logging.getLogger("vaxrank")
        vax_logger.debug("nested_dir_debug_line")

        for name in ("vaxrank", "isovar", "varcode", "pyensembl", "mhctools", "datacache"):
            pkg_logger = logging.getLogger(name)
            assert pkg_logger.propagate is False
            console_handlers = [
                h for h in pkg_logger.handlers
                if isinstance(h, logging.StreamHandler)
                and not isinstance(h, logging.FileHandler)
            ]
            assert len(console_handlers) == 1
            assert console_handlers[0].stream is sys.stderr
            assert console_handlers[0].level == logging.DEBUG

            file_handlers = [
                h for h in pkg_logger.handlers
                if isinstance(h, logging.FileHandler)
            ]
            if name == "pyensembl":
                assert len(file_handlers) == 0
            else:
                assert len(file_handlers) == 1
                assert file_handlers[0].level == logging.DEBUG

    assert log_file.is_file()
    assert "nested_dir_debug_line" in log_file.read_text(encoding="utf-8")
