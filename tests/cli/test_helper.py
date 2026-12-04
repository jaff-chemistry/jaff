# ABOUTME: reports_errors (jaff.cli._helper): errors leave the progress display
# ABOUTME: stopped and cleared before printing, so no line of them is erased

import io

import pytest
import typer
from rich.console import Console

import jaff.cli._helper as helper
from jaff.errors import ParserError
from jaff.io._logger import _PROGRESS_KWARGS, JaffProgress, _make_progress_columns


@pytest.fixture
def progress(monkeypatch):
    """A live terminal progress display standing in for the global one."""
    console = Console(file=io.StringIO(), force_terminal=True)
    bar = JaffProgress(*_make_progress_columns(), console=console, **_PROGRESS_KWARGS)
    bar.start()
    monkeypatch.setattr(helper, "jaff_progress", bar)
    yield bar
    bar.stop()


def _failing(error: Exception, progress: JaffProgress):
    @helper.reports_errors
    def command():
        progress.add_task("Generating rhs equations", total=None)
        raise error

    return command


class TestReportsErrors:
    def test_progress_is_stopped_before_the_error_is_printed(self, progress, monkeypatch):
        # A live display erases its own lines when stopped: stopped after the
        # error, it erased the error's last line.
        printed = []
        monkeypatch.setattr(
            typer,
            "echo",
            lambda text, err: printed.append((text, progress.live.is_started)),
        )

        with pytest.raises(typer.Exit):
            _failing(ParserError("Line: 41\nREPEAT failed: why"), progress)()

        assert printed == [("Error: Line: 41\nREPEAT failed: why", False)]

    def test_unfinished_tasks_are_removed(self, progress, monkeypatch):
        monkeypatch.setattr(typer, "echo", lambda text, err: None)

        with pytest.raises(typer.Exit):
            _failing(FileNotFoundError("net.jet"), progress)()

        assert progress.tasks == []

    def test_progress_is_stopped_before_a_traceback(self, progress):
        with pytest.raises(RuntimeError, match="bug"):
            _failing(RuntimeError("bug"), progress)()

        assert not progress.live.is_started
        assert progress.tasks == []
