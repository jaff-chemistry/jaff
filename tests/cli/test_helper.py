# ABOUTME: reports_errors (jaff.cli._helper): errors are logged in red after the
# ABOUTME: progress display is stopped and cleared, so no line of them is erased

import io
import logging

import pytest
import typer
from rich.console import Console

import jaff.cli._helper as helper
from jaff.errors import ParserError
from jaff.io import jaff_console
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


@pytest.fixture
def logged(progress, monkeypatch):
    """The (message, progress still live) pairs the error log is given."""
    calls = []
    monkeypatch.setattr(
        helper._ERROR_LOG,
        "error",
        lambda message, **kwargs: calls.append((message, progress.live.is_started)),
    )

    return calls


def _failing(error: Exception, progress: JaffProgress):
    @helper.reports_errors
    def command():
        progress.add_task("Generating rhs equations", total=None)
        raise error

    return command


class TestReportsErrors:
    def test_error_is_logged_after_the_progress_stops(self, progress, logged):
        # A live display erases its own lines when stopped: stopped after the
        # error, it erased the error's last line.
        with pytest.raises(typer.Exit):
            _failing(ParserError("why"), progress)()

        assert logged == [("[red]why[/red]", False)]

    def test_only_the_reason_is_red(self, progress, logged):
        error = ParserError("REPEAT failed: why", "  $$JAFF END", 41, "a.H", "f")

        with pytest.raises(typer.Exit):
            _failing(error, progress)()

        assert logged[0][0].splitlines() == [
            "[dim]Function:[/dim] [cyan]f[/cyan]",
            "[dim]File:[/dim] [cyan]a.H[/cyan]",
            "[dim]Line number:[/dim] [cyan]41[/cyan]",
            "[dim]Line:[/dim]   $$JAFF END",
            "[red]REPEAT failed: why[/red]",
        ]

    def test_brackets_in_the_error_are_not_markup(self, progress, logged):
        error = ParserError("set [network.radiation] bands", "[a] b", 1, "x[v].toml")

        with pytest.raises(typer.Exit):
            _failing(error, progress)()

        assert logged[0][0].splitlines() == [
            "[dim]File:[/dim] [cyan]x\\[v].toml[/cyan]",
            "[dim]Line number:[/dim] [cyan]1[/cyan]",
            "[dim]Line:[/dim] \\[a] b",
            "[red]set \\[network.radiation] bands[/red]",
        ]

    def test_other_errors_are_red(self, progress, logged):
        with pytest.raises(typer.Exit):
            _failing(FileNotFoundError("[x].jet"), progress)()

        assert logged == [("[red]\\[x].jet[/red]", False)]

    def test_unfinished_tasks_are_removed(self, progress, logged):
        with pytest.raises(typer.Exit):
            _failing(FileNotFoundError("net.jet"), progress)()

        assert progress.tasks == []

    def test_progress_is_stopped_before_a_traceback(self, progress, logged):
        with pytest.raises(RuntimeError, match="bug"):
            _failing(RuntimeError("bug"), progress)()

        assert not progress.live.is_started
        assert progress.tasks == []
        assert logged == []

    def test_error_is_not_highlighted(self, progress, monkeypatch):
        extras = []
        monkeypatch.setattr(
            helper._ERROR_LOG, "error", lambda message, extra: extras.append(extra)
        )

        with pytest.raises(typer.Exit):
            _failing(ParserError("Line number: 41"), progress)()

        assert extras == [{"highlighter": None}]


class TestErrorLog:
    def test_error_prints_as_written_without_a_code_location(self, monkeypatch):
        monkeypatch.setattr(jaff_console, "width", 200)
        logging.disable(logging.NOTSET)

        with jaff_console.capture() as out:
            helper._ERROR_LOG.error("[red]set \\[network.radiation] bands[/red]")

        text = out.get()
        assert "ERROR" in text
        assert "set [network.radiation] bands" in text
        assert "_helper.py" not in text
        assert "test_helper.py" not in text
