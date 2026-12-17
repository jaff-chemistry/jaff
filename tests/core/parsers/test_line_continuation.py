# ABOUTME: Engine line continuation: a parser's continuation() joins a statement split over
# ABOUTME: several lines into one Record; comment lines inside it are appended by comment()

import re

import pytest

from jaff.core.parsers.network import _engine
from jaff.core.parsers.network._engine import NetworkParser
from jaff.core.parsers.network._formats import Parser
from jaff.core.parsers.network._formats._record import ParseResult
from jaff.errors import ParserError


class _Statement:
    name = "stmt"
    priority = 1
    is_reaction = False
    global_re = re.compile(r"^STMT\b")


class _Ended:
    """Wins over _Statement, but only on a whole (joined) statement."""

    name = "ended"
    priority = 0
    is_reaction = False
    global_re = re.compile(r"^STMT\b.*\bEND\s*$")


class _StubParser(Parser):
    """Continues a line ending in a backslash; ``%`` starts a comment line."""

    name = "stub"
    priority = 0

    def __init__(self):
        self.handlers = [_Statement(), _Ended()]
        self.records = []

    def process(self, records):
        self.records.extend(records)

        return ParseResult([], {})

    def post_process(self, network):
        pass

    def continuation(self, line):
        text = line.rstrip()

        return text[:-1] if text.endswith("\\") else None

    def comment(self, line):
        text = line.strip()

        return f"% {text[1:].strip()}" if text.startswith("%") else None


class _PlainParser(Parser):
    name = "plain"
    priority = 0
    handlers = []

    def process(self, records):
        return ParseResult([], {})

    def post_process(self, network):
        pass


@pytest.fixture
def parse(tmp_path, monkeypatch):
    """Run the engine with only the stub parser; return its records."""

    def _parse(text):
        stub = _StubParser()
        monkeypatch.setattr(_engine, "all_parsers", lambda: [stub])
        path = tmp_path / "n.dat"
        path.write_text(text, encoding="utf-8")
        with NetworkParser(str(path)):
            pass

        return [(r.line, r.nline, r.format) for r in stub.records]

    return _parse


def test_continued_lines_become_one_record(parse):
    assert parse("STMT a \\\n  b \\\n  c\n") == [("STMT a b c", 1, "stmt")]


def test_the_next_statement_is_unaffected(parse):
    records = parse("STMT a \\\n  b\nSTMT c\n")

    assert records == [("STMT a b", 1, "stmt"), ("STMT c\n", 3, "stmt")]


def test_blank_lines_inside_a_continuation_are_skipped(parse):
    assert parse("STMT a \\\n\n   \n  b\n") == [("STMT a b", 1, "stmt")]


def test_comment_lines_inside_a_continuation_go_to_the_end(parse):
    records = parse("STMT a \\\n% grain\n  b\n")

    assert records == [("STMT a b % grain", 1, "stmt")]


def test_the_handler_is_detected_on_the_joined_line(parse):
    assert parse("STMT a \\\n  END\n") == [("STMT a END", 1, "ended")]


def test_continuation_at_end_of_file_is_an_error(parse):
    with pytest.raises(ParserError, match="end of file"):
        parse("STMT a \\\n")


def test_unrecognised_continued_line_is_an_error(parse):
    with pytest.raises(ParserError, match="continuation"):
        parse("a \\\nSTMT b\n")


def test_comment_line_ending_in_the_marker_is_not_continued(parse):
    assert parse("% note \\\nSTMT b\n") == [("STMT b\n", 2, "stmt")]


def test_by_default_a_parser_has_no_continuation_or_comment_lines():
    parser = _PlainParser()

    assert parser.continuation("a &") is None
    assert parser.comment("# a") is None
