# ABOUTME: Engine raw blocks: a parser's raw_block() claims every line up to the block's
# ABOUTME: closing line as one Record, so no other format sees the lines inside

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


class _Block:
    name = "block"
    priority = 2
    is_reaction = False
    global_re = re.compile(r"^BLOCK\{")


class _StubParser(Parser):
    """``BLOCK{`` opens a raw block closed by a line holding only ``}``."""

    name = "stub"
    priority = 0

    def __init__(self):
        self.handlers = [_Statement(), _Block()]
        self.records = []

    def process(self, records):
        self.records.extend(records)

        return ParseResult([], {})

    def post_process(self, network):
        pass

    def raw_block(self, line):
        return "}" if line.startswith("BLOCK{") else None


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


def test_a_block_becomes_one_record(parse):
    records = parse("BLOCK{\n  a = 1\n  STMT inside\n}\nSTMT after\n")

    assert records == [
        ("BLOCK{\n  a = 1\n  STMT inside\n}", 1, "block"),
        ("STMT after\n", 5, "stmt"),
    ]


def test_the_closing_line_may_be_indented(parse):
    assert parse("BLOCK{\n  a\n   }  \n") == [("BLOCK{\n  a\n   }", 1, "block")]


def test_an_unclosed_block_is_an_error(parse):
    with pytest.raises(ParserError, match="end of file"):
        parse("BLOCK{\n  a = 1\n")


def test_by_default_a_parser_has_no_raw_blocks():
    assert _PlainParser().raw_block("FUNCTION{") is None
