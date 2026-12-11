# ABOUTME: Renders split template blocks: validates every block first, then renders
# ABOUTME: Resolves USE layering, registers DEFINEs and CSE groups, echoes directives;
# ABOUTME: an IF's body is rendered when its condition holds, else copied raw

from typing import Dict, List, Sequence, Set, Union

from ...errors import ParserError
from .blocks import Block, CommandBlock, IfBlock, TextBlock
from .commands import COMMANDS, Define
from .commands.repeat.groups import problem as cse_group_problem
from .conditions import CONDITIONS
from .context import RenderContext
from .placeholders import split_line
from .errors import TemplateError
from .resolve import Resolved, check_groups, compile_replacements, layer


def _all_groups() -> Dict[str, Set[str]]:
    """Every option group any command accepts, with the union of its keys."""
    groups: Dict[str, Set[str]] = {}
    for cls in COMMANDS.values():
        for name, keys in cls.groups.items():
            groups.setdefault(name, set()).update(keys)

    return groups


def _error(block: CommandBlock, error: TemplateError, ctx: RenderContext) -> ParserError:
    """ParserError at the body line, the line or the header *error* points at."""
    if error.body_index is not None:
        nline = block.line + len(block.header_lines) + error.body_index
        text = block.body_lines[error.body_index]
    else:
        nline = error.nline or block.line
        index = nline - block.line
        lines = block.header_lines
        text = lines[index] if 0 <= index < len(lines) else lines[0]

    return ParserError(str(error), text.rstrip("\r\n"), nline, ctx.file)


def _prepare(block: CommandBlock, ctx: RenderContext) -> Resolved:
    """Validate one block and return its resolved options; register DEFINEs."""
    command = block.command
    try:
        options = layer(block.options, ctx.defines)
        accepted = _all_groups() if isinstance(command, Define) else command.groups
        check_groups(command.keyword, options, accepted)
        indent, _ = split_line(block.header_lines[0])
        resolved = Resolved(options, compile_replacements(options), indent)
        command.validate(block.body_lines, resolved, ctx)
    except TemplateError as e:
        raise _error(block, e, ctx) from e.__cause__

    if isinstance(command, Define):
        if command.name in ctx.defines:
            error = TemplateError(f"DEFINE {command.name} given twice")
            raise _error(block, error, ctx)

        ctx.defines[command.name] = options

    return resolved


def echo(lines: List[str], comment: str) -> str:
    """Directive lines as comments, each keeping its own indentation."""
    out = []
    for line in lines:
        text = line.rstrip("\r\n")
        content = text.lstrip()
        indent = text[: len(text) - len(content)]
        out.append(f"{indent}{comment} {content}".rstrip() + "\n")

    return "".join(out)


# A block outside an IF, or one in an IF's body
_Plain = Union[TextBlock, CommandBlock]


def _check_cse_groups(blocks: Sequence[_Plain], ctx: RenderContext) -> None:
    """Every CSE group has its ``REPEAT IN cses`` block and at least one member."""
    found = cse_group_problem(ctx)
    if found is None:
        return

    command, message = found
    block = next(
        b for b in blocks if isinstance(b, CommandBlock) and id(b.command) == command
    )
    raise _error(block, TemplateError(message), ctx)


def _holds(block: IfBlock, ctx: RenderContext) -> bool:
    """Whether the IF's condition (``NOT`` applied) holds for the network."""
    command = block.command
    test = CONDITIONS.get(command.condition)
    if test is None:
        known = ", ".join(sorted(CONDITIONS))
        message = f"Unknown IF condition {command.condition}; known: {known}"
        raise ParserError(
            message, block.header_lines[0].rstrip("\r\n"), block.line, ctx.file
        )

    return test(ctx.net, ctx.cg) != command.negate


def _live(blocks: List[Block], holds: Dict[int, bool]) -> List[_Plain]:
    """The blocks to render: those outside an IF and the bodies of true IFs."""
    live: List[_Plain] = []
    for block in blocks:
        if not isinstance(block, IfBlock):
            live.append(block)
        elif holds[id(block)]:
            live.extend(block.blocks)

    return live


def _render_command(block: CommandBlock, resolved: Resolved, ctx: RenderContext) -> str:
    """Render one directive; errors become ParserErrors at its lines."""
    try:
        return block.command.render(block.body_lines, resolved, ctx)
    except TemplateError as e:
        raise _error(block, e, ctx) from e.__cause__
    except Exception as e:
        # Network or codegen failures (e.g. no radiation bands): report them at
        # the directive, keeping the original exception as the cause.
        keyword = block.command.keyword
        error = TemplateError(f"{keyword} failed: {type(e).__name__}: {e}")
        raise _error(block, error, ctx) from e


def _directive(lines: List[str], comment: str, ctx: RenderContext) -> str:
    """Directive lines echoed as comments, or nothing with echo off."""
    return echo(lines, comment) if ctx.echo_directives else ""


def _render_plain(
    block: _Plain, prepared: Dict[int, Resolved], comment: str, ctx: RenderContext
) -> str:
    """A text block as is; a directive echoed and rendered."""
    if isinstance(block, TextBlock):
        return "".join(block.lines)

    return (
        _directive(block.header_lines, comment, ctx)
        + _render_command(block, prepared[id(block)], ctx)
        + _directive(block.end_lines, comment, ctx)
    )


def _raw(block: _Plain, comment: str, ctx: RenderContext) -> str:
    """A block of a false IF: text and bodies as written, directive lines echoed."""
    if isinstance(block, TextBlock):
        return "".join(block.lines)

    return (
        _directive(block.header_lines, comment, ctx)
        + "".join(block.body_lines)
        + _directive(block.end_lines, comment, ctx)
    )


def render_blocks(blocks: List[Block], ctx: RenderContext) -> str:
    """Validate every block, then render them all in order.

    An IF whose condition holds is rendered like the blocks of its body; one
    whose condition fails is neither validated nor expanded: its body is copied
    as written, its directive lines echoed like any directive.

    Args:
        blocks: Blocks from ``split_blocks``.
        ctx: Render context; its ``defines`` fill up as DEFINEs are met.

    Returns:
        The generated text.

    Raises:
        ParserError: On an unknown IF condition or the first invalid block,
            before anything is rendered; on a body line that cannot be
            expanded; or at the directive whose rendering failed in the network
            or codegen (the original exception is the cause).
    """
    holds = {id(b): _holds(b, ctx) for b in blocks if isinstance(b, IfBlock)}
    live = _live(blocks, holds)
    prepared = {
        id(block): _prepare(block, ctx)
        for block in live
        if isinstance(block, CommandBlock)
    }
    _check_cse_groups(live, ctx)
    comment = ctx.comment or ctx.cg.lang.comment
    out: List[str] = []
    for block in blocks:
        if not isinstance(block, IfBlock):
            out.append(_render_plain(block, prepared, comment, ctx))
            continue

        out.append(_directive(block.header_lines, comment, ctx))
        for inner in block.blocks:
            if holds[id(block)]:
                out.append(_render_plain(inner, prepared, comment, ctx))
            else:
                out.append(_raw(inner, comment, ctx))
        out.append(_directive(block.end_lines, comment, ctx))

    return "".join(out)
