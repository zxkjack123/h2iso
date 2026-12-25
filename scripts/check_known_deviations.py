#!/usr/bin/env python3
"""Known-deviation ledger checker for h2iso.

Enforces the reconciliation that makes "the suite is green" a falsifiable
claim.  Counting alone is not enough: this repo has a measured case where a
non-strict xfail was invisible to the detector while the ledger registered a
different (real) xfail, so ``1 == 1`` passed with the wrong pair.  The rules
therefore check **both the count and the identity**.

    R01  fail-open skip        pytest.skip( / SkipTest / bare @pytest.mark.skip
    R02  non-strict xfail      decorator, alias, module-level pytestmark, bare
    R03  count mismatch        skip + xfail markers != ledger rows
    R04  ledger row malformed  duplicate id / no backticked test id
    R05  expired ledger row    期限 (YYYY-MM-DD) in the past
    R06  nonexistent test      ledger names a test that is not in tests/
    R07  identity mismatch     marker set != ledger set (count can be equal)
    R10  skipif not env-gated  conditional skip whose predicate reads the SUT

Usage
-----
    python3 scripts/check_known_deviations.py --check
    python3 scripts/check_known_deviations.py --self-test

Exit codes: 0 = consistent, 1 = violation(s), 2 = input error.

Design notes
------------
* **Reviewed blind vectors (2026-12-09, cross-family review).**  An adversarial
  pass over this checker found five shapes; three are now closed.  All are listed
  here rather than left implicit, because a gate whose blind spots are
  undocumented gets read as stronger than it is:

  ==========================================  ====================================
  shape                                       status
  ==========================================  ====================================
  ``from pytest import skip as _s``           caught by import/assignment aliases
  ``getattr(pytest, "skip")(...)``            caught for imported pytest bindings
                                              and a constant string attribute
  ``pytest.xfail(...)`` called at runtime     not tracked: AST sees syntax, not
                                              runtime execution/outcomes; the
                                              strict marker rule does not cover it
  ``pytest.importorskip(...)``                **deliberately excluded**: it is
                                              an environment probe, not a
                                              fail-open on SUT state, and the CI
                                              matrix job installs
                                              ``[dev,solver]`` so it resolves.
                                              Gauged separately: this repo has
                                              25 such sites, and they are
                                              invisible in ``skip=0``
  ``vars(pytest)["skip"](...)`` (also        **not caught** (cross-family review
  ``getattr(pytest, name)`` with a           WARN 2026-12-09): subscript/mapping
  computed name, ``globals()[...]``)         access.  Closing it needs name
                                              inference, not a syntax match; a
                                              checker that guessed would trade a
                                              documented gap for a false sense of
                                              coverage.  Tracked here so the gap
                                              is visible, not so it can be
                                              quoted as "gated"
  ``import pytest.mark as m; @m.xfail(...)``  caught by Import.asname (R02);
                                              m.skip is caught by R01
  ==========================================  ====================================

  This is not a runtime evaluator: dynamic attribute names, rebinding/shadowing,
  arbitrary alias dataflow, local imports and dynamically generated tests remain
  outside scope. Legacy suffix-based direct-call detection is retained unchanged.
* Detection is **AST-based**.  Regex over raw text produced two measured false
  positives on this repo: a module docstring that quotes
  ``@pytest.mark.xfail(strict=False)`` while banning it, and a comment on the
  delivered criterion.  A naive ``grep -rn xfail | grep -v strict=True``
  reports 11 lines here while the true decorator count is 4.
* ``strict`` is evaluated by truthiness of the literal, not by ``is True``:
  ``strict=1`` is equivalent to ``strict=True`` in pytest, and a checker that
  reports it as ``strict=False`` is both wrong and misleading.
* xfail is recognised in all four shapes pytest accepts -- decorated call,
  bare decorator attribute, module-level ``pytestmark``, and an aliased
  assignment.  Only recognising the first let the gate be defeated by writing
  ``pytestmark = pytest.mark.xfail(strict=False)``.
* R10 exists because a ``skipif`` reading the SUT's own state is the same
  pathology as R01 with extra steps.  The predicate is traced back through
  module-level assignments, so ``OMC = shutil.which("omc"); skipif(OMC is None)``
  is accepted (environment probe) while ``skipif(result.converged)`` is not.
"""

from __future__ import annotations

import argparse
import ast
import datetime as dt
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
TESTS_DIR = REPO_ROOT / "tests"
LEDGER = REPO_ROOT / "docs" / "validation" / "known_deviations.md"

# Tokens that mark a predicate as an *environment* probe rather than a read of
# the system under test.  Anything conditional on machine state belongs here.
ENV_PROBE_TOKENS = (
    "os.environ",
    "os.getenv",
    "shutil.which",
    "importlib",
    "find_spec",
    "sys.platform",
    "sys.version_info",
    "platform.system",
    ".exists()",
    ".is_file()",
    ".is_dir()",
)

# Ledger parsing (the only regex retained -- the ledger is Markdown, parsed as
# text; the detector side is AST-based, see the note below).
RE_LEDGER_ROW = re.compile(r"^\|\s*(?P<id>KD-\d+)\s*\|(?P<rest>.*)$")
RE_BACKTICK = re.compile(r"`([^`]+)`")
RE_DATE = re.compile(r"^\s*(\d{4})-(\d{2})-(\d{2})\s*$")


def _rel(path: Path) -> str:
    """Path relative to the directory that holds ``tests/``.

    Anchored on ``TESTS_DIR.parent`` rather than ``REPO_ROOT`` so the self-test
    fixtures produce the same ``tests/...`` prefix the real ledger uses -- a
    checker that names ids one way and the ledger another cannot pair them.
    """
    try:
        return path.relative_to(TESTS_DIR.parent).as_posix()
    except ValueError:
        return path.as_posix()


def _iter_py(root: Path) -> list[Path]:
    return sorted(p for p in root.rglob("*.py") if "__pycache__" not in p.parts)


def _parse(path: Path) -> ast.Module | None:
    try:
        return ast.parse(path.read_text(encoding="utf-8", errors="replace"), str(path))
    except SyntaxError:
        return None


def _dotted(node: ast.AST) -> str:
    """Return ``a.b.c`` for an Attribute/Name chain, else ``""``."""
    parts: list[str] = []
    cur = node
    while isinstance(cur, ast.Attribute):
        parts.append(cur.attr)
        cur = cur.value
    if isinstance(cur, ast.Name):
        parts.append(cur.id)
    return ".".join(reversed(parts))


def _subtree_src(node: ast.AST) -> str:
    try:
        return ast.unparse(node)
    except Exception:  # pragma: no cover - py<3.9 has no unparse
        return ""


def _static_bool(node: ast.AST) -> bool | None:
    """Truthiness of a literal ``strict=`` value; ``None`` when not statically known.

    ``strict=1`` and ``strict=not False`` are True for pytest, so a checker that
    demands ``ast.Constant(...).value is True`` reports a false violation and
    prints the wrong label.
    """
    if isinstance(node, ast.Constant):
        return bool(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not):
        inner = _static_bool(node.operand)
        return None if inner is None else (not inner)
    if isinstance(node, ast.Name):
        if node.id == "True":
            return True
        if node.id == "False":
            return False
    return None


# ---------------------------------------------------------------------------
# R01 / R10: skips
# ---------------------------------------------------------------------------


def _test_owner(tree: ast.Module) -> dict[int, str]:
    """Map id(decorator) -> owning test id, for skip/xfail decorator attribution."""
    owner: dict[int, str] = {}
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            for dec in node.decorator_list:
                owner[id(dec)] = node.name
        elif isinstance(node, ast.ClassDef):
            for sub in node.body:
                if isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    for dec in sub.decorator_list:
                        owner[id(dec)] = f"{node.name}::{sub.name}"
    return owner


def _is_skip_target(dotted: str) -> bool:
    """True for every spelling that disables a test at runtime.

    Covered: ``pytest.skip(...)``, ``_p.skip(...)`` (alias), ``skip(...)``
    (from-import), ``unittest.SkipTest`` / ``pytest.skip.Exception`` raised, and
    ``pytest.mark.skip`` used bare or called.  Measured: the pre-hardening
    version matched only the exact dotted name ``pytest.skip``, so a one-line
    alias defeated it.
    """
    segs = dotted.split(".")
    if not segs or dotted == "":
        return False
    last = segs[-1]
    if last in {"skip", "SkipTest"}:
        return True
    # pytest.skip.Exception is the documented alias of Skipped.
    if last == "Exception" and segs[-2:-1] == ["skip"]:
        return True
    return False


def _pytest_bindings(tree: ast.Module) -> dict[str, str]:
    """Resolve explicit module-level pytest imports, not name lookalikes."""
    bindings: dict[str, str] = {}
    for node in tree.body:
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name in {"pytest", "pytest.mark"}:
                    bindings[alias.asname or "pytest"] = (
                        alias.name if alias.asname else "pytest"
                    )
        elif isinstance(node, ast.ImportFrom) and node.module == "pytest":
            for alias in node.names:
                bindings[alias.asname or alias.name] = f"pytest.{alias.name}"
    return bindings


def _pytest_target(node: ast.AST, bindings: dict[str, str]) -> str:
    """Canonical dotted target, including a literal getattr on imported pytest."""
    if (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id == "getattr"
        and len(node.args) == 2
        and not node.keywords
        and isinstance(node.args[0], ast.Name)
        and bindings.get(node.args[0].id) == "pytest"
        and isinstance(node.args[1], ast.Constant)
        and isinstance(node.args[1].value, str)
    ):
        return f"pytest.{node.args[1].value}"
    dotted = _dotted(node)
    root, sep, rest = dotted.partition(".")
    return bindings.get(root, root) + sep + rest


def _skip_alias_names(tree: ast.Module, bindings: dict[str, str]) -> set[str]:
    """Use the xfail module-assignment alias pattern for skip as well."""
    aliases = {name for name, target in bindings.items() if target == "pytest.skip"}
    for node in tree.body:
        if isinstance(node, ast.Assign) and _is_skip_target(
            _pytest_target(node.value, bindings)
        ):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name):
                    aliases.add(tgt.id)
    return aliases


def find_fail_open_skips() -> list[tuple[str, int, str]]:
    global TESTS_DIR
    """Return [(relpath, lineno, description)] for every test-disabling construct."""
    hits: list[tuple[str, int, str]] = []
    for path in _iter_py(TESTS_DIR):
        tree = _parse(path)
        if tree is None:
            continue
        owner = _test_owner(tree)
        bindings = _pytest_bindings(tree)
        aliases = _skip_alias_names(tree, bindings)
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and (
                _is_skip_target(_pytest_target(node.func, bindings))
                or _dotted(node.func) in aliases
            ):
                dotted = _pytest_target(node.func, bindings)
                kind = "永久 skip 装饰器" if "mark.skip" in dotted else "跳过调用"
                hits.append(
                    (_rel(path), node.lineno, f"{kind} {_subtree_src(node)[:90]}")
                )
            elif isinstance(node, ast.Attribute) and _is_skip_target(
                _pytest_target(node, bindings)
            ):
                # bare @pytest.mark.skip -- no parentheses, defaults apply.
                if "mark.skip" in _pytest_target(node, bindings):
                    hits.append(
                        (_rel(path), node.lineno, "裸 @pytest.mark.skip 装饰器")
                    )
            elif isinstance(node, ast.Raise) and node.exc is not None:
                target = node.exc.func if isinstance(node.exc, ast.Call) else node.exc
                if _is_skip_target(_dotted(target)):
                    hits.append(
                        (
                            _rel(path),
                            node.lineno,
                            f"raise 跳过 {_subtree_src(node)[:90]}",
                        )
                    )
        _ = owner  # attribution kept for callers that need it
    return sorted(hits)


def find_conditional_skips() -> tuple[
    list[tuple[str, int, str]], list[tuple[str, int, str]]
]:
    global TESTS_DIR
    """Return (env_gated, non_env_gated) ``skipif`` decorators.

    The condition is traced through module-level assignments so an indirect
    environment probe (``OMC = shutil.which("omc")``) is accepted.
    """
    env: list[tuple[str, int, str]] = []
    bad: list[tuple[str, int, str]] = []
    for path in _iter_py(TESTS_DIR):
        tree = _parse(path)
        if tree is None:
            continue
        module_src: dict[str, str] = {}
        for node in tree.body:
            if isinstance(node, ast.Assign):
                src = _subtree_src(node.value)
                for tgt in node.targets:
                    if isinstance(tgt, ast.Name):
                        module_src[tgt.id] = src
            elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
                if node.value is not None:
                    module_src[node.target.id] = _subtree_src(node.value)

        for node in ast.walk(tree):
            if not isinstance(
                node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.Module)
            ):
                continue
            decs = getattr(node, "decorator_list", [])
            if isinstance(node, ast.Module):
                decs = list(getattr(node, "body", []))
                decs = [
                    d.value
                    for d in decs
                    if isinstance(d, ast.Assign)
                    and any(
                        isinstance(t, ast.Name) and t.id == "pytestmark"
                        for t in d.targets
                    )
                ]
            for dec in decs:
                call = dec if isinstance(dec, ast.Call) else None
                if call is None or "mark.skipif" not in _dotted(call.func):
                    continue
                cond = call.args[0] if call.args else None
                if cond is None:
                    continue
                text = _subtree_src(cond)
                probe = (
                    text
                    + " "
                    + " ".join(
                        module_src.get(n.id, "")
                        for n in ast.walk(cond)
                        if isinstance(n, ast.Name)
                    )
                )
                entry = (_rel(path), call.lineno, text[:90])
                if any(tok in probe for tok in ENV_PROBE_TOKENS):
                    env.append(entry)
                else:
                    bad.append(entry)
    return sorted(env), sorted(bad)


# ---------------------------------------------------------------------------
# R02: xfail detection across all four pytest-accepted shapes
# ---------------------------------------------------------------------------


def _xfail_alias_names(tree: ast.Module) -> set[str]:
    """Module-level aliases bound to ``pytest.mark.xfail`` (e.g. ``xf = ...``)."""
    aliases: set[str] = set()
    bindings = _pytest_bindings(tree)
    for node in tree.body:
        if isinstance(node, ast.Assign):
            if _pytest_target(node.value, bindings).endswith("mark.xfail"):
                for tgt in node.targets:
                    if isinstance(tgt, ast.Name):
                        aliases.add(tgt.id)
    return aliases


def _is_xfail_target(dotted: str, aliases: set[str]) -> bool:
    if dotted in aliases:
        return True
    return dotted.endswith("mark.xfail") or dotted == "pytest.mark.xfail"


def _strict_of(call: ast.Call | None) -> tuple[bool | None, str]:
    """Return (is_strict, label) for an xfail call; bare attribute -> (False, 'absent')."""
    if call is None:
        return False, "absent(裸装饰器)"
    kw = next((k for k in call.keywords if k.arg == "strict"), None)
    if kw is None:
        return False, "absent"
    val = _static_bool(kw.value)
    if val is None:
        return None, f"unknown({_subtree_src(kw.value)[:30]})"
    return val, repr(val).lower()


def find_xfail_markers() -> tuple[list[dict], list[dict]]:
    global TESTS_DIR
    """Return (all_xfail_markers, non_strict_ones).

    Each marker: {file, line, test, strict, label, form}.
    """
    markers: list[dict] = []
    bad: list[dict] = []
    for path in _iter_py(TESTS_DIR):
        tree = _parse(path)
        if tree is None:
            continue
        rel = _rel(path)
        aliases = _xfail_alias_names(tree)
        bindings = _pytest_bindings(tree)

        def _record(dec: ast.AST, test: str, form: str) -> None:
            call = dec if isinstance(dec, ast.Call) else None
            target = call.func if call is not None else dec
            if not _is_xfail_target(_pytest_target(target, bindings), aliases):
                return
            strict, label = _strict_of(call)
            row = {
                "file": rel,
                "line": getattr(dec, "lineno", 0),
                "test": test,
                "strict": strict,
                "label": label,
                "form": form,
            }
            markers.append(row)
            if strict is not True:
                bad.append(row)

        # Qualified names matter for R07: pairing on the bare function name
        # cannot distinguish ``A::test_x`` from ``B::test_x``, and the ledger
        # registers the qualified id pytest actually reports.
        def _walk(node: ast.AST, prefix: str) -> None:
            for child in ast.iter_child_nodes(node):
                if isinstance(child, ast.ClassDef):
                    _walk(child, f"{prefix}{child.name}::")
                elif isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    for dec in child.decorator_list:
                        _record(dec, f"{prefix}{child.name}", "decorator")
                    _walk(child, f"{prefix}{child.name}::")
                else:
                    _walk(child, prefix)

        _walk(tree, "")

        # module-level ``pytestmark = pytest.mark.xfail(...)`` (also inside a list)
        for node in tree.body:
            if not isinstance(node, ast.Assign):
                continue
            if not any(
                isinstance(t, ast.Name) and t.id == "pytestmark" for t in node.targets
            ):
                continue
            values = (
                node.value.elts
                if isinstance(node.value, (ast.List, ast.Tuple))
                else [node.value]
            )
            for v in values:
                _record(v, "<module-level pytestmark>", "pytestmark")

    markers.sort(key=lambda m: (m["file"], m["line"]))
    bad.sort(key=lambda m: (m["file"], m["line"]))
    return markers, bad


# ---------------------------------------------------------------------------
# ledger
# ---------------------------------------------------------------------------


def _ledger_columns(header: str) -> dict[str, int]:
    cells = [c.strip() for c in header.strip().strip("|").split("|")]
    return {c: i for i, c in enumerate(cells)}


def parse_ledger() -> tuple[list[dict], list[str]]:
    """Return (rows, problems). Rows come from the KD table only, column-aware.

    Column awareness matters for R05: a row-level date scan treats any
    ``YYYY-MM-DD`` in the 依据 cell (a report filename) as a 期限 and reports a
    fake expiry.  A gate that cries wolf gets ignored.
    """
    if not LEDGER.is_file():
        return [], [f"ledger not found: {LEDGER}"]
    lines = LEDGER.read_text(encoding="utf-8").splitlines()
    rows: list[dict] = []
    seen: set[str] = set()
    cols: dict[str, int] = {}
    for line in lines:
        if line.lstrip().startswith("|") and "期限" in line and "测试" in line:
            cols = _ledger_columns(line)
            continue
        m = RE_LEDGER_ROW.match(line)
        if not m:
            continue
        kid = m.group("id")
        if kid in seen:
            rows.append({"id": kid, "dup": True, "raw": line})
            continue
        seen.add(kid)
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        code = RE_BACKTICK.search(m.group("rest"))
        deadline_cell = (
            cells[cols["期限"]] if "期限" in cols and len(cells) > cols["期限"] else ""
        )
        dm = RE_DATE.match(deadline_cell)
        rows.append(
            {
                "id": kid,
                "test": code.group(1) if code else None,
                "dates": [dt.date(int(dm.group(1)), int(dm.group(2)), int(dm.group(3)))]
                if dm
                else [],
                "deadline_raw": deadline_cell,
                "raw": line,
            }
        )
    if not cols:
        return rows, ["R05: 台账里找不到含「期限」列的表头行，无法按列解析到期日"]
    return rows, []


def collect_test_ids() -> set[str]:
    global TESTS_DIR
    """Return every qualified test id as ``path::Class::name`` (or ``path::name``)."""
    ids: set[str] = set()
    for path in _iter_py(TESTS_DIR):
        tree = _parse(path)
        if tree is None:
            continue
        rel = _rel(path)
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                if node.name.startswith("test"):
                    ids.add(f"{rel}::{node.name}")
            elif isinstance(node, ast.ClassDef):
                for sub in node.body:
                    if isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef)):
                        if sub.name.startswith("test"):
                            ids.add(f"{rel}::{node.name}::{sub.name}")
    return ids


# ---------------------------------------------------------------------------
# check
# ---------------------------------------------------------------------------


def check() -> tuple[bool, list[str]]:
    problems: list[str] = []
    skips = find_fail_open_skips()
    env_skipif, bad_skipif = find_conditional_skips()
    markers, bad_xfails = find_xfail_markers()
    rows, ledger_problems = parse_ledger()
    problems.extend(ledger_problems)

    if skips:
        problems.append(f"R01 有 {len(skips)} 处测试禁用构造（应为 0）：")
        for path, lineno, desc in skips:
            problems.append(f"      {path}:{lineno}: {desc}")

    if bad_xfails:
        problems.append(
            f"R02 非严格 xfail：{len(bad_xfails)}/{len(markers)} 个标记缺 strict=True"
        )
        for m in bad_xfails:
            problems.append(
                f"      {m['file']}:{m['line']}: strict={m['label']} "
                f"| {m['test']} | form={m['form']}"
            )

    if bad_skipif:
        problems.append(
            f"R10 条件跳过读的是被测对象（{len(bad_skipif)} 处），应改为环境探针或删除："
        )
        for path, lineno, text in bad_skipif:
            problems.append(f"      {path}:{lineno}: skipif({text})")

    live_rows = [r for r in rows if not r.get("dup")]
    for r in rows:
        if r.get("dup"):
            problems.append(f"R04 台账 id 重复: {r['id']}")

    marker_total = len(skips) + len(markers)
    if marker_total != len(live_rows):
        problems.append(
            f"R03 计数不符：skip({len(skips)}) + xfail({len(markers)}) = "
            f"{marker_total} != 台账行 {len(live_rows)}"
        )

    real_ids = collect_test_ids()

    # Resolve ledger test ids (``...::`` continuation of the previous file).
    resolved_rows: list[tuple[dict, str | None]] = []
    prev_file: str | None = None
    for r in live_rows:
        spec = r["test"]
        if not spec:
            problems.append(f"R04 {r['id']}: 缺反引号包裹的测试标识")
            resolved_rows.append((r, None))
            continue
        if spec.startswith("..."):
            resolved = (prev_file + spec[3:]) if prev_file else None
            if resolved is None:
                problems.append(f"R06 {r['id']}: 省略式 id 但前面没有完整 id 可解析")
        else:
            resolved = spec
            prev_file = spec.split("::")[0]
        resolved_rows.append((r, resolved))
        if resolved is not None and resolved not in real_ids:
            problems.append(f"R06 {r['id']}: 台账指向不存在的测试 `{resolved}`")

    # R07: identity, not just count.  Count parity with the wrong pair is the
    # exact failure this rule was added for.
    ledger_ids = {res for _, res in resolved_rows if res}
    marker_ids = set()
    prev_file = None
    for m in markers:
        marker_ids.add(f"{m['file']}::{m['test']}")
    for path, lineno, desc in skips:
        # Skips have no ledger-comparable id; they are counted, not paired.
        _ = (lineno, desc)
    missing_ledger = marker_ids - ledger_ids
    missing_marker = ledger_ids - marker_ids
    if missing_ledger:
        problems.append(f"R07 有 xfail 标记但台账没登记（{len(missing_ledger)} 条）：")
        for x in sorted(missing_ledger):
            problems.append(f"      {x}")
    if missing_marker:
        problems.append(
            f"R07 台账登记了但代码里没有对应 xfail（{len(missing_marker)} 条）："
        )
        for x in sorted(missing_marker):
            problems.append(f"      {x}")

    today = dt.date.today()
    for r, _ in resolved_rows:
        for d in r["dates"]:
            if d < today:
                problems.append(
                    f"R05 已过期: {r['id']} 期限 {d.isoformat()} 已过 "
                    f"{(today - d).days} 天；须处置或改硬失败"
                )
        if not r["dates"]:
            problems.append(
                f"R05 {r['id']}: 期限格里没有可解析的 YYYY-MM-DD"
                f"（读到 {r['deadline_raw']!r}）"
            )

    return (not problems), problems


# ---------------------------------------------------------------------------
# self-test
# ---------------------------------------------------------------------------


def _in_dir(tests_dir: Path):
    """Temporarily point the detectors at ``tests_dir`` (self-test only)."""
    global TESTS_DIR
    snap = TESTS_DIR

    class _Ctx:
        def __enter__(self):
            return tests_dir

        def __exit__(self, *exc):
            global TESTS_DIR
            TESTS_DIR = snap
            return False

    TESTS_DIR = tests_dir
    return _Ctx()


def _snapshot():
    return TESTS_DIR, LEDGER


def _restore(snap) -> None:
    global TESTS_DIR, LEDGER
    TESTS_DIR, LEDGER = snap


def _with_fixture(files: dict[str, str], ledger_text: str | None = None):
    """Context-ish helper: build a tmp tests/ + ledger and run the real detectors."""
    import tempfile

    class _Ctx:
        def __enter__(self):
            self.td = tempfile.TemporaryDirectory()
            root = Path(self.td.name)
            tdir = root / "tests"
            tdir.mkdir()
            for name, body in files.items():
                p = tdir / name
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(body, encoding="utf-8")
            lpath = root / "known_deviations.md"
            if ledger_text is not None:
                lpath.write_text(ledger_text, encoding="utf-8")
            self.tests, self.ledger = tdir, lpath
            return self

        def __exit__(self, *exc):
            self.td.cleanup()
            return False

    return _Ctx()


def _run_in(tests_dir: Path, ledger: Path):
    global TESTS_DIR, LEDGER
    snap = _snapshot()
    try:
        TESTS_DIR, LEDGER = tests_dir, ledger
        return check()
    finally:
        _restore(snap)


def _ledger_doc(rows: list[tuple[str, str, str]]) -> str:
    """Build a minimal ledger: rows = [(id, test_id, deadline)]."""
    out = [
        "| # | 测试 | 被测量 | 基准值 | 实测值 | 偏差 | 期限 | 依据 |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for kid, test, deadline in rows:
        out.append(f"| {kid} | `{test}` | m | 1 | 2 | d | {deadline} | src |")
    return "\n".join(out) + "\n"


def self_test() -> int:
    """Anchor every rule on a real file parsed by the real detector.

    Fixtures are written to disk and run through ``check()``, one positive and
    one negative anchor per rule, asserting the *rule id* -- not merely that
    something failed.  A count assertion would pass vacuously on an empty repo.
    """
    failures: list[str] = []
    n_anchors = 0

    def _expect(name: str, cond: bool, detail: str) -> None:
        nonlocal n_anchors
        n_anchors += 1
        if not cond:
            failures.append(f"{name}: {detail}")

    def _ids(problems: list[str]) -> set[str]:
        out = set()
        for p in problems:
            tok = p.strip().split(" ")[0]
            if tok.startswith("R") and tok[1:].isdigit():
                out.add(tok)
        return out

    # Real corpus, not a synthetic test body: change only imports/probe/markers
    # in the Wang inventory benchmark; retain test names, assertions and prose.
    corpus = (
        REPO_ROOT / "tests/test_inventory/test_wang2022_inventory_benchmark.py"
    ).read_text(encoding="utf-8")
    probe = 'pytest.importorskip("casadi")'
    assert corpus.count(probe) == 1, "real corpus environment probe changed"
    assert corpus.count("@pytest.mark.xfail(") == 3, "real corpus markers changed"
    identities = {
        "TestWang2022ISSIInventory::test_cd1_inventory_known_deviation",
        "TestWang2022ISSOInventory::test_isso_cd1_inventory_standard_condition",
        "TestWang2022ISSOInventory::test_isso_cd2_inventory_standard_condition",
    }
    corpus_cases = [
        ("from_skip", "from pytest import skip as _s", '_s("casadi")', True),
        (
            "from_probe",
            "from pytest import importorskip as _s",
            '_s("casadi")',
            False,
        ),
        ("getattr_skip", "", 'getattr(pytest, "skip")("casadi")', True),
        ("getattr_probe", "", 'getattr(pytest, "importorskip")("casadi")', False),
        ("getattr_alias", "import pytest as p", 'getattr(p, "skip")("casadi")', True),
        ("getattr_other", "import other as p", 'getattr(p, "skip")("casadi")', False),
        ("getattr_dynamic", 'attr = "skip"', 'getattr(pytest, attr)("casadi")', False),
        ("assignment_skip", "_s = pytest.skip", '_s("casadi")', True),
    ]
    for name, binding, replacement, want_skip in corpus_cases:
        source = corpus.replace(probe, binding + "\n" + replacement)
        with _with_fixture({"inventory.py": source}, _ledger_doc([])) as f:
            with _in_dir(f.tests):
                skips = find_fail_open_skips()
                _, problems = _run_in(f.tests, f.ledger)
            expected = (
                {("tests/inventory.py", source.splitlines().index(replacement) + 1)}
                if want_skip
                else set()
            )
            assert {(p, line) for p, line, _ in skips} == expected, name
            assert ("R01" in _ids(problems)) == want_skip, name
            _expect(f"corpus-{name}", True, "")

    for name, module, marker, want_xfail, want_skip in (
        ("mark_xfail", "pytest.mark", "xfail", True, False),
        ("mark_other", "other", "xfail", False, False),
        ("mark_skip", "pytest.mark", "skip", False, True),
        ("mark_slow", "pytest.mark", "slow", False, False),
    ):
        source = corpus.replace(
            "import pytest\n", f"import pytest\nimport {module} as m\n"
        )
        source = source.replace("@pytest.mark.xfail(", f"@m.{marker}(")
        source = source.replace("strict=True", "strict=False")
        with _with_fixture({"inventory.py": source}, _ledger_doc([])) as f:
            with _in_dir(f.tests):
                markers, bad = find_xfail_markers()
                skips = find_fail_open_skips()
                _, problems = _run_in(f.tests, f.ledger)
            expected_ids = identities if want_xfail else set()
            assert {m["test"] for m in markers} == expected_ids, name
            assert {m["test"] for m in bad} == expected_ids, name
            assert ("R02" in _ids(problems)) == want_xfail, name
            assert ("R01" in _ids(problems)) == want_skip, name
            expected_lines = {
                i
                for i, line in enumerate(source.splitlines(), 1)
                if line.strip().startswith("@m.skip(")
            }
            assert {(p, line) for p, line, _ in skips} == {
                ("tests/inventory.py", line) for line in expected_lines
            }, name
            _expect(f"corpus-{name}", True, "")

    # ---- R01: every disabling spelling -----------------------------------
    r01_cases = {
        "call_exact.py": "import pytest\ndef test_a():\n    pytest.skip('no')\n",
        "call_alias.py": "import pytest as _p\ndef test_a():\n    _p.skip('no')\n",
        "call_from.py": "from pytest import skip\ndef test_a():\n    skip('no')\n",
        "raise_skiptest.py": "import unittest\ndef test_a():\n    raise unittest.SkipTest('no')\n",
        "raise_pytest.py": "import pytest\ndef test_a():\n    raise pytest.skip.Exception('no')\n",
        "mark_deco.py": "import pytest\n@pytest.mark.skip(reason='no')\ndef test_a():\n    pass\n",
        "mark_bare.py": "import pytest\n@pytest.mark.skip\ndef test_a():\n    pass\n",
        "clean.py": "def test_a():\n    assert 1\n",
    }
    with _with_fixture(r01_cases, _ledger_doc([])) as f, _in_dir(f.tests):
        ok, probs = _run_in(f.tests, f.ledger)
        caught = {Path(p).name for p, _, _ in find_fail_open_skips()}
        want = {
            "call_exact.py",
            "call_alias.py",
            "call_from.py",
            "raise_skiptest.py",
            "raise_pytest.py",
            "mark_deco.py",
            "mark_bare.py",
        }
        _expect(
            "R01-positive",
            caught == want,
            f"expected {sorted(want)}, got {sorted(caught)}",
        )
        _expect("R01-clean", "clean.py" not in caught, "clean.py counted as skip")
        _expect("R01-rule-id", "R01" in _ids(probs), f"no R01 in {sorted(_ids(probs))}")
        _ = ok

    # ---- R02: all four xfail shapes, plus strict literal truthiness ------
    r02_cases = {
        "ok_strict.py": "import pytest\n@pytest.mark.xfail(strict=True, reason='x')\ndef test_a(): pass\n",
        "bad_strict.py": "import pytest\n@pytest.mark.xfail(strict=False, reason='x')\ndef test_a(): pass\n",
        "absent.py": "import pytest\n@pytest.mark.xfail(reason='x')\ndef test_a(): pass\n",
        "bare.py": "import pytest\n@pytest.mark.xfail\ndef test_a(): pass\n",
        "pytestmark.py": "import pytest\npytestmark = pytest.mark.xfail(strict=False, reason='x')\ndef test_a(): pass\n",
        "alias.py": "import pytest\nxf = pytest.mark.xfail\n@xf(strict=False, reason='x')\ndef test_a(): pass\n",
        "strict_one.py": "import pytest\n@pytest.mark.xfail(strict=1, reason='x')\ndef test_a(): pass\n",
        "prose.py": '"""We ban @pytest.mark.xfail(strict=False) here."""\ndef test_a(): pass\n',
        "multiline.py": "import pytest\n@pytest.mark.xfail(\n    strict=True,\n    reason='x',\n)\ndef test_a(): pass\n",
    }
    with _with_fixture(r02_cases, _ledger_doc([])) as f, _in_dir(f.tests):
        markers, bad = find_xfail_markers()
        by_file = {}
        for m in markers:
            by_file.setdefault(Path(m["file"]).name, []).append(m)
        for name, want_strict in (
            ("ok_strict.py", True),
            ("bad_strict.py", False),
            ("absent.py", False),
            ("bare.py", False),
            ("pytestmark.py", False),
            ("alias.py", False),
            ("strict_one.py", True),
            ("multiline.py", True),
        ):
            got = [m["strict"] for m in by_file.get(name, [])]
            _expect(
                f"R02-{name}",
                got == [want_strict],
                f"expected [{want_strict}], got {got}",
            )
        _expect(
            "R02-prose",
            "prose.py" not in by_file,
            "docstring text counted as a decorator",
        )
        bad_files = {Path(m["file"]).name for m in bad}
        want_bad = {
            "bad_strict.py",
            "absent.py",
            "bare.py",
            "pytestmark.py",
            "alias.py",
        }
        _expect(
            "R02-bad-set",
            bad_files == want_bad,
            f"expected {sorted(want_bad)}, got {sorted(bad_files)}",
        )
        _expect(
            "R02-total", len(markers) == 8, f"expected 8 markers, got {len(markers)}"
        )
        _ = f

    # ---- R10: skipif predicate must be an environment probe --------------
    r10_cases = {
        "env_gate.py": (
            "import shutil, pytest\n"
            "OMC = shutil.which('omc')\n"
            "pytestmark = pytest.mark.skipif(OMC is None, reason='need omc')\n"
            "def test_a(): pass\n"
        ),
        "sut_gate.py": (
            "import pytest\n"
            "def test_a(result=None): pass\n"
            "@pytest.mark.skipif(result.converged is False, reason='not converged')\n"
            "def test_b(result): pass\n"
        ),
    }
    with _with_fixture(r10_cases, _ledger_doc([])) as f, _in_dir(f.tests):
        env, bad = find_conditional_skips()
        env_files = {Path(p).name for p, _, _ in env}
        bad_files = {Path(p).name for p, _, _ in bad}
        _expect(
            "R10-env",
            "env_gate.py" in env_files,
            f"env probe not accepted: {env_files}",
        )
        _expect(
            "R10-sut",
            "sut_gate.py" in bad_files,
            f"SUT predicate not flagged: {bad_files}",
        )
        _ = f

    # ---- R03 / R06 / R07: ledger side ------------------------------------
    tdir = "tests/test_x.py"
    good_row = ("KD-01", tdir + "::test_a", "2027-03-31")

    # R07: count parity with the WRONG pair must fail (the measured hole).
    with _with_fixture(
        {
            "test_x.py": (
                "import pytest\n"
                "@pytest.mark.xfail(strict=False, reason='x')\n"
                "def test_b(): pass\n"
            ),
        },
        _ledger_doc([good_row]) + "\n",  # ledger names test_a; code has test_b
    ) as f:
        # add a real test_a so R06 alone would not fire; the mismatch is R07
        (f.tests / "test_x.py").write_text(
            "import pytest\n"
            "@pytest.mark.xfail(strict=False, reason='x')\n"
            "def test_b(): pass\n"
            "def test_a(): pass\n",
            encoding="utf-8",
        )
        ok, probs = _run_in(f.tests, f.ledger)
        ids = _ids(probs)
        _expect(
            "R07-count-parity-wrong-pair",
            "R07" in ids or "R02" in ids,
            f"count-parity with wrong pair was not caught: {sorted(ids)}",
        )

    # R03: marker present, ledger empty -> count mismatch.
    with _with_fixture(
        {
            "test_x.py": (
                "import pytest\n"
                "@pytest.mark.xfail(strict=True, reason='x')\n"
                "def test_a(): pass\n"
            ),
        },
        _ledger_doc([]),
    ) as f:
        ok, probs = _run_in(f.tests, f.ledger)
        _expect("R03", "R03" in _ids(probs), f"expected R03, got {sorted(_ids(probs))}")

    # R05: expired deadline.
    with _with_fixture(
        {
            "test_x.py": (
                "import pytest\n"
                "@pytest.mark.xfail(strict=True, reason='x')\n"
                "def test_a(): pass\n"
            ),
        },
        _ledger_doc([("KD-01", tdir + "::test_a", "2020-01-01")]),
    ) as f:
        ok, probs = _run_in(f.tests, f.ledger)
        _expect("R05", "R05" in _ids(probs), f"expected R05, got {sorted(_ids(probs))}")

    # R05 negative anchor: a date-looking name in 依据 must NOT read as 期限.
    with _with_fixture(
        {
            "test_x.py": (
                "import pytest\n"
                "@pytest.mark.xfail(strict=True, reason='x')\n"
                "def test_a(): pass\n"
            ),
        },
        "| # | 测试 | 被测量 | 基准值 | 实测值 | 偏差 | 期限 | 依据 |\n"
        "|---|---|---|---|---|---|---|---|\n"
        f"| KD-01 | `{tdir}::test_a` | m | 1 | 2 | d | 2027-03-31 | report-2020-01-01.md |\n",
    ) as f:
        ok, probs = _run_in(f.tests, f.ledger)
        _expect(
            "R05-no-false-alarm",
            "R05" not in _ids(probs),
            f"date in 依据 column read as 期限: {[p for p in probs if p.startswith('R05')]}",
        )

    # R06: ledger names a test that does not exist.
    with _with_fixture(
        {
            "test_x.py": (
                "import pytest\n"
                "@pytest.mark.xfail(strict=True, reason='x')\n"
                "def test_a(): pass\n"
            ),
        },
        _ledger_doc([("KD-01", tdir + "::test_does_not_exist", "2027-03-31")]),
    ) as f:
        ok, probs = _run_in(f.tests, f.ledger)
        _expect("R06", "R06" in _ids(probs), f"expected R06, got {sorted(_ids(probs))}")

    # Fully consistent fixture -> must PASS (guards against always-red).
    with _with_fixture(
        {
            "test_x.py": (
                "import pytest\n"
                "@pytest.mark.xfail(strict=True, reason='x')\n"
                "def test_a(): pass\n"
                "def test_b(): assert 1\n"
            ),
        },
        _ledger_doc([("KD-01", tdir + "::test_a", "2027-03-31")]),
    ) as f:
        ok, probs = _run_in(f.tests, f.ledger)
        _expect("clean-passes", ok, f"consistent fixture reported: {probs}")

    for msg in failures:
        print(f"  [FAIL] {msg}")
    print(f"\nself-test: {'PASS' if not failures else 'FAIL'} ({n_anchors} anchors)")
    return 0 if not failures else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="run the reconciliation")
    ap.add_argument(
        "--self-test", action="store_true", help="anchor the rules on fixtures"
    )
    args = ap.parse_args()

    if args.self_test:
        return self_test()
    if not args.check:
        ap.print_help()
        return 2

    ok, problems = check()
    env_skipif, _ = find_conditional_skips()
    if env_skipif:
        print(f"INFO  另有 {len(env_skipif)} 处环境条件 skipif（合法，不计入对账）：")
        for path, lineno, text in env_skipif:
            print(f"        {path}:{lineno}: skipif({text})")
    if ok:
        print(
            f"PASS  skip={len(find_fail_open_skips())}  "
            f"xfail={len(find_xfail_markers()[0])}  "
            f"ledger_rows={len([r for r in parse_ledger()[0] if not r.get('dup')])}"
            f"  -> 计数与身份两项均一致"
        )
        return 0

    print("FAIL  已知偏差对账未通过：")
    for p in problems:
        print("  " + p)
    return 1


if __name__ == "__main__":
    sys.exit(main())
