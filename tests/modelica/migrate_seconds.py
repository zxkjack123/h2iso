#!/usr/bin/env python3
"""Migrate the h2iso Modelica models from hour semantics to seconds.

Modelica `time` is always in seconds.  The model internal rates (g/h, 1/h, mol/h)
and residence-time parameters (h) stay as they are; every `der(state)` whose RHS
is an hourly rate is divided by `Seconds_per_hour`, and every `time` comparison
is multiplied by it.  External (parameter) interfaces keep their hour units,
matching cfedr-tritium-models `asipp/main` (PR #17, 2026-12).

Two modes:

  3lc        full migration of CFEDR_2870_3lc_ssp.mo / _B0.mo
             (adds Constants.Seconds_per_hour to the `Constants` record, rewrites
             AccidentTrigger, the t_DD_end windows, the Pulse generator and all
             58 `der(..) = ..` equations)
  der-only   wrap every `der(x) = RHS;` RHS as `(RHS)/<symbol>` and nothing else
             (used for vector_5d_mapping/example_model.mo)

Usage:
  python3 migrate_seconds.py 3lc      <model.mo> [more.mo ...]
  python3 migrate_seconds.py der-only --symbol Seconds_per_hour <model.mo> [...]
"""

from __future__ import annotations

import sys

S3 = "Constants.Seconds_per_hour"

CONSTANT_LINE = (
    '    constant Real Seconds_per_hour(unit="s/h") = 3600\n'
    '      "Conversion factor hours -> seconds (Modelica \\"time\\" is in seconds)";\n'
)


def wrap_der_rhs(src: str, symbol: str) -> tuple[str, int]:
    """Wrap every `der(x) = RHS;` RHS in `(RHS)/<symbol>`."""
    edits: list[tuple[int, int, str]] = []
    i = 0
    while True:
        j = src.find("der(", i)
        if j < 0:
            break
        k = j + 3
        depth = 0
        while True:
            c = src[k]
            if c == "(":
                depth += 1
            elif c == ")":
                depth -= 1
                if depth == 0:
                    break
            k += 1
        m = k + 1
        while src[m] in " \t":
            m += 1
        assert src[m] == "=", f"unexpected text after der(): {src[j : j + 40]!r}"
        m += 1
        while src[m] in " \t\r\n":
            m += 1
        depth = 0
        e = m
        while True:
            c = src[e]
            if c == "(":
                depth += 1
            elif c == ")":
                depth -= 1
            elif c == ";" and depth == 0:
                break
            e += 1
        rhs = src[m:e]
        assert '"' not in rhs, f"string literal inside der RHS, refusing: {rhs[:60]!r}"
        assert symbol not in rhs, f"RHS already migrated: {rhs[:60]!r}"
        edits.append((m, e, "(" + rhs + ")/" + symbol))
        i = e
    for start, end, text in reversed(edits):
        src = src[:start] + text + src[end:]
    return src, len(edits)


def migrate_3lc(src: str) -> tuple[str, dict[str, int]]:
    n: dict[str, int] = {}

    # 1. constants record ---------------------------------------------------
    assert src.count("  end Constants;") == 1
    src = src.replace("  end Constants;", CONSTANT_LINE + "  end Constants;", 1)
    n["constant"] = 1

    # 2. AccidentTrigger: the tanh argument must be dimensionless ------------
    old_trigger = (
        "    trigger = 0.5*(1 + tanh(200*(time - t_trigger)))\n"
        "            * 0.5*(1 + tanh(200*(t_trigger + dt_window - time)));"
    )
    new_trigger = (
        "    trigger = 0.5*(1 + tanh(smoothness/Constants.Seconds_per_hour*(time - t_trigger*Constants.Seconds_per_hour)))\n"
        "            * 0.5*(1 + tanh(smoothness/Constants.Seconds_per_hour*((t_trigger + dt_window)*Constants.Seconds_per_hour - time)));"
    )
    assert src.count(old_trigger) == 1, "AccidentTrigger equation not found verbatim"
    src = src.replace(old_trigger, new_trigger, 1)
    old_decl = (
        '    parameter Real dt_window(unit="h") = 1.0  "Accident duration window";\n'
    )
    new_decl = (
        old_decl + '    constant Real smoothness(unit="1/h") = 200\n'
        '      "tanh smoothness coefficient (1/h): transition window ~ 4/smoothness hours";\n'
    )
    assert src.count(old_decl) == 1
    src = src.replace(old_decl, new_decl, 1)
    n["trig"] = 1

    # 3. DD-phase windows ---------------------------------------------------
    n["tdd"] = src.count("if time < t_DD_end then")
    src = src.replace("if time < t_DD_end then", "if time < t_DD_end*" + S3 + " then")

    # 4. Pulse --------------------------------------------------------------
    old_y1 = (
        "    y1 = offset + (if time < startTime then 0 else if nperiod == 0 then 0 "
        "else if nperiod > 0 and floor((time - startTime)/period) > nperiod then 0 "
        "else if mod(time - startTime, period) <= T_width then amplitude else 0);"
    )
    new_y1 = (
        "    // 秒制时间基准：time 为秒，startTime / period / T_width 仍为小时（外部接口），\n"
        "    // 故逐项 ×Seconds_per_hour；商与余数的量纲均为 1，与 cfedr asiPP/main 同式。\n"
        "    y1 = offset + (if time < startTime*"
        + S3
        + " then 0 else if nperiod == 0 then 0 "
        "else if nperiod > 0 and floor((time - startTime*"
        + S3
        + ")/(period*"
        + S3
        + ")) > nperiod then 0 "
        "else if mod(time - startTime*"
        + S3
        + ", period*"
        + S3
        + ") <= T_width*"
        + S3
        + " then amplitude else 0);"
    )
    assert src.count(old_y1) == 1, "Pulse y1 equation not found verbatim"
    src = src.replace(old_y1, new_y1, 1)
    n["pulse"] = 1

    # 5. derivative RHS -----------------------------------------------------
    src, nd = wrap_der_rhs(src, S3)
    n["der"] = nd
    return src, n


def main(argv: list[str]) -> int:
    mode = argv[0]
    if mode == "der-only":
        assert argv[1] == "--symbol", "der-only expects --symbol <name>"
        symbol, paths = argv[2], argv[3:]
        for p in paths:
            src = open(p, encoding="utf-8").read()
            out, nd = wrap_der_rhs(src, symbol)
            open(p, "w", encoding="utf-8").write(out)
            print(p, {"der": nd})
        return 0
    if mode == "3lc":
        for p in argv[1:]:
            src = open(p, encoding="utf-8").read()
            out, stats = migrate_3lc(src)
            open(p, "w", encoding="utf-8").write(out)
            print(p, stats)
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
