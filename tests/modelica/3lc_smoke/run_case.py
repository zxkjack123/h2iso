#!/usr/bin/env python3
"""3LC 秒制冒烟 runner（2026-12-24 时间基准迁移，PM #T-6871）

在**秒制**模型上跑一次 `Cycle_3LC`（B1 六组分或 B0 集总对照），产出一份 CSV，
并打印审计读数（I_end / cumIn / closure / cumcheck / min SDS）。

为什么需要它：`tests/modelica/3lc_smoke/` 原本只有 `analyze_closure_v2.py`，
没有生成 `.mos` 的入口。本脚本把「写 mos → 调 omc → 读 CSV」收敛成一条命令，
避免每次手抄 stopTime / 区间数 / 覆盖文件。

时间基准约定
    · 模型是**秒制**：`.mos` 里 stopTime / numberOfIntervals 一律给秒。
    · `--hours` 是**物理小时数**，脚本内部 ×3600 换成秒。
    · `--intervals` 是**区间段数**，量纲为 1，**不换算**：stopTime 已 ×3600，同样的段数
      自动给出同样的物理输出步长（5000 段 + 18e6 s = 每 3600 s = 1 h 一个点）。
      迁移前「5000 h / 5000 段」，迁移后仍是「18e6 s / 5000 段」。
    · `--raw-seconds` 让 `--hours` 按秒原样传入（用于直接给秒的场合）。
    · 覆盖文件里的小时量（t_LOCA、t_DD_end、i_iss.nbi_T_flow 等）**不做换算**，
      参数接口仍以小时计，这是有意的外部接口约定。

用法
    python3 run_case.py --model b1 --hours 100 --intervals 2000 --tol 1e-6 --nbi 4.85 --outdir /tmp/x
    python3 run_case.py --model b0 --hours 5000 --intervals 5000 --nbi 0 --i-init 5709.52 --outdir /tmp/y
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path

OMC_DEFAULT = "/home/gw/opt/om-1.27.0/usr/bin/omc"
HERE = Path(__file__).resolve().parent
SRC_DEFAULT = HERE.parent / "scalar_1d_mapping"

MODELS = {
    "b1": ("CFEDR_2870_3lc_ssp.mo", "CFEDR_3LC.Cycle_3LC"),
    "b0": ("CFEDR_2870_3lc_ssp_B0.mo", "CFEDR_3LC_B0.Cycle_3LC"),
}

VARIABLE_FILTER = (
    r"time|sds\.inventory|i_iss\.from_TEP|i_iss\.to_SDS|i_iss\.to_WDS|i_iss\.to_VDS|"
    r"i_iss\.to_Secondary|i_iss\.inventory|i_iss\.inflow|i_iss\.outflow|"
    r"i_iss\.cumIn_ISS|i_iss\.cumOut_ISS|i_iss\.closure_ISS|i_iss\.cumcheck_ISS|"
    r"i_iss\.defect_ISS|i_iss\.decay_rate|o_iss\.to_SDS|o_iss\.to_VDS|o_iss\.to_Secondary|"
    r"o_iss\.inventory"
)


def build_mos(
    topfile: Path,
    model: str,
    stop_s: float,
    nint: int,
    tol: float,
    override: Path | None,
    prefix: str,
) -> str:
    ovr = "" if override is None else f', simflags = "-overrideFile {override}"'
    return (
        f'loadFile("{SRC_DEFAULT / "Generic_ISS.mo"}");\n'
        f'loadFile("{SRC_DEFAULT / "Generic_ISS_Adapters.mo"}");\n'
        f'loadFile("{topfile}");\n'
        "simulate(\n"
        f"  {model},\n"
        "  startTime = 0,\n"
        f"  stopTime = {stop_s:g},\n"
        f"  numberOfIntervals = {nint},\n"
        f"  tolerance = {tol:g},\n"
        '  method = "dassl",\n'
        '  outputFormat = "csv"' + ovr + ",\n"
        f'  fileNamePrefix = "{prefix}",\n'
        f'  variableFilter = "{VARIABLE_FILTER}"\n'
        ");\n"
        "getErrorString();\n"
    )


def read_res(csv_path: Path) -> tuple[dict[str, int], list[list[str]]]:
    with open(csv_path, newline="") as fh:
        rd = csv.reader(fh)
        names = next(rd)  # 首列即 "time"，单位行没有
        next(rd)
        rows = [r for r in rd if r and r[0].strip()]
    return {n: i for i, n in enumerate(names)}, rows


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--model", choices=sorted(MODELS), required=True)
    ap.add_argument("--hours", type=float, default=100.0, help="物理时长 [h]")
    ap.add_argument(
        "--intervals", type=int, default=2000, help="区间段数（量纲 1，不随秒制换算）"
    )
    ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument(
        "--nbi",
        type=float,
        default=4.85,
        help="i_iss.nbi_T_flow [g-T/h]（小时接口，不换算）",
    )
    ap.add_argument("--i-init", type=float, default=6100.0, help="I_init_SDS [g]")
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--prefix", default=None)
    ap.add_argument("--src", type=Path, default=SRC_DEFAULT)
    ap.add_argument("--omc", default=OMC_DEFAULT)
    ap.add_argument(
        "--raw-seconds",
        action="store_true",
        help="stopTime/numberOfIntervals 直接按秒传入，不再 ×3600",
    )
    args = ap.parse_args(argv)

    topfile = args.src / MODELS[args.model][0]
    model = MODELS[args.model][1]
    if not topfile.exists():
        print(f"[ERROR] missing model file: {topfile}", file=sys.stderr)
        return 2

    args.outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix or f"{args.model}_{int(args.hours)}h_nbi{args.nbi:g}"

    # 覆盖文件：以 override_cycle_b0b1.txt（135 行，含 I_init_SDS 与 nbi 两行）为底，
    # 只改这两行，避免手写 133 行塔参数。
    base = (
        (args.src / "override_cycle_b0b1.txt").read_text(encoding="utf-8").splitlines()
    )
    lines = []
    for ln in base:
        if ln.startswith("I_init_SDS="):
            lines.append(f"I_init_SDS={args.i_init:g}")
        elif ln.startswith("i_iss.nbi_T_flow="):
            lines.append(f"i_iss.nbi_T_flow={args.nbi:g}")
        else:
            lines.append(ln)
    override = args.outdir / f"{prefix}_override.txt"
    override.write_text("\n".join(lines) + "\n", encoding="utf-8")

    stop_s = args.hours if args.raw_seconds else args.hours * 3600.0
    nint = args.intervals

    mos = args.outdir / f"{prefix}.mos"
    mos.write_text(
        build_mos(topfile, model, stop_s, nint, args.tol, override.resolve(), prefix),
        encoding="utf-8",
    )

    res = subprocess.run(
        [args.omc, mos.name],
        cwd=args.outdir,
        capture_output=True,
        text=True,
        timeout=3000,
    )
    if res.returncode != 0:
        print(f"[ERROR] omc rc={res.returncode}", file=sys.stderr)
        print(res.stdout[-4000:], res.stderr[-2000:], file=sys.stderr)
        return 1
    if "The simulation finished successfully" not in res.stdout:
        print("[ERROR] simulation did not report success", file=sys.stderr)
        print(res.stdout[-4000:], file=sys.stderr)
        return 1

    csv_path = args.outdir / f"{prefix}_res.csv"
    if not csv_path.exists():
        print(f"[ERROR] no CSV at {csv_path}", file=sys.stderr)
        return 1

    idx, rows = read_res(csv_path)
    last = rows[-1]

    def val(col: str) -> float:
        return float(last[idx[col]]) if col in idx else float("nan")

    def extreme(col: str, mode: str) -> float:
        if col not in idx:
            return float("nan")
        vs = [float(r[idx[col]]) for r in rows]
        return {"min": min, "max": max}.get(mode, max)(vs)

    t_end_h = float(last[0]) / 3600.0
    print(
        f"[{prefix}] rows={len(rows)} t_end={t_end_h:.6f} h (={float(last[0]):.6g} s)"
    )
    print(f"  stopTime={stop_s:g} s  numberOfIntervals={nint}  tolerance={args.tol:g}")
    print(f"  nbi_T_flow={args.nbi:g} g/h  I_init_SDS={args.i_init:g} g")
    print(
        f"  I_end  = i_iss.inventory        {val('i_iss.inventory'): .12e} g   <- 台账 I_end 口径"
    )
    print(f"  cumIn  = i_iss.cumIn_ISS        {val('i_iss.cumIn_ISS'): .12e} g")
    print(f"  cumOut = i_iss.cumOut_ISS       {val('i_iss.cumOut_ISS'): .12e} g")
    print(f"  closure= i_iss.closure_ISS      {val('i_iss.closure_ISS'): .3e} g")
    print(
        f"  max|cumcheck|                   {max(abs(float(r[idx['i_iss.cumcheck_ISS']])) for r in rows) if 'i_iss.cumcheck_ISS' in idx else float('nan'): .3e} g"
    )
    print(f"  SDS 库存末端 = sds.inventory    {val('sds.inventory'): .12e} g")
    print(
        f"  min SDS = sds.inventory  min    {extreme('sds.inventory', 'min'): .6e} g  (I_m 判据: ≥0 可行)"
    )
    print(f"  CSV: {csv_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
