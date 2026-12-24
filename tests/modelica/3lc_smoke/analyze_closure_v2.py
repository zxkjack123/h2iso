#!/usr/bin/env python3
"""3LC 质量闭合核对 v2（2026-12-24 闭合整改，PM #T-6871）

与 v1 的**根本区别**：主判据不再由 CSV 后处理算出，而是读模型自己积分的状态量。

  模型级闭合（对外唯一口径，来自求解器积分状态）
      closure_ISS ≡ ∫(inflow − Σoutlets) dt − [I(t_end) − I(0)]
      —— 正值表示"进料/出口记账比库存多算"，与模型状态量同号：
         der(closure_ISS) = inflow − Σoutlets − der(inventory)
      ∫·dt 由模型状态 cumIn_ISS / cumOut_ISS 给出，不经采样。
      判据：|closure| ≤ 1e-8 g  且  |closure| / cumIn ≤ 1e-10。

  后处理梯形积分（**仅诊断量，不得作闭合指标**；沿用 v1 的符号，
  以便与 3lc-smoke-results-20261224.md 的旧 resid_g 逐位对照）
      resid_post = [I(t_end) − I(t_0)] − trapz(inflow − Σoutlets) = −closure 的梯形近似
      该量随输出网格与脉冲边沿变号，量级 ≈ ½·h·|Δf|（v1 报告已证），
      它度量的是"采样离散误差"，不是质量守恒误差。

量纲：closure / cumIn / cumOut / I_end 为 g（氚当量质量）；
      defect / inflow / to_* 为 g/h；rel 无量纲。

时间基准（2026-12-24 秒制迁移）：模型已改为秒制，CSV 的 `time` 列是**秒**。
  模型状态 closure / cumIn / cumOut 由求解器对秒时间积分得到，数值仍以 g 表示，
  与迁移前的小时制**逐值相同**（RHS 已按 /3600 缩放），故判据阈值不变。
  但本脚本的两处"时间"必须显式换算，否则读者会把秒当小时读：
    ① 输出的 t_end 列换算为小时（表头 t_end[h]）；
    ② 后处理梯形积分（**诊断量**）的 dt 换算为小时，使 resid_post 仍以 g 计、
       可直接与迁移前 3lc-smoke-results-20261224.md 的 resid_g 逐位对照。
用法：python3 analyze_closure_v2.py <case_res.csv> [more.csv ...]
"""

import csv
import sys

# ---- 档位阈值（与 3lc-closure-fix-20261224.md §1 一致，唯一口径）----
TOL_ABS_G = 1e-8  # 通过：|closure| ≤ 1e-8 g
TOL_REL = 1e-10  # 通过：|closure|/cumIn ≤ 1e-10
# cumcheck 是"审计链一致性"，不是守恒判据：cumIn/cumOut 本身是量级 ~1e5 g 的累积量，
# 求解器对它们的求积误差约 1e-13 相对（5000 h 实测 9e-8 g），故阈值随累计量标度取
# max(1e-8, 1e-10*cumIn)。它拦的是"漏一路出口"这类结构性错误（实测 0.945 g）。
TOL_CUM_ABS = 1e-8
TOL_CUM_REL = 1e-10

SECONDS_PER_HOUR = 3600.0  # 模型秒制；CSV time 列为秒

COLS = {
    "I": "i_iss.inventory",
    "inflow": "i_iss.inflow",
    "out": ["i_iss.to_SDS", "i_iss.to_WDS", "i_iss.to_VDS", "i_iss.to_Secondary"],
    "cumIn": "i_iss.cumIn_ISS",
    "cumOut": "i_iss.cumOut_ISS",
    "closure": "i_iss.closure_ISS",
    "defect": "i_iss.defect_ISS",
    "cumcheck": "i_iss.cumcheck_ISS",
    "proj": "i_iss.inv_proj5D_T",
}


def load(path):
    """读 CSV，按时间去重（保留最后一行，与 v1 口径一致）。"""
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            rows.append(r)
    seen = {}
    for r in rows:
        seen[float(r["time"])] = r
    return [seen[t] for t in sorted(seen)]


def f(row, key):
    v = row.get(key)
    return 0.0 if v in (None, "") else float(v)


def analyze(path):
    R = load(path)
    # 缺列的旧 CSV 必须显式拒绝，不得静默把 closure 当 0（fail-open 禁令）
    missing = [
        k
        for k in ("closure", "cumIn", "cumOut", "defect", "cumcheck")
        if COLS[k] not in R[0]
    ]
    if missing:
        return {
            "case": path.split("/")[-1].replace("_res.csv", ""),
            "legacy": True,
            "missing": missing,
            "n": len(R),
            "t_end": float(R[-1]["time"]) / SECONDS_PER_HOUR,
        }
    t0, t1 = (
        float(R[0]["time"]) / SECONDS_PER_HOUR,
        float(R[-1]["time"]) / SECONDS_PER_HOUR,
    )
    I0, I1 = f(R[0], COLS["I"]), f(R[-1], COLS["I"])
    cum_in = f(R[-1], COLS["cumIn"])
    cum_out = f(R[-1], COLS["cumOut"])
    closure = f(R[-1], COLS["closure"])

    # 后处理梯形（诊断）：逐区间 0.5*dt*(f_a+f_b)，dt<=0 跳过
    tr_in = tr_out = 0.0
    trap_max = 0.0
    for a, b in zip(R[:-1], R[1:]):
        dt = (float(b["time"]) - float(a["time"])) / SECONDS_PER_HOUR
        if dt <= 0:
            continue
        d_in = 0.5 * dt * (f(a, COLS["inflow"]) + f(b, COLS["inflow"]))
        d_out = sum(0.5 * dt * (f(a, c) + f(b, c)) for c in COLS["out"])
        tr_in += d_in
        tr_out += d_out
        trap_max = max(trap_max, abs(d_in - d_out))

    resid_post = (I1 - I0) - (tr_in - tr_out)
    rel = abs(closure) / cum_in if cum_in else float("inf")
    max_defect = max(abs(f(r, COLS["defect"])) for r in R)
    max_cumcheck = max(abs(f(r, COLS["cumcheck"])) for r in R)

    proj_err = 0.0
    has_proj = COLS["proj"] in R[0]
    if has_proj:
        proj_err = max(abs(f(r, COLS["proj"]) - f(r, COLS["I"])) for r in R)

    # 两条独立判据：closure 查瞬时式积分、cumcheck 查累积量一致性；都对上才算闭合
    cum_tol = max(TOL_CUM_ABS, TOL_CUM_REL * cum_in)
    passed = abs(closure) <= TOL_ABS_G and rel <= TOL_REL and max_cumcheck <= cum_tol
    return {
        "case": path.split("/")[-1].replace("_res.csv", ""),
        "t_end": t1,
        "t_span": t1 - t0,
        "n": len(R),
        "I_end": I1,
        "cum_in": cum_in,
        "cum_out": cum_out,
        "closure": closure,
        "rel": rel,
        "max_defect": max_defect,
        "max_cumcheck": max_cumcheck,
        "resid_post": resid_post,
        "trap_max": trap_max,
        "proj_err": proj_err,
        "has_proj": has_proj,
        "passed": passed,
    }


def main(paths):
    res = [analyze(p) for p in paths]
    hdr = (
        "case",
        "t_end[h]",
        "I_end[g]",
        "cumIn[g]",
        "cumOut[g]",
        "closure[g]",
        "rel",
        "max|defect|[g/h]",
        "max|cumchk|[g]",
        "postproc[g]",
        "trap_max[g]",
        "verdict",
    )
    print("| " + " | ".join(hdr) + " |")
    print("|" + "---|" * len(hdr))
    for r in res:
        if r.get("legacy"):
            print(
                "| {} | {:.4f} | 缺失 {} → 无模型级 closure，拒绝判定（仅旧口径 CSV） |".format(
                    r["case"], r["t_end"], ",".join(r["missing"])
                )
            )
            continue
        print(
            "| {} | {:.4f} | {:.9g} | {:.9g} | {:.9g} | {:.3e} | {:.2e} | {:.2e} | {:.2e} | {:.6e} | {:.3e} | {} |".format(
                r["case"],
                r["t_end"],
                r["I_end"],
                r["cum_in"],
                r["cum_out"],
                r["closure"],
                r["rel"],
                r["max_defect"],
                r["max_cumcheck"],
                r["resid_post"],
                r["trap_max"],
                "PASS" if r["passed"] else "FAIL",
            )
        )
    print()
    print(
        f"判据：|closure| ≤ {TOL_ABS_G:g} g 且 rel ≤ {TOL_REL:g} 且 max|cumcheck| ≤ max({TOL_CUM_ABS:g} g, {TOL_CUM_REL:g}·cumIn)"
    )
    print("      （closure / cumcheck 均为模型积分状态，非后处理采样）")
    print("postproc[g] = 后处理梯形积分残差，**仅诊断**，不得作闭合指标。")
    bad = [r["case"] for r in res if r.get("legacy") or not r["passed"]]
    print(
        "SUMMARY: {} case(s), {} failed{}".format(
            len(res), len(bad), (": " + ", ".join(bad)) if bad else ""
        )
    )
    return 0 if not bad else 1


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1:]))
