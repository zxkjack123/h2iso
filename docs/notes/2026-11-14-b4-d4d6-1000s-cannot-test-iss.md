---
note_id: "2026-11-14-b4-d4d6-1000s-cannot-test-iss"
date: "2026-11-14"
author_agent: "lead"
pr_ref: "9"
change_scope:
  - "docs/notes/2026-11-14-b4-d4d6-1000s-cannot-test-iss.md"
---

# B.4 / D4-D6：1000 s 窗口在这套装置上测不到 h2iso 参数

**裁定：D4 / D6 不计为满足。** 不是因为管线不通——管线这次**通了**，而且比上一轮干净得多。
是因为 **1000 s 这个验收窗口本身不成立**：在该窗口内，被替换的 ISS 子系统**连一滴流都没有**。

本条**取代** `2026-11-06-b4-tricys-1000s-partial.md` 的「PARTIALLY MET」口径：
那份记录把问题归因为「交付件不可用」，方向对了一半；真正的障碍在**装置的时间尺度**。

## 1. 这次做了什么（与上一轮的区别）

上一轮（2026-11-06）用 `injection_type: file` + tricys 自带基线 override 跑 1000 s，
h2iso 一次都没执行。这轮改成 **`injection_type: handler` + `solve_mode: live`**，
让 tricys 在仿真前置阶段真正调用 h2iso。

载体：`feature/h2iso-tricys-integration`（`04d75fd`）**不能**用——该分支 `10_cosim_parameter_injection`
与 `v2_examples/` 全部不存在（实测 0 个文件）；而 `v2.0` 上有 13 个。两分支已 `53/19` 分叉、
内容互斥。故载体改用 **`v2.0` @ `b7ad88e`**，用 `git archive` 解出干净树，全程未写 tricys 工作树。

## 2. 形式门：通了（这部分是真的）

| 检查项 | 实测 |
|---|---|
| handler 被引擎调用 | `ParamInjectSimulationEngine: Executing unified task-level solver handler: run_h2iso_wang2022.py` |
| h2iso 真的执行 | `Executing live h2iso calculation...`；ISS-O `converged=True, iterations=5, residual=4.50e-03`；ISS-I `converged=True, iterations=5, residual=7.47e-03` |
| 未走静默回退 | `h2iso package is not installed` **0** 次；`Using baseline override_cycle.txt from package assets.` **0** 次 |
| override 新鲜 | 跑前基线 sha `301e2b68…` → 跑后 `8a1cada5…`；与独立 handler 预热跑**逐字节相同**；注入 OMC 的那份同为 `8a1cada5…` |
| 变量层级对齐 | `override variable name not found` = **0**；反向正证据 = 41 条 `overriding <var> with a small value or zero`，变量名如 `i_iss.core.CD1.m_bottom_ref[1]` |
| 真跑满 1000 s | OMC 回执 `stopTime=1000.0000000800001`、`numberOfIntervals=138`；CSV 140 点，0 → 1007.246 s；**0/700 非有限值**；exit 0 |

**结论**：`h2iso 生成的 override 被 tricys 的 L3 模型加载并跑满 1000 s` —— 这句话成立。
上一轮卡住的三条（`cd2_init.mos` 不可执行、`Demo.CD2` 不存在、75 级变量族 1277 条 not-found）
**在 handler 通道下全部消失**，因为 handler 走的是 `CDn.T_top/.tau/.m_top_ref[6]` 族，
而 `Generic_ISS.Column_0D_6` 声明的正是这一族（`T_top/T_bottom/tau/N_stages/R/m_top_ref[6]/m_bottom_ref[6]`）。
1277 条 not-found 由此可解释为**用错导出器**，与 h2iso 本身无关。

## 3. 决定性发现：1000 s 内 ISS 进料恒为精确 0

进料探针实测（1000 s 全程，t=0 / 420 s / 1007 s 三点一致）：

```
i_iss.from_TEP_FCU[1] = 0    tep_fcu.outflow[1] = 0    cps.to_ISS_O[1] = 0
tes.to_O_ISS[1] = 0          wds.outflow[1] = 0       o_iss.from_*[1] = 0
```

不是"很小"，是**精确的 0**。根因在 `example_model.mo` 的 `Pump_System`：

```modelica
parameter Real threshold = 640 "铺底量";
if I_total > threshold then
  outflow[i] = (1 - threshold/I_total)*I[i]/T;
else
  outflow[i] = 0;      // 铺底未完成 → 硬零
end if;
```

进料约 530 g/h，铺底 640 g 需 **~1.2 h ≈ 4300 s**；1000 s 只积累到约 147 g，**开不了闸**。
把窗口拉到 **20000 s**（`stopTime = 5.5555555556` 小时）后，`i_iss.from_TEP_FCU[1]` 升到
**155.197 g/h**、`i_iss.to_SDS[1]` 同步出现 —— 证实这是**定性不同**的两个实验。

## 4. 所以 τ 退化在 1000 s 下完全看不出来

τ（塔特征停留时间）此前有两处独立退化：tricys 侧 `run_h2iso_wang2022.py:74` 硬编码
`inventory.total_grams = 0.0`（7 座塔全部退回模型默认 1.0 h）；h2iso 侧生成器不认 ISS-O
放在列顶层的 `inventory`（本仓已在 `522d29c` 修复）。

在 scratch 副本里补上库存后做 A/B：

| 窗口 | τ | `i_iss.core.CD1.I[1]` @末点 | CSV sha256（前 16） |
|---|---|---|---|
| 1000 s | 1.0 h（原始） | 0 | `ceb02b334396ca55` |
| 1000 s | 物理值 | 0 | `ceb02b334396ca55` ← **逐字节相同** |
| 20000 s | 1.0 h（原始） | 0.0415152 | `13f4537651da3681` |
| 20000 s | 物理值 | 0.0010791 | `0e5805470e7ff0c4` |

- **1000 s：两次结果逐字节相同。** 即在该窗口下，h2iso 参数换成什么值都对结果**零影响**。
  这一轮无论跑多少遍、跑得多"成功"，都**不能**作为参数正确性的证据。
- **20000 s：相差 38.5×**，而 `τ_orig/τ_new = 1.0/0.025993 = 38.47` ⇒ 有流之后 τ 严格线性作用。
- 但 `i_iss.to_SDS[1]` 两次几乎相同（155.1973 vs 155.1974）⇒ **τ 只影响滞留量，不影响稳态通过量**。
  故"物理门"的观测面必须含塔库存（`core.CDn.I[*]`），只看 `to_SDS` 永远看不出来。

## 5. τ 数值仍不可信（第二层问题）

补库存后实测 inventory：ISS-O `{CD1: 0.0328, CD2: 48.96, CD3: 8.326}`、
ISS-I `{CD1: 8.382, CD2: 8.842, CD3: 135.3, CD4: 0.0428}`。
与 h2iso 归档夹具差异很大（夹具 ISS-O CD1 = 38.92 g，live = 0.0328 g，**差 1186×**）。
最可能的原因：live 路径的塔几何取自 flowsheet 配置，缺项时 `evaluate_flowsheet_inventory`
退回默认 `InventoryGeometry(D=0.05 m, HETP=0.05 m)`，与产出夹具时的口径不一致。
**在几何口径对齐之前，τ 的具体数值不应被引用。**

## 6. 门禁与改动

- 全量回归：**794 passed, 1 skipped, 4 xfailed**, exit 0, **967.46 s**（`pytest tests/`）。
- `tests/test_codegen/` 74 passed；`tests/e2e/test_modelica_cycle_integration.py` 1 passed。
- 本仓改动：`522d29c`（ISS-O inventory 解析，含 3 个判别性测试与前一轮的说明 note）。
- **未改 tricys 仓**（跨项目，只读 git）。scratch 补丁只存在于 `runs/`（gitignored），
  未提交、未推送。

## 7. 建议的后续

1. **重新定义 D4/D6 的验收窗口**：`≥ 20000 s`（跨过 640 g 铺底），并显式写出
   `stopTime` 单位为**小时**。1000 s 这个数字是早期 smoke test 的时长，不是能检验 ISS 的时长。
2. **补 tricys 侧 `run_h2iso_wang2022.py:74`**（一行，属他仓，需手交）：用
   `h2iso.inventory.evaluate_flowsheet_inventory` 逐塔算库存后填回。
3. **对齐塔几何口径**：让 live 的 inventory 与归档夹具能对得上，否则 τ 数值不可引用。
4. 观测面加入 `core.CDn.I[*]`（塔库存），否则改对参数也看不出差别。
5. PR #9 **保持 Draft**：D4/D6 未满足，且按上面第 1 条，验收口径本身需要先重定。

## 8. 未核实 / 存疑

- **[unverified]** 引擎 `capture_output=True` 且成功时只记 `proc.stdout`（实测空串），
  导致主日志看不到 handler 输出；本记录用「单独跑 handler」补证，但**没有**做对照实验证明引擎真的吞了。
- **[unverified]** 41 条 `small value or zero` 只覆盖 41/131 个变量，不能据此断言全部覆写成功；
  `not-found = 0` 才是全覆盖证据。
- **[unverified]** `o_iss.core.CD2.I[1]` 在 20000 s 时仍为 0（O-ISS 需要 CPS/TES/WDS 三路进料），
  未定位是同一铺底原因还是另有接线问题。
- **[unverified]** 20000 s 实验只验证了 `i_iss`；`o_iss` 侧尚未确认有流。
- **[unverified]** 塔库存 `I[1]` 是 6 组分里的第 1 组分，`I[1]∝τ` 关系成立但不代表总库存；
  本记录只把它当**相对判据**用。
