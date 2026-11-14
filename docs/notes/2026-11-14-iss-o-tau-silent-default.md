---
note_id: "2026-11-14-iss-o-tau-silent-default"
date: "2026-11-14"
author_agent: "lead"
pr_ref: "9"
change_scope:
  - "docs/notes/2026-11-14-iss-o-tau-silent-default.md"
  - "src/h2iso/codegen/modelica_0d.py"
  - "tests/test_codegen/test_modelica_0d.py"
---

# ISS-O `tau` 静默退回模型默认值：缺陷与修复

**结论：已修复（本仓）。** 另有一处同源的跨仓缺陷（tricys 示例脚本硬编码库存），
**未修复**，本文如实登记并移交 `#5059`。

## 1. 缺陷是什么

`Generic_ISS.Column_0D_6` 把塔的**特征停留时间**声明为可注入参数：

```modelica
parameter Real tau = 1.0 "塔特征停留时间 (h) = M_total / m_feed" annotation(Evaluate=false);
```

`generate_column_override_lines` 计算它的方式是 `tau = total_grams / (Σm_top + Σm_bottom)`，
当库存数据缺失时退回 `1.0`。问题出在**库存数据的读取位置**：

| 结果文件 | `inventory` 实际位置 | 修复前解析结果 |
|---|---|---|
| `wang2022_issi_results.json` | `columns.CDn.actual_results.inventory` | 正确 → `tau` = 0.0488 / 0.0447 / 0.4022 / 0.000706 |
| `wang2022_isso_results.json` | `columns.CDn.inventory`（在 `actual_results` **旁边**） | **解析不到 → 全部退 1.0** |

生成器用的是 `actual = col_data.get("actual_results", col_data)`，随后只查
`actual["inventory"]`；ISS-O 的 `actual_results` 里没有这个键，于是三座塔的
`tau` **静默变成模型默认值 1.0 h**。ISS-O 的库存数据本来就在（CD1 38.92 g /
CD2 55.93 g / CD3 8.36 g），只是没去那儿找。

**为什么此前没被发现**：唯一的守门测试是

```python
if "tau" in key:
    assert val_float > 0      # 1.0 当然通过
```

只查「存在且为正」。`1.0` 是个合法正数，于是缺陷从测试网眼漏了过去——
这是**门太弱**，不是运气不好。

## 2. 修复（单行 + 判别性测试）

```python
# src/h2iso/codegen/modelica_0d.py
inv = actual.get("inventory") or col_data.get("inventory") or {}
```

测试（`tests/test_codegen/test_modelica_0d.py`，`TestOverrideGeneration`）：

| 测试 | 作用 | 判别力 |
|---|---|---|
| `test_isso_tau_derived_from_column_level_inventory[CD1/2/3]` | 用**独立算出**的期望值锁定 ISS-O 的 `tau` | 修复前必红：实测 `1.0` vs 期望 `0.0434 / 0.1647 / 0.9218` |
| `test_issi_tau_values_unchanged[CD1..CD4]` | ISS-I 路径回归锁 | 阻止修复顺手改坏已正确的分支 |
| `test_tau_falls_back_to_one_only_without_inventory` | 控制例：无库存时才允许退 1.0 | 防止「把算错的改对」变成「没数据也想当然」 |

期望值由夹具独立推导（`total_grams / (Σm_top + Σm_bottom)`，单位 g/(g/h) = h），
**不是从被测函数抄回来的**。

## 3. 证据

| 门禁 | 结果 |
|---|---|
| RED（修复前跑新测试） | **3 failed, 16 passed** —— 三条 ISS-O 全红，控制例与 ISS-I 回归锁通过 |
| GREEN（修复后） | `tests/test_codegen/test_modelica_0d.py` **19 passed** |
| 包级回归 | `tests/test_codegen/` **74 passed** |
| e2e（生成物已变，必验） | `tests/e2e/test_modelica_cycle_integration.py` **1 passed** |
| ruff | `check` 与 `format --check` 均 exit 0（2 文件） |
| 改动面 | 恰为 2 个声明文件（`+77 −2`）；工作树仅未跟踪 `EVIDENCE-A/` |

**生成物影响（精确范围）**：`override_isso.txt` 与 `override_cycle.txt` 中
ISS-O 三行的 `tau` 由 `1.000000` 变为物理值：

```
o_iss.core.CD1.tau=1.000000 → 0.043448
o_iss.core.CD2.tau=1.000000 → 0.164657
o_iss.core.CD3.tau=1.000000 → 0.921809
```

其余行（`T_top` / `T_bottom` / `m_top_ref[*]` / `m_bottom_ref[*]`、ISS-I 四座塔的全部
参数）逐字节不变，总行数仍 131。**没有任何已报告的分离因子、流量、温度或库存数值改变**。

## 4. 未修复：跨仓的同源缺陷（移交 `#5059`）

tricys 侧示例脚本
`tricys/example/example_data/v2_examples/10_cosim_parameter_injection/run_h2iso_wang2022.py`
（分支 `v2.0`）第 **74** 行把库存**硬编码**成零：

```python
"inventory": {"total_grams": 0.0},
```

后果：即便走 `injection_type: handler` + `solve_mode: live` 真实调用 h2iso，
`generate_column_override_lines` 仍会为**全部 7 座塔**退回 `tau = 1.0`。
也就是说，h2iso 本仓修好之后，**协同仿真那条链路上 7 座塔的 `tau` 依然不是物理值**。

**本仓不修改该文件**（属 tricys 项目，跨仓写操作需另行授权）。同一文件还有一处
静默回退值得注意：第 237 行在 h2iso 不可用时打印
`Using baseline override_cycle.txt from package assets.` 并直接采用仓库自带的基线
文件，使「handler 跑通」与「h2iso 根本没跑」在日志之外难以区分。

## 5. 对 D4/D6 的含义

形式门与物理门必须分开陈述：

- **形式门**（管线通）：h2iso 生成的参数文件能被 tricys 的 L3 模型加载并跑满 1000 s。
  修好本仓 `tau` 与修好 tricys 硬编码**都不是**形式门的前提。
- **物理门**（参数有物理意义）：`tau` 必须来自库存计算。本仓已修，**跨仓未修**，
  故在 tricys 侧未修之前，任何基于该示例的 1000 s 结果**不得**表述为
  「ISS 动态行为已被 h2iso 参数驱动」或物理验收。

## 6. 本次核验方式

`date '+%Y-%m-%d %H:%M:%S %Z'` → `2026-11-14 10:49:30 CST (Saturday)`。
夹具库存与馈流量由 `.venv/bin/python` 直接读出后独立计算（不是读被测函数的输出）；
tricys 侧行号来自 `git show v2.0:<path>` 的 `grep -n`，为**静态阅读**结论，
**未执行**任何 tricys 代码。
