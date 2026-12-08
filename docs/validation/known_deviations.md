# 已知偏差台账（Known Deviations Ledger）

本台账登记**所有"有测试但结果不合格"的量**。它不是"豁免清单"，是**计数基准**：`skip` 计数 + `xfail` 计数 必须等于本表行数，对不上即判验收无效。

机检：

```bash
python3 scripts/check_known_deviations.py --check
```

（退出码 0 = 三向对账一致；1 = 对不上；2 = 输入错误）

## 0 为什么要这张表

h2iso 的历史问题是"绿而假"，有两种形态，**机理不同、修法不同**：

表 1 两种「绿而假」形态的机理与修法

| 形态 | 机理 | 修法 |
|---|---|---|
| **fail-open skip** | 条件读的是被测对象自己的收敛状态，失败时测试自动变绿 | **删除**。失败必须断言失败。2026-12-01 已清零 11 处（见 §3） |
| **非严格 xfail** | 已知偏差被写成"预期失败"，但 `strict=False` 让"意外通过"也不报警 | **改 `strict=True` + 登记本表**。偏差是**已知且有量级**的，不是没测 |

两者都不能靠"把计数改小"来变绿，所以本表第 1–2 节每行都带**偏差量**与**到期日**。

## 1 逐条登记的已知偏差

表 2 已知偏差登记（计数基准：行数 = skip 数 + xfail 数）

| # | 测试 | 被测量 | 基准值 | 实测值 | 偏差 | 期限 | 依据 |
|---|---|---|---|---|---|---|---|
| KD-01 | `tests/test_inventory/test_wang2022_inventory_benchmark.py::TestWang2022ISSIInventory::test_cd1_inventory_known_deviation` | ISS-I CD1 总氚存量 | 4.8647 mol | 1.1632 mol | **−76.1%** | 2027-03-31 | `docs/validation/inventory_benchmark_report.md:44` |
| KD-02 | `...::TestWang2022ISSOInventory::test_isso_cd1_inventory_standard_condition` | ISS-O CD1 总氚存量（标准工况） | 0.0014 mol | **6.5230 mol** | **约 4660 倍**（dev 465830%） | 2027-03-31 | 2026-12-01 `--runxfail` 实跑 ×3 |
| KD-03 | `...::TestWang2022ISSOInventory::test_isso_cd2_inventory_standard_condition` | ISS-O CD2 总氚存量（标准工况） | 1.2944 mol | **9.2730 mol** | **+616.4%** | 2027-03-31 | 本轮 `--runxfail` 实跑 |
| KD-04 | `tests/test_mesh/test_impurity_column.py::TestTopProductDilution::test_d5_strict_dilution_band_r_le_zf` | 塔顶稀释比 r = I/(D+I) | 判据 `r ≤ z_f`（= 0.5 %，无容差） | r = 0.5081300813 % | **超判据 1.63% 相对**（0.0081 个百分点） | 2027-03-31 | 已在原测试中声明为 "DEFINED-NOT-MET" |

**KD-04 的特殊性（必须单列，不许与前三条并列成"同类"）**：它是**判据本身**未满足（r 比 z_f 高 1.6%），不是模型对不上外部基准。结构上它无法满足：满足 `r ≤ z_f` 需要 D/F ≥ 1 − z_f = 0.995，而本工况 D/F = 0.979。业主 2026-10-31 已裁定放宽为 `r ≤ 2·z_f`，对应的 `test_d5_relaxed_dilution_band_r_le_1pct` **通过**。因此 KD-04 是**判据定义遗留问题**，处置是"改判据"或"改工况"，**不是"改模型"**。

**KD-02 的复现性**：同一命令三次实跑得到 6.5231 / 6.5232 / 6.5234 mol（dev 465837% / 465845% / 465858%），极差 0.0003 mol（0.005%）。差异来自 IPOPT 在 tol 附近的停止点不同，不是测量错误。**台账初稿曾写 6.6321 mol / 473624% / "超 4700 倍"，那是错的** —— 独立复核对照实跑发现不符，且该行原"依据"栏自述"本轮 `--runxfail` 实跑"，属于声称了一个没人实测过的数；已按实测更正。教训：台账里每个"实测值"必须能由它自己声明的命令重现，否则这一列就不是证据。

**实测命令**（可复现，2026-12-01）：

```bash
.venv/bin/python -m pytest tests/test_inventory/test_wang2022_inventory_benchmark.py \
  --runxfail -q -k "known_deviation or standard_condition"
# -> 3 failed, 10 deselected in 91.75s
```

**注意**：报告 `:78` 的 17.11 mol 是 **ISS-O 系统总滞留量**（标准工况，三塔之和），不是 CD1 单塔；`:90-91` 的 4.39 倍是系统总量 17.11→3.90 的**工况敏感性**。把系统总量当单塔值引用会把 KD-02 的偏差从 4700 倍误写成 12000 倍；本文档初稿即犯此错，已按实测更正。

**范围说明**

- 三条都是**与 Aspen Plus 的分歧**，不是与实验的分歧。Aspen 本身无实验误差界，因此这三条**不构成误差棒**，只构成"两个模型不一致"。
- KD-01 的 −76.1% 已在 `inventory_benchmark_report.md` 归因于**几何口径**（Table 5 的 0.05 m 直径下，提馏段 DT 理论容量上限约 1.68 mol，低于参考值 4.86 mol）。该归因**未经独立复核**，不得当作"原因已查明"引用。
- ISS-O 的 17.11 → 3.90 mol 是**不同运行工况的敏感性**（4.39 倍），不是同输入的不确定度，不得当误差棒使用。

## 2 处置规则

1. **到期未处置**：本表某行过 `期限` 仍无结论 → 该行的 `xfail` 必须改为硬失败。理由：一个无期限的"已知偏差"等于永久豁免。
2. **意外通过（XPASS）**：`strict=True` 下 XPASS 即失败。出现 XPASS = 偏差已消失或已漂移，**必须**删掉该 `xfail` 并更新本表，不许改回 `strict=False`。
3. **新增**：任何新登记的偏差须同时给出偏差量、基准值来源（`file:line` 或文献 DOI）、期限。给不出偏差量的，不许登记，按普通失败处理。
4. **不得**用本表之外的机制吸收失败（`try/except: pass`、`return` 早退、跳过断言、`--deselect` 进 `addopts`）。


## 3 fail-open skip 清零记录（2026-12-01，2026-12-08 补测变异）

表 3 fail-open skip 清零记录

| 文件 | 原 skip 数 | 收敛断言 | 处理方式 | 假阳性方向（求解器真失败时会红） | 假阴性方向（求解器恒报成功时会红） |
|---|---|---|---|---|---|
| `tests/test_mesh/test_column.py` | 8 | 14 条 / 14 个用例 | `assert result.convergence_info["success"]`，失败信息带 IPOPT `status` | ✅ 14/14（表 4 M2） | ⚠️ 2/14（表 4 MUT2b） |
| `tests/test_mesh/test_continuation.py` | 2 | 7 条 / 7 个用例 | 同上，对象是 `result.final` | ✅ 7/7（表 4 M2+MUT5；只用 M2 会先死在生产守卫） | ❌ 未测 |
| `tests/test_flowsheet/test_iss_i.py` | 1 | 2 条 / 2 个用例 | `assert result.converged`，失败信息带 `tear_residual` | ✅ 2/2（表 4 MUT4） | ❌ 未测 |
| **合计** | **11** | **23 条 / 23 个用例** | 全部改为硬断言，`grep -rn "pytest.skip(" tests/` 无命中 | ✅ 23/23 | ⚠️ 2/23 |

表 4 语义变异记录（2026-12-08，四个变异各自跑一次全量相关文件；2026-12-09 由跨家族复审纠正计数后重测）

| 编号 | 变异位置 | 变异语义 | 结果 | 杀死用例 |
|---|---|---|---|---|
| M2 | `mesh/column.py::_convergence_info` 恒返 `{"status": "MUTATED", "success": False}` | 让求解器"永不收敛" | **KILLED** | 22 例（`test_column` 14 + `test_continuation` 8）；其中 14 例红在断言，8 例红在生产守卫 `continuation.py:80` |
| MUT2b | 同处改为 `"success": True` | 让求解器"永远收敛" | **KILLED** | 2 例（`test_failure_status_is_reported_not_swallowed`、`test_missing_status_is_not_a_pass`） |
| MUT4 | `flowsheet/solver.py:159` 的 `converged = True` 改为 `False` | 让撕裂残差判据永不满足 | **KILLED** | 2 例（`TestIssISmallSolve::test_converges`、`::test_splitter_mass_conservation`） |
| MUT5 | `mesh/continuation.py` 的 4 处 `raise RuntimeError` 变成空操作，叠加 M2 | 让失败结果穿过守卫到达断言 | **KILLED** | 7 例，全部红在断言（`test_continuation.py:64/:74/:88/:99/:117/:137/:165`），1 例通过 |
| MUT3（作废） | 在收敛分支之后追加 `converged = False` | 不可达代码 | **不是变异** | 无；直接观测得 `converged = True`，7 次迭代，残差 `7.59e-05` |

**为什么需要四个变异而不是一个。** 单个"强制失败"的变异只能证明断言在**假阳性方向**（求解器失败时测试会红）有效；它证明不了**假阴性方向**（求解器永远报成功时测试会不会红）。

假阴性方向由 MUT2b 回答，而它的答案不好看：把 `success` 钉成常量 `True`，23 条收敛断言里只有 **2 条**还红，其余 21 条全部照绿——因为它们的形态是"断言成功为真"，一个恒真的标志让它们变成同义反复。这正是 `TestConvergenceInfo` 存在的理由（任务有效性规则 ②：预言不得由被测实现自己算出；一个只能为真的标志不是预言），也说明**假阴性方向目前只覆盖了 2/23**，其余 21 条要在这一步真正站住，需要给它们配上"能报成功也能报失败"的预言，而不是只断言 `success` 为真。

假阳性方向也不是一个变异就能盖住。M2 之下 `test_continuation.py` 的 8 个用例确实变红，但红在**生产守卫**（`continuation.py:80` 抛 `RuntimeError: Base column solve failed: MUTATED`），测试自身那 7 条断言根本没执行。按测试有效性规则 ②（RED 必须红在断言上），这 8 例在 M2 下**不能算证伪**；补 MUT5（把 `continuation.py` 的 4 处 `raise RuntimeError` 变成空操作）后，7 条断言全部开火。所以表 3 的 23/23 是 M2、M2+MUT5、MUT4 三个变异合起来的结论，不是 M2 一个的。

**第 11 处（`test_iss_i.py`）在 M2 下仍然通过，原因不是断言写错，而是它走另一条路径。** 两个原因叠加：① flowsheet 的 `converged` 由 `SequentialModularSolver` 自己在撕裂残差上判（`src/h2iso/flowsheet/solver.py:129`、`:143`、`:159`），不经过 `_convergence_info`；② ISS-I 三个塔的物性都配成 `peng-robinson`，走 `ColumnPR.solve`，该路径在方法内联判定 `success`，同样绕开 `_convergence_info`。补上针对 `:159` 的 MUT4 后，`test_splitter_mass_conservation` 与 `test_converges` 同时转红，两处断言的有效性才成立。这是**变异选错覆盖面**，不是变异幸存。

**注意**：清零当时这 11 处**一次都没触发过**（三个文件全绿通过）。所以清零的收益不是"修好了 11 个失败"，而是"以后求解器真的不收敛时，测试不会再假装没跑"。这一点只能由表 4 的变异证明，不能由"跑绿了"证明。

**计数口径的来龙去脉（2026-12-09 补记）**：本表第一稿写 M2 杀 19 例、合计"20/20 经变异证伪"，两处都是错的——19 是加入 `TestConvergenceInfo`（3 个用例）之前的中途态，真实最小 M2 是 22；"20/20"把"变红"当成了"证伪"，而其中 8 例是死在守卫上。错误由跨家族复审（GLM-5.3）指出并按上面口径重测。留在这里是因为它示范了本表最容易被误用的地方：**"测试变红了"与"测试的断言开火了"是两件事**，前者包含生产代码的守卫、异常与收集错误。


## 4 与测试大纲的关系

本表对应 `/home/gw/opt/h2iso/deliverables/test-plan/h2iso软件测试大纲-2026-11-27.md`：

- §4.4 (c) 库存偏差红项 ← KD-01/02/03；
- §9.0 三色台账"库存"行 = 🔴，理由即本表 §1 的"只有模型间分歧、无实验误差界"；
- §10.2 TC-U-05 / TC-I-04 的判据不依赖本表任何行（它们判的是内部一致性，不是对标精度）。

**未纳入本表的偏差**（因为连"偏差多少"都还没有，属于未测量而非已知偏差）：`SF_top` 冻结常数在偏离基准工况时的误差、`enthalpy.json` 的拟合残差、`purge.py` 单级假设的倍率。这三项在测试大纲 §13 的"未判定项"里等测量，**不许**以 `xfail` 形式进本表。

## 5 小结

本台账的作用是把"测试全绿"从一个形容词变成一个可被推翻的算术命题。三向对账（`skip` 数 + `xfail` 数 = 台账行数）由 `scripts/check_known_deviations.py` 机检，四条登记项各自带偏差量、基准值来源与到期日。

需要读者注意的三件事：

1. 四条偏差里三条是**两个模型之间的分歧**（h2iso vs Aspen Plus），不是与实验的分歧。Aspen 无实验误差界，因此这三条不构成误差棒，只说明"两个模型给出了不同答案"；哪个更接近真实值，本仓目前没有数据可以判定。
2. KD-04 与其余三条不同类：它是判据自身在给定工况下结构上无法满足，处置方向是改判据或改工况，不是改模型。
3. 清零的 11 处 fail-open skip 在清零当时**一次都没有触发过**。清零的收益不在于修好了 11 个失败，而在于今后求解器真的不收敛时，测试不会再把它记成"没跑"。这一点的证据只能是变异（改坏实现看测试是否变红），不能是"跑绿了"。
