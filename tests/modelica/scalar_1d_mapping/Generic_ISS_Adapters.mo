package Generic_ISS_Adapters
  "Multi-Component and 3LC Adapters for Generic_ISS Hydrogen Isotope Separation System"

  // ========================================================================
  // 1. 多组分 5D/6D 适配器外壳 (Multi-Component 5D/6D Adapter Shells)
  // 将 5 维原子质量流 [T, D, H, He, Imp] (g/h) 映射为 6 维分子流 [H2..T2]
  // 工程假设：He (组分4) 与 Imp (组分5) 假设在前级净化系统已脱除，ISS 内部仅追踪同位素，出口恒置0
  // ========================================================================

  model ISS_I_Adapter "ISS-I 多组分 5D/6D 双向适配器 (兼容 example_model.I_ISS 接口)"
    // 5 维外部接口
    Modelica.Blocks.Interfaces.RealInput from_TEP_FCU[5] "来自 TEP_FCU 进料 [T,D,H,He,Imp] (g/h)"
      annotation(Placement(transformation(extent={{-120,30},{-100,50}})));
    Modelica.Blocks.Interfaces.RealInput from_NBI[5] "来自 NBI 进料 [T,D,H,He,Imp] (g/h)"
      annotation(Placement(transformation(extent={{-120,-50},{-100,-30}})));

    Modelica.Blocks.Interfaces.RealOutput to_SDS[5] "输出到 SDS 系统 (高纯燃料产物) (g/h)"
      annotation(Placement(transformation(extent={{100,30},{120,50}})));
    Modelica.Blocks.Interfaces.RealOutput to_WDS[5] "输出到 WDS 系统 (CD4 塔顶含氢废气) (g/h)"
      annotation(Placement(transformation(extent={{100,-50},{120,-30}})));

    // 细分产物别名端口
    Modelica.Blocks.Interfaces.RealOutput to_SDS_T2[5] "高纯 T2 产物 -> SDS (g/h)";
    Modelica.Blocks.Interfaces.RealOutput to_SDS_D2[5] "高纯 D2 产物 -> SDS (g/h)";
    Modelica.Blocks.Interfaces.RealOutput to_WDS_waste[5] "含氢废气 -> WDS (g/h)";
    Modelica.Blocks.Interfaces.RealOutput total_inventory_5D[5] "全系统 5 组分总盘存 (g)";
    Modelica.Blocks.Interfaces.RealOutput inventory_T "ISS-I 动态总储氚滞留量 (g)"
      annotation(Placement(transformation(extent={{100,-10},{120,10}})));

    // 实例化 6 维物理核心
    Generic_ISS.ISS_I_Core core;

    // 摩尔质量单一来源（引用内核包内的同一条记录，杜绝与内核出现两套分子量）
    final parameter Real MW_T = Generic_ISS.MolarMassConstants.MW_T;
    final parameter Real MW_D = Generic_ISS.MolarMassConstants.MW_D;
    final parameter Real MW_H = Generic_ISS.MolarMassConstants.MW_H;
    final parameter Real MW[6] = Generic_ISS.MolarMassConstants.MW;

    Real n_tep_T, n_tep_D, n_tep_H, n_tep_tot;
    Real a_tep_T, a_tep_D, a_tep_H;
    Real n_nbi_T, n_nbi_D, n_nbi_H, n_nbi_tot;
    Real a_nbi_T, a_nbi_D, a_nbi_H;

  equation
    // 1. TEP 进料适配 (5D -> 6D 统计平衡分配)
    n_tep_T = from_TEP_FCU[1] / MW_T;
    n_tep_D = from_TEP_FCU[2] / MW_D;
    n_tep_H = from_TEP_FCU[3] / MW_H;
    n_tep_tot = n_tep_T + n_tep_D + n_tep_H;
    a_tep_T = if n_tep_tot > 1e-12 then n_tep_T / n_tep_tot else 0.0;
    a_tep_D = if n_tep_tot > 1e-12 then n_tep_D / n_tep_tot else 0.0;
    a_tep_H = if n_tep_tot > 1e-12 then n_tep_H / n_tep_tot else 0.0;

    core.feed_TEP[1] = 0.5 * n_tep_tot * (a_tep_H * a_tep_H) * MW[1];
    core.feed_TEP[2] = 0.5 * n_tep_tot * (2.0 * a_tep_H * a_tep_D) * MW[2];
    core.feed_TEP[3] = 0.5 * n_tep_tot * (2.0 * a_tep_H * a_tep_T) * MW[3];
    core.feed_TEP[4] = 0.5 * n_tep_tot * (a_tep_D * a_tep_D) * MW[4];
    core.feed_TEP[5] = 0.5 * n_tep_tot * (2.0 * a_tep_D * a_tep_T) * MW[5];
    core.feed_TEP[6] = 0.5 * n_tep_tot * (a_tep_T * a_tep_T) * MW[6];

    // 2. NBI 进料适配 (5D -> 6D)
    n_nbi_T = from_NBI[1] / MW_T;
    n_nbi_D = from_NBI[2] / MW_D;
    n_nbi_H = from_NBI[3] / MW_H;
    n_nbi_tot = n_nbi_T + n_nbi_D + n_nbi_H;
    a_nbi_T = if n_nbi_tot > 1e-12 then n_nbi_T / n_nbi_tot else 0.0;
    a_nbi_D = if n_nbi_tot > 1e-12 then n_nbi_D / n_nbi_tot else 0.0;
    a_nbi_H = if n_nbi_tot > 1e-12 then n_nbi_H / n_nbi_tot else 0.0;

    core.feed_NBI[1] = 0.5 * n_nbi_tot * (a_nbi_H * a_nbi_H) * MW[1];
    core.feed_NBI[2] = 0.5 * n_nbi_tot * (2.0 * a_nbi_H * a_nbi_D) * MW[2];
    core.feed_NBI[3] = 0.5 * n_nbi_tot * (2.0 * a_nbi_H * a_nbi_T) * MW[3];
    core.feed_NBI[4] = 0.5 * n_nbi_tot * (a_nbi_D * a_nbi_D) * MW[4];
    core.feed_NBI[5] = 0.5 * n_nbi_tot * (2.0 * a_nbi_D * a_nbi_T) * MW[5];
    core.feed_NBI[6] = 0.5 * n_nbi_tot * (a_nbi_T * a_nbi_T) * MW[6];

    // 3. 出料适配 (6D -> 5D 精确原子质量加权折算)
    to_SDS_T2[1] = core.prod_T2_SDS[3]*(MW_T/MW[3]) + core.prod_T2_SDS[5]*(MW_T/MW[5]) + core.prod_T2_SDS[6];
    to_SDS_T2[2] = core.prod_T2_SDS[2]*(MW_D/MW[2]) + core.prod_T2_SDS[4] + core.prod_T2_SDS[5]*(MW_D/MW[5]);
    to_SDS_T2[3] = core.prod_T2_SDS[1] + core.prod_T2_SDS[2]*(MW_H/MW[2]) + core.prod_T2_SDS[3]*(MW_H/MW[3]);
    to_SDS_T2[4] = 0.0;
    to_SDS_T2[5] = 0.0;

    to_SDS_D2[1] = core.prod_D2_SDS[3]*(MW_T/MW[3]) + core.prod_D2_SDS[5]*(MW_T/MW[5]) + core.prod_D2_SDS[6];
    to_SDS_D2[2] = core.prod_D2_SDS[2]*(MW_D/MW[2]) + core.prod_D2_SDS[4] + core.prod_D2_SDS[5]*(MW_D/MW[5]);
    to_SDS_D2[3] = core.prod_D2_SDS[1] + core.prod_D2_SDS[2]*(MW_H/MW[2]) + core.prod_D2_SDS[3]*(MW_H/MW[3]);
    to_SDS_D2[4] = 0.0;
    to_SDS_D2[5] = 0.0;

    to_WDS_waste[1] = core.waste_HD_WDS[3]*(MW_T/MW[3]) + core.waste_HD_WDS[5]*(MW_T/MW[5]) + core.waste_HD_WDS[6];
    to_WDS_waste[2] = core.waste_HD_WDS[2]*(MW_D/MW[2]) + core.waste_HD_WDS[4] + core.waste_HD_WDS[5]*(MW_D/MW[5]);
    to_WDS_waste[3] = core.waste_HD_WDS[1] + core.waste_HD_WDS[2]*(MW_H/MW[2]) + core.waste_HD_WDS[3]*(MW_H/MW[3]);
    to_WDS_waste[4] = 0.0;
    to_WDS_waste[5] = 0.0;

    // 对接标准回路端口: to_SDS (T2 + D2 产品总和), to_WDS (含氢排气)
    to_SDS = to_SDS_T2 + to_SDS_D2;
    to_WDS = to_WDS_waste;

    // 4. 盘存映射 (6D -> 5D)
    total_inventory_5D[1] = core.total_inventory[3]*(MW_T/MW[3]) + core.total_inventory[5]*(MW_T/MW[5]) + core.total_inventory[6];
    total_inventory_5D[2] = core.total_inventory[2]*(MW_D/MW[2]) + core.total_inventory[4] + core.total_inventory[5]*(MW_D/MW[5]);
    total_inventory_5D[3] = core.total_inventory[1] + core.total_inventory[2]*(MW_H/MW[2]) + core.total_inventory[3]*(MW_H/MW[3]);
    total_inventory_5D[4] = 0.0;
    total_inventory_5D[5] = 0.0;

    // 5. 动态总储氚滞留量
    inventory_T = total_inventory_5D[1];
  end ISS_I_Adapter;


  model ISS_O_Adapter "ISS-O 多组分 5D/6D 双向适配器 (兼容 example_model.O_ISS 接口)"
    // 5 维外部接口 (严格对应 example_model.O_ISS 端口命名)
    Modelica.Blocks.Interfaces.RealInput from_CPS[5] "来自 CPS 的输入 (g/h)"
      annotation(Placement(transformation(extent={{-120,40},{-100,60}})));
    Modelica.Blocks.Interfaces.RealInput from_WDS[5] "来自 WDS 的输入 (g/h)"
      annotation(Placement(transformation(extent={{-120,0},{-100,20}})));
    Modelica.Blocks.Interfaces.RealInput from_TES[5] "来自 TES 的输入 (g/h)"
      annotation(Placement(transformation(extent={{-120,-40},{-100,-20}})));

    Modelica.Blocks.Interfaces.RealOutput to_SDS[5] "输出到 SDS 系统 (高纯 T2 产物) (g/h)"
      annotation(Placement(transformation(extent={{100,-30},{120,-10}})));
    Modelica.Blocks.Interfaces.RealOutput top_CD1[5] "CD1 塔顶洁净废气排放 (g/h)"
      annotation(Placement(transformation(extent={{100,30},{120,50}})));
    Modelica.Blocks.Interfaces.RealOutput waste_HD[5] "洁净废气排空 (别名端口) (g/h)";
    Modelica.Blocks.Interfaces.RealOutput total_inventory_5D[5] "全系统 5 组分总盘存 (g)";
    Modelica.Blocks.Interfaces.RealOutput inventory_T "ISS-O 动态总储氚滞留量 (g)"
      annotation(Placement(transformation(extent={{100,-10},{120,10}})));

    // 实例化 6 维物理核心
    Generic_ISS.ISS_O_Core core;

    // 摩尔质量单一来源（引用内核包内的同一条记录，杜绝与内核出现两套分子量）
    final parameter Real MW_T = Generic_ISS.MolarMassConstants.MW_T;
    final parameter Real MW_D = Generic_ISS.MolarMassConstants.MW_D;
    final parameter Real MW_H = Generic_ISS.MolarMassConstants.MW_H;
    final parameter Real MW[6] = Generic_ISS.MolarMassConstants.MW;

    Real n_wds_T, n_wds_D, n_wds_H, n_wds_tot;
    Real a_wds_T, a_wds_D, a_wds_H;
    Real n_tes_T, n_tes_D, n_tes_H, n_tes_tot;
    Real a_tes_T, a_tes_D, a_tes_H;

  equation
    // 1. WDS 进料适配
    n_wds_T = from_WDS[1] / MW_T;
    n_wds_D = from_WDS[2] / MW_D;
    n_wds_H = from_WDS[3] / MW_H;
    n_wds_tot = n_wds_T + n_wds_D + n_wds_H;
    a_wds_T = if n_wds_tot > 1e-12 then n_wds_T / n_wds_tot else 0.0;
    a_wds_D = if n_wds_tot > 1e-12 then n_wds_D / n_wds_tot else 0.0;
    a_wds_H = if n_wds_tot > 1e-12 then n_wds_H / n_wds_tot else 0.0;

    core.feed_WDS[1] = 0.5 * n_wds_tot * (a_wds_H * a_wds_H) * MW[1];
    core.feed_WDS[2] = 0.5 * n_wds_tot * (2.0 * a_wds_H * a_wds_D) * MW[2];
    core.feed_WDS[3] = 0.5 * n_wds_tot * (2.0 * a_wds_H * a_wds_T) * MW[3];
    core.feed_WDS[4] = 0.5 * n_wds_tot * (a_wds_D * a_wds_D) * MW[4];
    core.feed_WDS[5] = 0.5 * n_wds_tot * (2.0 * a_wds_D * a_wds_T) * MW[5];
    core.feed_WDS[6] = 0.5 * n_wds_tot * (a_wds_T * a_wds_T) * MW[6];

    // 2. TES + CPS 进料适配 (CPS 汇入 TES 输入流)
    n_tes_T = (from_TES[1] + from_CPS[1]) / MW_T;
    n_tes_D = (from_TES[2] + from_CPS[2]) / MW_D;
    n_tes_H = (from_TES[3] + from_CPS[3]) / MW_H;
    n_tes_tot = n_tes_T + n_tes_D + n_tes_H;
    a_tes_T = if n_tes_tot > 1e-12 then n_tes_T / n_tes_tot else 0.0;
    a_tes_D = if n_tes_tot > 1e-12 then n_tes_D / n_tes_tot else 0.0;
    a_tes_H = if n_tes_tot > 1e-12 then n_tes_H / n_tes_tot else 0.0;

    core.feed_TES[1] = 0.5 * n_tes_tot * (a_tes_H * a_tes_H) * MW[1];
    core.feed_TES[2] = 0.5 * n_tes_tot * (2.0 * a_tes_H * a_tes_D) * MW[2];
    core.feed_TES[3] = 0.5 * n_tes_tot * (2.0 * a_tes_H * a_tes_T) * MW[3];
    core.feed_TES[4] = 0.5 * n_tes_tot * (a_tes_D * a_tes_D) * MW[4];
    core.feed_TES[5] = 0.5 * n_tes_tot * (2.0 * a_tes_D * a_tes_T) * MW[5];
    core.feed_TES[6] = 0.5 * n_tes_tot * (a_tes_T * a_tes_T) * MW[6];

    // 3. 出料适配
    to_SDS[1] = core.prod_T2_SDS[3]*(MW_T/MW[3]) + core.prod_T2_SDS[5]*(MW_T/MW[5]) + core.prod_T2_SDS[6];
    to_SDS[2] = core.prod_T2_SDS[2]*(MW_D/MW[2]) + core.prod_T2_SDS[4] + core.prod_T2_SDS[5]*(MW_D/MW[5]);
    to_SDS[3] = core.prod_T2_SDS[1] + core.prod_T2_SDS[2]*(MW_H/MW[2]) + core.prod_T2_SDS[3]*(MW_H/MW[3]);
    to_SDS[4] = 0.0;
    to_SDS[5] = 0.0;

    top_CD1[1] = core.waste_HD[3]*(MW_T/MW[3]) + core.waste_HD[5]*(MW_T/MW[5]) + core.waste_HD[6];
    top_CD1[2] = core.waste_HD[2]*(MW_D/MW[2]) + core.waste_HD[4] + core.waste_HD[5]*(MW_D/MW[5]);
    top_CD1[3] = core.waste_HD[1] + core.waste_HD[2]*(MW_H/MW[2]) + core.waste_HD[3]*(MW_H/MW[3]);
    top_CD1[4] = 0.0;
    top_CD1[5] = 0.0;

    waste_HD = top_CD1;

    // 4. 盘存映射
    total_inventory_5D[1] = core.total_inventory[3]*(MW_T/MW[3]) + core.total_inventory[5]*(MW_T/MW[5]) + core.total_inventory[6];
    total_inventory_5D[2] = core.total_inventory[2]*(MW_D/MW[2]) + core.total_inventory[4] + core.total_inventory[5]*(MW_D/MW[5]);
    total_inventory_5D[3] = core.total_inventory[1] + core.total_inventory[2]*(MW_H/MW[2]) + core.total_inventory[3]*(MW_H/MW[3]);
    total_inventory_5D[4] = 0.0;
    total_inventory_5D[5] = 0.0;

    // 5. 动态总储氚滞留量
    inventory_T = total_inventory_5D[1];
  end ISS_O_Adapter;


  // ========================================================================
  // 3-Level Confinement (3LC) 标量氚流适配器 (针对 CFEDR_3LC 系统)
  // 将 1 维标量纯氚质量流量 (g/h) 映射为 6 维分子流 [H2..T2] 并实现三级包容安全审计
  // ========================================================================

  model ISS_I_3LC_Adapter "ISS-I 高保真 0-D 物理核心适配器 (针对 CFEDR_3LC 标量氚流与三级包容系统)"
    // 外部标量氚质量流率端口 (g/h)
    Modelica.Blocks.Interfaces.RealInput from_TEP "来自 TEP 排气净化进料 (g/h 纯氚当量)"
      annotation(Placement(transformation(extent={{-120,-10},{-100,10}})));

    Modelica.Blocks.Interfaces.RealOutput to_SDS "输出至 SDS 储氚系统的高纯燃料 (g/h 纯氚)"
      annotation(Placement(transformation(extent={{100,30},{120,50}})));
    Modelica.Blocks.Interfaces.RealOutput to_WDS "输出至 WDS 的含氢废气微量截留氚 (g/h)"
      annotation(Placement(transformation(extent={{100,0},{120,20}})));
    Modelica.Blocks.Interfaces.RealOutput to_VDS "向 VDS (通风除氚系统) 的微量渗透泄漏 (g/h)"
      annotation(Placement(transformation(extent={{100,-30},{120,-10}})));
    Modelica.Blocks.Interfaces.RealOutput to_Secondary "向二级包容边界 (手套箱/密封室) 的微量泄漏 (g/h)"
      annotation(Placement(transformation(extent={{100,-60},{120,-40}})));

    // 内部宏观状态与核安全审计变量 (与 CFEDR 接口完全对齐)
    Real inventory(unit="g", start = 0) "ISS-I 动态总储氚滞留量 (g)";
    Real inflow(unit="g/h", start = 0) "总进料氚流率 (g/h)";
    Real outflow(unit="g/h", start = 0) "总出料氚流率 (g/h)";
    Real inv_HT(unit="g", start = 0) "HT 分子形态储氚滞留量 (g)";
    Real inv_HTO(unit="g", start = 0) "HTO 分子形态储氚滞留量 (g)";
    Real decay_rate(unit="g/h") "氚放射性衰变损失率 (g/h)";

    // 适配参数 (与 CFEDR 默认兼容)
    parameter Real Epsilon(unit="1") = 1e-4 "微量泄漏率系数";
    parameter Real EtoV(unit="1") = 0.99 "泄漏物分配至 VDS 的比例 (其余进入二级包容)";
    parameter Real Decay(unit="1/h") = 6.42e-6 "氚衰变常数 (1/h)";
    parameter Real T(unit="h") = 6.0 "水力学特征时间常数 (h)";
    parameter Real Threshold(unit="g") = 300 "门限阈值 (兼容 CFEDR)";

    // ------------------------------------------------------------------
    // 模型级质量闭合审计 (2026-12-24 闭合整改，PM #T-6871)
    // 对外唯一的闭合口径：全部由求解器积分得到，不经 CSV 后处理。
    //   守恒量  closure_ISS = [I(t) − I(0)] − ∫[inflow − Σoutlets] dt  ≡ 0
    //   时称"模型级闭合"；判据 |closure_ISS| ≤ 1e-8 g 且相对 ≤ 1e-10。
    // 出口口径：本适配器的 to_SDS / to_WDS / to_VDS / to_Secondary 已是标量氚当量
    //   (g-T/h)，无 3LC 循环里 tri 向量的分量选择问题；B0 集总对照端口同口径。
    // 后处理梯形积分只作诊断量，不得作为闭合指标——它会随输出网格与脉冲边沿变号
    //   (见 deliverables/paperA/review/3lc-residual-origin-20261224.md §3.3)。
    // ------------------------------------------------------------------
    Real cumIn_ISS(unit="g", start = 0, fixed = true) "累计进料氚当量质量 ∫inflow dt (g)";
    Real cumOut_ISS(unit="g", start = 0, fixed = true)
      "累计四路出口氚当量质量 ∫(to_SDS+to_WDS+to_VDS+to_Secondary) dt (g)";
    Real closure_ISS(unit="g", start = 0, fixed = true)
      "模型级闭合残差 =[I−I(0)]−∫(in−Σout)dt（状态量，求解器积分；通过判据 |closure|≤1e-8 g）";
    Real defect_ISS(unit="g/h") "瞬时闭合残差 =inflow−Σoutlets−der(inventory) (g/h)";
    Real cumcheck_ISS(unit="g")
      "累积量一致性 =(cumIn−cumOut)−[I−I(0)]；与 closure_ISS 独立（一个查瞬时式、一个查累积量）";
    Real inv_proj5D_T(unit="g")
      "5D 口径盘存投影（与 ISS_I_Adapter.total_inventory_5D[1] 同式），核对与 inventory 一致";
    final parameter Real inventory0_ISS(unit="g") = 0 "初始盘存 (g)，内核各单元均以 0 起";

    // [2026-12-24] 束线 (NBI) 尾气/低温泵再生气体进料 —— 参数化
    // 量纲区分（务必分清这三个量，它们不是同一个数）：
    //   ① nbi_T_flow : 氚当量质量流量，g-T/h。这是全模型的"氚记账"标量，与 from_TEP 同量纲。
    //   ② nbi_mol_tot: 混合气总摩尔流量，mol/h（D2+DT 全部）。由 ① 经 98%D2/2%DT 折算得到。
    //   ③ 各分量      : 6 维分子质量流量，g/h（core.feed_NBI 的口径）。
    // 折算推导（与下方 n_NBI_tot 赋值式逐字一致——按标识符定位，勿按行号）：
    //   每分子 DT 恰含 1 个 T 原子 ⇒ T 原子摩尔流量 = x_DT*N [mol-T/h]
    //   ⇒ 氚质量流量 m_T = x_DT*N*MW_T [g-T/h]
    //   ⇒ N = nbi_T_flow/(x_DT*MW_T)。默认 nbi_T_flow=4.85 g/h ⇒ N = 4.85/(0.02*3.016049)
    //     = 80.40 mol/h（审阅记录 80.357，相对差 0.05%，来自 MW_T 取整）。
    //   ⚠ 分母必须是 MW_T，**不是**混合气平均摩尔质量 MW_mix：氚质量只由含 T 的分子贡献，
    //     用 MW_mix 会把 D2 的质量也算成氚，N 偏小约 25%（0.02*MW_mix=0.0406 vs 0.02*MW_T=0.0603）。
    //     该错误曾在 2026-12-24 首版注释中出现（写 N=nbi_T_flow/(0.02*MW_mix)），代码自始正确，
    //     仅注释有误，已按本行勘误（见 review R3lc-glm 必改 2）。
    // 物理来源：NBI 是 D 束；进入 ISS 边界的是束线低温泵再生气体（98% D2 / 2% DT），
    //   该比例取自 Wang 2022 案例（审阅 cfedr2870_3lc_audit_2026-12-23.md §5 问题 2）。
    // ⚠ 待 owner 确认：4.85 g-T/h 与 98/2 分配均为文献折算值，不是设计输入。
    parameter Real nbi_T_flow(unit="g/h") = 4.85
      "束线尾气进料：氚当量质量流量 (g-T/h)。待 owner 确认（文献折算值，非设计输入）";
    parameter Real nbi_x_D2(unit="1") = 0.98 "束线尾气中 D2 摩尔分数（余量为 DT）。待 owner 确认";
    parameter Real nbi_x_DT(unit="1") = 0.02 "束线尾气中 DT 摩尔分数。待 owner 确认";

    // 实例化 6 组分机理核心
    Generic_ISS.ISS_I_Core core;

    // 摩尔质量单一来源（引用内核包内的同一条记录，杜绝与内核出现两套分子量）
    final parameter Real MW_T = Generic_ISS.MolarMassConstants.MW_T;
    final parameter Real MW_D = Generic_ISS.MolarMassConstants.MW_D;
    final parameter Real MW_H = Generic_ISS.MolarMassConstants.MW_H;
    final parameter Real MW[6] = Generic_ISS.MolarMassConstants.MW;

    Real rawSDS(unit="g/h"), rawWDS(unit="g/h");
    Real n_T, n_tot;
    // ---- 束线进料折算中间量 ----
    // 单位链（逐步量纲核对，勿跳）：
    //   x_DT 无量纲 [mol-DT/mol-mix]；每分子 DT 恰含 1 个 T 原子，故
    //   T 原子摩尔流量 = x_DT * N   [mol-T/h]
    //   T 质量流量     = x_DT * N * MW_T   [g-T/h]  ← 必须用 MW_T，不能用混合气分子量
    //   ⇒ N = nbi_T_flow / (x_DT * MW_T)
    final parameter Real MW_mix_nbi(unit="g/mol") = nbi_x_D2*MW[4] + nbi_x_DT*MW[5]
      "束线混合气平均摩尔质量 (g/mol)，仅用于报告总气体流量，不参与氚折算";
    Real n_NBI_tot(unit="mol/h") "束线混合气总摩尔流量 (mol/h)（= ② 号量）";
    Real nbi_mass_tot(unit="g/h") "束线混合气总质量流量 (g/h)（供审计，非氚当量）";

  equation
    // 1. TEP 进料适配 (标量氚流量 -> 6 维分子进料，按等摩尔 D-T 等离子体排气重构)
    n_T = max(0.0, from_TEP) / MW_T;
    n_tot = 2.0 * n_T; // D:T = 1:1

    core.feed_TEP[1] = 0.0;
    core.feed_TEP[2] = 0.0;
    core.feed_TEP[3] = 0.0;
    core.feed_TEP[4] = 0.25 * n_T * MW[4]; // D2 (0.25 n_T moles)
    core.feed_TEP[5] = 0.50 * n_T * MW[5]; // DT (0.50 n_T moles)
    core.feed_TEP[6] = 0.25 * n_T * MW[6]; // T2 (0.25 n_T moles)

    // 2. 束线 (NBI) 尾气进料适配 (标量氚当量 g/h -> 6 维分子进料, 98% D2 / 2% DT)
    //    默认 4.85 g-T/h 等价于 80.40 mol/h 混合气（审阅记 80.357 mol/h，差 0.05% 来自 MW_T 取整）。
    //    nbi_T_flow = 0 时退化为原模型行为（feed_NBI 全零），可作敏感性下限。
    n_NBI_tot = if nbi_x_DT > 1e-12 then nbi_T_flow / (nbi_x_DT * MW_T) else 0.0;
    nbi_mass_tot = n_NBI_tot * MW_mix_nbi;

    core.feed_NBI[1] = 0.0;                        // H2
    core.feed_NBI[2] = 0.0;                        // HD
    core.feed_NBI[3] = 0.0;                        // HT
    core.feed_NBI[4] = nbi_x_D2 * n_NBI_tot * MW[4];  // D2
    core.feed_NBI[5] = nbi_x_DT * n_NBI_tot * MW[5];  // DT
    core.feed_NBI[6] = 0.0;                        // T2

    // 2. 出料适配 (6D -> 1D 纯氚质量流量折算)
    rawSDS = (core.prod_T2_SDS[3]*(MW_T/MW[3]) + core.prod_T2_SDS[5]*(MW_T/MW[5]) + core.prod_T2_SDS[6])
           + (core.prod_D2_SDS[3]*(MW_T/MW[3]) + core.prod_D2_SDS[5]*(MW_T/MW[5]) + core.prod_D2_SDS[6]);
    rawWDS = core.waste_HD_WDS[3]*(MW_T/MW[3]) + core.waste_HD_WDS[5]*(MW_T/MW[5]) + core.waste_HD_WDS[6];

    // 进流审计口径：标量氚当量 = TEP + 束线尾气（两者同为 g-T/h，可直接相加）
    inflow = from_TEP + nbi_T_flow;
    outflow = rawSDS + rawWDS;
    to_SDS = (1.0 - Epsilon) * rawSDS;
    to_WDS = (1.0 - Epsilon) * rawWDS;

    // 3. 3-Level Confinement 动态泄漏与安全审计
    to_VDS = Epsilon * EtoV * outflow;
    to_Secondary = Epsilon * (1.0 - EtoV) * outflow;

    // 4. 内部动态盘存与物性
    inventory = core.inventory_T;
    inv_HT = core.total_inventory[3]*(MW_T/MW[3]);
    inv_HTO = 0.0;
    decay_rate = inventory * Decay;

    // 5. 模型级质量闭合审计（三阶累积状态，纯观测量，不回馈任何方程）
    der(cumIn_ISS) = inflow/Generic_ISS.TimeConstants.Seconds_per_hour;
    der(cumOut_ISS) = (to_SDS + to_WDS + to_VDS + to_Secondary)/Generic_ISS.TimeConstants.Seconds_per_hour;
    // 量纲：inflow/Σoutlets 为 g/h，der(inventory) 在秒制下为 g/s，
    // 故 ×Generic_ISS.TimeConstants.Seconds_per_hour 才能与前者相减；defect_ISS 仍定义为 g/h，判据不变。
    defect_ISS = inflow - (to_SDS + to_WDS + to_VDS + to_Secondary) - der(inventory)*Generic_ISS.TimeConstants.Seconds_per_hour;
    der(closure_ISS) = defect_ISS/Generic_ISS.TimeConstants.Seconds_per_hour;
    // 累积量一致性：独立于上面的瞬时式。本模型 der(inventory) 不等于 inflow−Σoutlets
    // （储氚量是 6 组分库的加权投影，不是独立守恒量），故把累积口径与瞬时口径分开对账：
    // defect_ISS 检验"端点流量记账"，cumcheck_ISS 检验"累积库存记账"，二者都应到机器精度。
    cumcheck_ISS = (cumIn_ISS - cumOut_ISS) - (inventory - inventory0_ISS);

    // 6. 5D 投影与内核盘存一致性（与 ISS_I_Adapter 的 total_inventory_5D[1] 同式）
    inv_proj5D_T = core.total_inventory[3]*(MW_T/MW[3]) + core.total_inventory[5]*(MW_T/MW[5])
                 + core.total_inventory[6];
  end ISS_I_3LC_Adapter;


  // ========================================================================
  // B0 集总对照 (Lumped ISS) —— 与 ISS_I_3LC_Adapter 同端口、同参数、同泄漏口径
  // 用途：把"六组分 0-D 分离机理"换成"纯一阶库存"，作为 B1 的降阶对照组。
  // 设计约束：
  //   (a) 端口逐一对应（from_TEP / to_SDS / to_WDS / to_VDS / to_Secondary），
  //       顶层模型可原位替换 i_iss 实例，其余 30 个组件不动；
  //   (b) 无同位素分离机理：不区分 H2/HD/HT/D2/DT/T2，只追踪氚当量总量 I；
  //   (c) 质量守恒由构造保证：三个出口先按公式给出，der(I) 取残差，
  //       故 inflow = to_SDS+to_WDS+to_VDS+to_Secondary+der(I) 恒等成立；
  //   (d) 泄漏按 B1 补丁后的口径分流（泄漏取自 outflow 内部，不是额外出口）。
  // ========================================================================
  model Lumped_ISS "ISS-I 集总对照 B0：纯一阶库存，无同位素分离机理"
    Modelica.Blocks.Interfaces.RealInput from_TEP "来自 TEP 排气净化进料 (g/h 纯氚当量)"
      annotation(Placement(transformation(extent={{-120,-10},{-100,10}})));

    Modelica.Blocks.Interfaces.RealOutput to_SDS "输出至 SDS 储氚系统的高纯燃料 (g/h 纯氚)"
      annotation(Placement(transformation(extent={{100,30},{120,50}})));
    Modelica.Blocks.Interfaces.RealOutput to_WDS "输出至 WDS 的含氢废气微量截留氚 (g/h)"
      annotation(Placement(transformation(extent={{100,0},{120,20}})));
    Modelica.Blocks.Interfaces.RealOutput to_VDS "向 VDS (通风除氚系统) 的微量渗透泄漏 (g/h)"
      annotation(Placement(transformation(extent={{100,-30},{120,-10}})));
    Modelica.Blocks.Interfaces.RealOutput to_Secondary "向二级包容边界 (手套箱/密封室) 的微量泄漏 (g/h)"
      annotation(Placement(transformation(extent={{100,-60},{120,-40}})));

    // 与 B1 适配器同名同义的审计变量（保证 mos 的 variableFilter 与顶层引用通用）
    Real inventory(unit="g", start = 0) "集总氚库存 I (g-T)";
    Real inflow(unit="g/h", start = 0) "总进料氚流率 (g/h)";
    Real outflow(unit="g/h", start = 0) "越过门限后的排出流率 (g/h)";
    Real inv_HT(unit="g", start = 0) "HT 形态库存 (B0 无形态区分，等于 I)";
    Real inv_HTO(unit="g", start = 0) "HTO 形态库存 (B0 恒为 0)";
    Real decay_rate(unit="g/h") "氚衰变审计率 (g/h)";

    // 参数与 B1 适配器默认值一致（T=6 h、Threshold=300 g、Epsilon=1e-4）
    parameter Real Epsilon(unit="1") = 1e-4 "微量泄漏率系数";
    parameter Real EtoV(unit="1") = 0.99 "泄漏物分配至 VDS 的比例 (其余进入二级包容)";
    parameter Real Decay(unit="1/h") = 6.42e-6 "氚衰变常数 (1/h)，仅审计用，不入质量方程";
    parameter Real T(unit="h") = 6.0 "集总库存时间常数 (h)";
    parameter Real Threshold(unit="g") = 300 "门限阈值 (g)，低于此值不出料";
    parameter Real WDS_fraction(unit="1") = 0.0
      "B0 无分离机理，默认不向 WDS 分流（B1 的 WDS 出口在 100 h 冒烟中为 0，保持可比）";
    // 与 B1 适配器同名同默认的束线进料参数：B0 只做集总库存，不区分分子形态，
    // 故只吸收"氚当量"这一标量，不需要 from_NBI 数组进料，也不需要分离机理。
    // 保持与 B1 相同的边界进料，才满足"B0/B1 除 I-ISS 外完全相同"的对照前提。
    parameter Real nbi_T_flow(unit="g/h") = 4.85
      "束线尾气进料：氚当量质量流量 (g-T/h)。与 B1 同默认，待 owner 确认";

    // ---- 阈值处公式不连续性的显式处理 ----
    // 审阅给出的原式：  I > Threshold : 流出 = (I-Threshold)/T ;  I <= Threshold : 流出 = I/T
    // 在 I = Threshold 处，左极限 = 0（分子相消）、右极限 = Threshold/T = 300/6 = 50 g/h，
    // 即上跳 **50 g/h**（相对 96 g/h 的稳态吞吐约 52%），是一阶不连续点。
    // 处置：采用**连续版本** throughput = I/T（对 I 连续、I→0 时退化为 0），
    // 并把"不连续版"作为对照量在此处解析给出（不进入方程，避免事件抖动）：
    //   jump_at_threshold = Threshold/T = 50 g/h（仅文档记录，见 3lc-smoke 报告）
    Real throughput(unit="g/h") "库存周转流率 = I/T（连续版，供审计对比）";
    final parameter Real jump_at_threshold(unit="g/h") = Threshold/T
      "阈值处不连续版的跳变量 (g/h)，仅记录，不参与方程";

    // ---- 模型级质量闭合审计（与 B1 同名同义同口径，PM #T-6871）----
    // 注意：B0 的 der(inventory) 本身取残差（见下方库存方程），故 defect_ISS ≡ 0 由构造保证，
    //       这里的闭合量验证的是"审计链与端口口径实现正确"，不是独立物理验证；
    //       独立闭合信息由 B1（6 组分机理）提供。
    Real cumIn_ISS(unit="g", start = 0, fixed = true) "累计进料氚当量质量 ∫inflow dt (g)";
    Real cumOut_ISS(unit="g", start = 0, fixed = true)
      "累计四路出口氚当量质量 ∫(to_SDS+to_WDS+to_VDS+to_Secondary) dt (g)";
    Real closure_ISS(unit="g", start = 0, fixed = true)
      "模型级闭合残差 =[I−I(0)]−∫(in−Σout)dt（状态量，求解器积分；通过判据 |closure|≤1e-8 g）";
    Real defect_ISS(unit="g/h") "瞬时闭合残差 =inflow−Σoutlets−der(inventory) (g/h)";
    Real cumcheck_ISS(unit="g")
      "累积量一致性 =(cumIn−cumOut)−[I−I(0)]；与 closure_ISS 独立对账";
    Real inv_proj5D_T(unit="g") "盘存投影别名（B0 无 6 组分内核，恒等于 inventory）";
    final parameter Real inventory0_ISS(unit="g") = 0 "初始盘存 (g)";

  equation
    inflow = from_TEP + nbi_T_flow;

    // 连续出流：低于门限时不出料（max 截断只影响 I<Threshold 段，该段 outflow 恒 0）
    throughput = inventory / T;
    outflow = max(0.0, inventory - Threshold) / T;

    // 出口分流（泄漏从 outflow 内部扣除，与 B1 补丁后口径一致）
    to_SDS       = (1.0 - Epsilon) * (1.0 - WDS_fraction) * outflow;
    to_WDS       = (1.0 - Epsilon) * WDS_fraction * outflow;
    to_VDS       = Epsilon * EtoV * outflow;
    to_Secondary = Epsilon * (1.0 - EtoV) * outflow;

    // 库存方程取残差 —— 守恒式由构造恒等成立
    der(inventory) = (inflow - to_SDS - to_WDS - to_VDS - to_Secondary)/Generic_ISS.TimeConstants.Seconds_per_hour;

    inv_HT = inventory;
    inv_HTO = 0.0;
    decay_rate = inventory * Decay;

    // 模型级质量闭合审计（同 B1 口径；见上方声明处对"构造恒等"的说明）
    der(cumIn_ISS) = inflow/Generic_ISS.TimeConstants.Seconds_per_hour;
    der(cumOut_ISS) = (to_SDS + to_WDS + to_VDS + to_Secondary)/Generic_ISS.TimeConstants.Seconds_per_hour;
    // 量纲：inflow/Σoutlets 为 g/h，der(inventory) 在秒制下为 g/s，
    // 故 ×Generic_ISS.TimeConstants.Seconds_per_hour 才能与前者相减；defect_ISS 仍定义为 g/h，判据不变。
    defect_ISS = inflow - (to_SDS + to_WDS + to_VDS + to_Secondary) - der(inventory)*Generic_ISS.TimeConstants.Seconds_per_hour;
    der(closure_ISS) = defect_ISS/Generic_ISS.TimeConstants.Seconds_per_hour;
    cumcheck_ISS = (cumIn_ISS - cumOut_ISS) - (inventory - inventory0_ISS);
    inv_proj5D_T = inventory;
  end Lumped_ISS;


  model ISS_O_3LC_Adapter "ISS-O 高保真 0-D 物理核心适配器 (针对 CFEDR_3LC 标量氚流与三级包容系统)"
    // 外部标量氚质量流率端口 (g/h)
    Modelica.Blocks.Interfaces.RealInput from_CPS_PFC "来自 CPS_PFC 进料 (g/h 纯氚当量)"
      annotation(Placement(transformation(extent={{-120,40},{-100,60}})));
    Modelica.Blocks.Interfaces.RealInput from_CPS_BZ "来自 CPS_BZ 进料 (g/h 纯氚当量)"
      annotation(Placement(transformation(extent={{-120,10},{-100,30}})));
    Modelica.Blocks.Interfaces.RealInput from_TES "来自 TES 包层提取进料 (g/h 纯氚当量)"
      annotation(Placement(transformation(extent={{-120,-20},{-100,0}})));
    Modelica.Blocks.Interfaces.RealInput from_WDS "来自 WDS 水除氚浓缩进料 (g/h 纯氚当量)"
      annotation(Placement(transformation(extent={{-120,-50},{-100,-30}})));

    Modelica.Blocks.Interfaces.RealOutput to_SDS "输出至 SDS 储氚系统的高纯燃料 (g/h 纯氚)"
      annotation(Placement(transformation(extent={{100,30},{120,50}})));
    Modelica.Blocks.Interfaces.RealOutput to_VDS "向 VDS (通风除氚系统) 的微量渗透泄漏 (g/h)"
      annotation(Placement(transformation(extent={{100,-10},{120,10}})));
    Modelica.Blocks.Interfaces.RealOutput to_Secondary "向二级包容边界 (手套箱/密封室) 的微量泄漏 (g/h)"
      annotation(Placement(transformation(extent={{100,-50},{120,-30}})));

    // 内部宏观状态与核安全审计变量 (与 CFEDR 接口完全对齐)
    Real inventory(unit="g", start = 0) "ISS-O 动态总储氚滞留量 (g)";
    Real inflow(unit="g/h", start = 0) "总进料氚流率 (g/h)";
    Real outflow(unit="g/h", start = 0) "总出料氚流率 (g/h)";
    Real inv_HT(unit="g", start = 0) "HT 分子形态储氚滞留量 (g)";
    Real inv_HTO(unit="g", start = 0) "HTO 分子形态储氚滞留量 (g)";
    Real decay_rate(unit="g/h") "氚放射性衰变损失率 (g/h)";

    // 适配参数 (与 CFEDR 默认兼容)
    parameter Real Epsilon(unit="1") = 1e-4 "微量泄漏率系数";
    parameter Real EtoV(unit="1") = 0.95 "泄漏物分配至 VDS 的比例 (其余进入二级包容)";
    parameter Real Decay(unit="1/h") = 6.42e-6 "氚衰变常数 (1/h)";
    parameter Real T(unit="h") = 6.0 "水力学特征时间常数 (h)";
    parameter Real Threshold(unit="g") = 20 "门限阈值 (兼容 CFEDR)";

    // 实例化 6 组分机理核心
    Generic_ISS.ISS_O_Core core;

    // 摩尔质量单一来源（引用内核包内的同一条记录，杜绝与内核出现两套分子量）
    final parameter Real MW_T = Generic_ISS.MolarMassConstants.MW_T;
    final parameter Real MW_D = Generic_ISS.MolarMassConstants.MW_D;
    final parameter Real MW_H = Generic_ISS.MolarMassConstants.MW_H;
    final parameter Real MW[6] = Generic_ISS.MolarMassConstants.MW;

    Real m_T_wds, n_wds_T, n_wds_tot;
    Real m_T_tes, n_tes_T, n_tes_tot;

  equation
    // 1. WDS 进料适配 (进 CD1): 氢同位素载体中微量氚提取 (a_H ~ 0.99, a_T ~ 0.01 工程假设)
    m_T_wds = max(0.0, from_WDS);
    n_wds_T = m_T_wds / MW_T;
    n_wds_tot = 100.0 * n_wds_T;

    core.feed_WDS[1] = 0.5 * n_wds_tot * (0.99 * 0.99) * MW[1];
    core.feed_WDS[2] = 0.0;
    core.feed_WDS[3] = n_wds_tot * (0.99 * 0.01) * MW[3];
    core.feed_WDS[4] = 0.0;
    core.feed_WDS[5] = 0.0;
    core.feed_WDS[6] = 0.5 * n_wds_tot * (0.01 * 0.01) * MW[6];

    // 2. TES + CPS 进料适配 (进 CD2): TES 载气提纯
    m_T_tes = max(0.0, from_TES + from_CPS_PFC + from_CPS_BZ);
    n_tes_T = m_T_tes / MW_T;
    n_tes_tot = 100.0 * n_tes_T;

    core.feed_TES[1] = 0.5 * n_tes_tot * (0.99 * 0.99) * MW[1];
    core.feed_TES[2] = 0.0;
    core.feed_TES[3] = n_tes_tot * (0.99 * 0.01) * MW[3];
    core.feed_TES[4] = 0.0;
    core.feed_TES[5] = 0.0;
    core.feed_TES[6] = 0.5 * n_tes_tot * (0.01 * 0.01) * MW[6];

    // 3. 出料适配 (6D -> 1D 纯氚质量流量折算)
    outflow = core.prod_T2_SDS[3]*(MW_T/MW[3]) + core.prod_T2_SDS[5]*(MW_T/MW[5]) + core.prod_T2_SDS[6];

    inflow = from_CPS_PFC + from_CPS_BZ + from_TES + from_WDS;
    to_SDS = (1.0 - Epsilon) * outflow;

    // 4. 3-Level Confinement 动态泄漏与安全审计
    to_VDS = Epsilon * EtoV * outflow;
    to_Secondary = Epsilon * (1.0 - EtoV) * outflow;

    // 5. 内部动态盘存与物性
    inventory = core.inventory_T;
    inv_HT = core.total_inventory[3]*(MW_T/MW[3]);
    inv_HTO = 0.0;
    decay_rate = inventory * Decay;
  end ISS_O_3LC_Adapter;

end Generic_ISS_Adapters;
