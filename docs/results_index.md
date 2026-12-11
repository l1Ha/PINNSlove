# 结果索引（单一事实来源地图）

每个数字的可复算来源。JSON 为唯一权威数据；`results/server_2d/*.log` 是
对应的完整运行日志（不入库，可由流水线重生成）；`*.npz` 是逐点解数据（不入库，保留在服务器）。
图中与文档中的每个数字都应能在此表找到来源。

## 2D 散射（水深阱模型，H+OH 冻结键）

| 文件 | 内容 | 生成脚本 |
|---|---|---|
| `server_2d/scatter2d_S_matrix_scan.json` | **物理参考解**：收敛配置（n_ch=64, n_quad=192, n_sub=16, R_lo=0.3）下的 19 点 P_{0→j}(E_c) 扫描，ΣP=1.000000000000（§16.2/§16.5） | `scripts/conventional/run_scatter_2d_scan.py` |
| `server_2d/scatter2d_cc_convergence.json` | 参数收敛证据链：n_ch 16–72 阶梯（含 16–32 停滞）、求积 128/192/256、子步 8/16/32、内边界 0.6–0.2、外盒 R_hi 12 vs 9（§16.2） | `scripts/conventional/run_scatter_2d_cc_convergence.py` |
| `server_2d/wave_reconstruction.json` | **波函数级参考**验收：通量不变量、远场拟合、DOP853 交叉验证阶梯、闭通道抑制、收敛通道集（§16.4） | `scripts/conventional/run_wave_reconstruction.py` |
| `_wave_reconstruction.npz` | 内区波逐点数据（conv_R/conv_u/conv_du/conv_k：n_ch=64 收敛参考，E_c=200），供 PINN/ELM 物理态比较 | `scripts/conventional/run_wave_reconstruction.py` |
| `server_2d/convergence_2d.json` | 无 CAP 盒式参考**不收敛**的定量证据（网格差 128–156%、盒差 83–136%）；结论：盒式解非物理（§15.1） | `scripts/conventional/run_scatter2d_convergence.py`（2026-12-12 从服务器纳入仓库） |
| `server_2d/cap_scan.json` | CAP 强度平台扫描（η* 判据的完整数据） | `scripts/conventional/run_cap_scan.py` |
| `server_2d/scatter2d_cap_benchmark.json` | ⚠ 对照的 CAP 盒式参考已被 §15.1 判定非物理（ΣP = 6×10⁻⁴）；其中 PINN 的 122%/156% 只作方法内部相对排序，**不是精度声明** | `scripts/pinn/run_scatter_2d_cap_benchmark.py` |
| `server_2d/scatter2d_elm.json` | ⚠ 同上：随机特征线性配置（ELM）7 配置扫描，L2 均相对非物理参考 | `scripts/pinn/run_scatter_2d_elm.py` |
| `server_2d/scatter2d_carrier.json` | ⚠ 同上：绝热载波 + 光滑修正基准 | `scripts/pinn/run_scatter_2d_carrier.py` |
| `server_2d/scatter2d_diabatic.json` | ⚠ 同上：diabatic 载波基准（§12 变换的实算检验） | `scripts/pinn/run_scatter_2d_diabatic.py` |
| `scatter2d_summary.json` | 历史无 CAP 对比（已被 CAP 基准取代，仅存档） | `scripts/pinn/run_scatter_2d.py`（兼容转发） |

## J > 0 耦合信道散射（H + H₂，真实 BKMP2 势能面）

| 文件 | 内容 | 生成脚本 |
|---|---|---|
| `j_validation.json` | **真实验证**（9 项预先固定判据，全部通过）：硬球 S_l、FD 阶、Wigner 阈值律、两通道精确分解（以上经生产求解器，注入势）、BKMP2 上的倒易性、**入射幅度条件**（外边界的真正判据）、BF/SF 帧差；含平面波（旧）与精确离心（新）两种外边界、三组配置、网格收敛与匹配半径测量 | `scripts/validation/validate_j_scattering.py` |
| `server_j/j_scatter_bkmp2_consistency.json` | 生产预设（R_max=20 Å，h=12/1000 Å，j_max=6，精确外边界）183 个态的配置、一致性残差与 ICS 样本；完整 S 矩阵在服务器 `results/j_scatter_bkmp2_comprehensive.json` | `scripts/conventional/run_j_scatter_bkmp2.py --production` |

说明：幺正性残差对 S = B·A⁻¹ 是代数恒等式，在这两个文件里只作参考量，不作判据。

## 全维度（束缚态与散射）

| 文件 | 内容 | 生成脚本 |
|---|---|---|
| `highest_dim_frontier_summary.json` | 9D 甲烷 / 12D 乙烯谱 + 6D H₂+H₂ 反应散射 120 点逐点误差 | `scripts/pinn/run_high_dim_all.py` |
| `1d_bound/summary.json`, `energies.csv` | 1D Morse 变分 PINN 能级 vs 解析（2026-12-12 重跑；训练非逐位确定） | `scripts/pinn/run_1d_bound.py` |
| `1d_scatter/summary.json` | 1D 散射三方法对比：FD 参考 / 纯半经典 Langer–Airy / 载波 + 交叉验证神经修正（三个能量点修正均被交叉验证拒绝，`correction_accepted=false`） | `scripts/pinn/run_scatter_1d.py` |
| `2d_water/summary.json` | 2D 水变分 PINN vs DVR（`err_var` 为主误差；`err_fine1/2` 与 `fine_grid_agreement` 为评估诊断；配置记录在 `config`） | `scripts/pinn/run_2d_water.py --n-states 4` |
| `3d_water/summary.json` | 3D 水变分 PINN vs DVR（同上；n=1 失败的诚实记录） | `scripts/pinn/run_3d_water.py --n-states 2` |
| `server_3d/scatter_3d_bkmp2_summary.json` | 3D H+H₂ 121 点扫描：网格 **40×120×16（76,800 未知量）**；通道子空间解相对 3D FD 参考的 L2 误差均值 0.186%、最大 0.650%（1250 cm⁻¹）；\|ΔS₀₀\| ≤ 1.0×10⁻⁴ | `scripts/conventional/run_3d_production.py`（2026-12-12 从服务器纳入仓库） |
| `server_3d/check_3d_reference_validation.json` | 3D 参考解验证（由存档波函数重算）：通道能级 ZPE −0.33 / j=2 −0.15 / j=4 +0.09 cm⁻¹；\|S₀₀\| 网格偏离 ≤ 8.2×10⁻⁵、盒边界 ≤ 1.0×10⁻⁴；相移敏感度 0.156°（n_R）/0.23°（R 盒） | `scripts/plotting/make_reference_validation_figure.py` |
| `sub_permill_audit_summary.json` | 两项小范围检查（1D Morse FD-vs-解析、谐振极限 ZPE 一致性）；**不是**全仓库审计 | `scripts/validation/audit_sub_permill_all.py` |
| `full_regression_report.json` | 9 级回归套件报告（Level 2/3 的指标是同一 BVP 的离散一致性；Level 4 为 J>0 的倒易性与入射条件） | `scripts/validation/run_full_regression.py` |

## 仅存在于服务器、2026-12-12 归档入库的未审核材料

| 文件 | 内容 | 状态 |
|---|---|---|
| `server_misc/polyatomic_hierarchy_summary.json` | 论文“6D–12D 多原子反应散射层级”一节的输出 | **未核实**：生成脚本的源码在服务器与仓库中均已不存在（只剩 `.pyc`）；输出自报 6 层级×120 能量点×120 温度点共用时 17.9 s。论文中已标注 |
| `server_misc/state_to_state_summary.json`、`scripts/legacy/run_state_to_state_benchmarks.py` | 论文“态-态基准”一节的输出与脚本 | **未核实**：脚本原先只在服务器上，其导入的模块不在仓库中。论文中已标注 |
| `article/fig/fig_polyatomic_hierarchy_*.png`、`fig_state_to_state_benchmarks.png` | 上述两节的图 | 原先不在仓库（`main.pdf` 里却有）；已归档以便论文可编译，内容未核实 |

## 图与数据文件的对应

| 图（`article/fig/`） | 数据来源 | 脚本 |
|---|---|---|
| `fig_1d_bound.png` | `1d_bound/summary.json` + 服务器 `results/1d_bound/wavefunctions.npz` | `plot_fig1_bound_professional.py` |
| `fig_1d_scatter.png` | `1d_scatter/summary.json` + `wavefunctions.npz` | `plot_fig4_scatter_professional.py` |
| `fig_2d_states.png`, `fig_3d_slice.png` | `2d_water/`, `3d_water/` 的 summary 与 npz | `plot_fig2_water_professional.py` |
| `fig_3d_reference_validation.png` | `server_3d/check_3d_reference_validation.json` | `plot_fig7_3d_reference_validation.py` |
| `fig_3d_energy_scan.png` | `server_3d/scatter_3d_bkmp2_summary.json`（鞍点由 BKMP2 实时计算） | `plot_3d_energy_scan.py` |
| `fig_j_validation.png` | `j_validation.json`（同一脚本同时产出） | `validate_j_scattering.py` |
| `fig_j1_scattering_frames.png` | 真实 BKMP2 求解器（J=1, p=−1, E_c=400, nR=800, j_max=2, R_max=10） | `plot_j_scatter.py` |
| `fig_j_scatter_bkmp2.png` | 生产运行的 183 个态 | `run_j_scatter_bkmp2.py --production` |

运行方式见 README「服务器流水线」一节：`bash scripts/server/run_pipeline.sh`；
只重生成图：`bash scripts/server/regen_figs.sh`（服务器）+ `bash scripts/server/collect_artifacts.sh`。

已撤回的图（文件已从仓库删除，原因见 `docs/theory_scattering_2d.md` §16.7–§16.8）：
`fig_3d_energy_scan.png` 的旧版（手造曲线）、`fig_j_scatter_comprehensive.png`（手写模型势标为 BKMP2）。
