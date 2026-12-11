# 结果索引（单一事实来源地图）

每个数字的可复算来源。JSON 为唯一权威数据；`results/server_2d/*.log` 是
对应的完整运行日志；`*.npz` 是逐点解数据（供绘图与外部复核）。

## 2D 散射（水深阱模型，H+OH 冻结键）

| 文件 | 内容 | 生成脚本 |
|---|---|---|
| `server_2d/convergence_2d.json` | 无 CAP 盒式参考不收敛的定量证据（网格差 128–156%、盒差 83–136%） | `scripts/conventional/run_scatter2d_convergence.py` |
| `server_2d/cap_scan.json` | CAP 强度平台扫描（η* 判据的完整数据） | `scripts/conventional/run_cap_scan.py` |
| `server_2d/scatter2d_cap_benchmark.json` | 收敛 CAP 参考 + 强形式 PINN 误差（122%/156%） | `scripts/pinn/run_scatter_2d_cap_benchmark.py` |
| `server_2d/scatter2d_elm.json` | 随机特征线性配置（ELM）7 配置扫描 | `scripts/pinn/run_scatter_2d_elm.py` |
| `server_2d/scatter2d_carrier.json` | 绝热载波 + 光滑修正基准 | `scripts/pinn/run_scatter_2d_carrier.py` |
| `server_2d/scatter2d_diabatic.json` | diabatic 载波基准（§12 变换的实算检验） | `scripts/pinn/run_scatter_2d_diabatic.py` |
| `server_2d/scatter2d_S_matrix_scan.json` | **物理参考解**：收敛配置（n_ch=64, n_quad=192, n_sub=16, R_lo=0.3）下的 19 点 P_{0→j}(E_c) 扫描，ΣP=1.000000000000（§16.2/§16.5） | `scripts/conventional/run_scatter_2d_scan.py` |
| `server_2d/scatter2d_cc_convergence.json` | 参数收敛证据链：n_ch 16–72 阶梯（含 16–32 停滞）、求积 128/192/256、子步 8/16/32、内边界 0.6–0.2、外盒 R_hi 12 vs 9（§16.2） | `scripts/conventional/run_scatter_2d_cc_convergence.py` |
| `server_2d/wave_reconstruction.json` | **波函数级参考**验收：通量不变量、远场拟合、DOP853 交叉验证阶梯、闭通道抑制、收敛通道集（§16.4） | `scripts/conventional/run_wave_reconstruction.py` |
| `_wave_reconstruction.npz` | 内区波逐点数据（conv_R/conv_u/conv_du/conv_k：n_ch=64 收敛参考，E_c=200），供 PINN/ELM 物理态比较 | `scripts/conventional/run_wave_reconstruction.py` |

## 全维度（束缚态与散射）

| 文件 | 内容 | 生成脚本 |
|---|---|---|
| `highest_dim_frontier_summary.json` | 9D 甲烷 / 12D 乙烯谱 + 6D H₂+H₂ 反应散射 120 点逐点误差 | `scripts/pinn/run_high_dim_all.py` |
| `2d_water/summary.json` | 2D 水变分 PINN vs DVR（`err_var` 为主误差；`err_fine1/2` 与 `fine_grid_agreement` 为评估诊断；配置记录在 `config`） | `scripts/pinn/run_2d_water.py --n-states 4` |
| `3d_water/summary.json` | 3D 水变分 PINN vs DVR（同上；n=1 失败的诚实记录） | `scripts/pinn/run_3d_water.py --n-states 2` |
| `sub_permill_audit_summary.json` | 两项小范围检查（1D Morse FD-vs-解析、谐振极限 ZPE 一致性）；**不是**全仓库审计 | `scripts/validation/audit_sub_permill_all.py` |
| `full_regression_report.json` | 9 级回归套件报告（Level 2/3 的指标是同一 BVP 的离散一致性，不是对物理参考的精度） | `scripts/validation/run_full_regression.py` |
| `scatter2d_summary.json` / `_scatter2d_*.npz` | 历史无 CAP 对比（已被 CAP 基准取代，仅存档） | `scripts/pinn/run_scatter_2d.py`（兼容转发） |

## 1D

| 文件 | 内容 | 生成脚本 |
|---|---|---|
| `scatter_1d_*.csv/json`（脚本输出） | FD / 半经典 / 载波+交叉验证修正 三方法对比 | `scripts/pinn/run_scatter_1d.py` |

运行方式见 README「服务器流水线」一节：`bash scripts/server/run_pipeline.sh`。
