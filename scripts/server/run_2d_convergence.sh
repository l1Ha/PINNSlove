#!/usr/bin/env bash
# 2D 参考解参数收敛研究（服务器 xb002 顺序实算，日志存档）。
set -u
cd "$(dirname "$0")/../.."
PY="${PY:-$HOME/venvs/pinn/bin/python}"
test -x "$PY" || PY="python3"
$PY scripts/conventional/run_scatter_2d_cc_convergence.py \
    > results/cc_convergence.log 2>&1
echo ALL-DONE > results/convergence_all.log
