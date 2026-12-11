#!/usr/bin/env bash
# 重生成受审计影响的图（服务器端，原始 npz 数据齐全）。每张图的日志单独存档，
# 退出码如实打印；任一图失败不影响其余图，但汇总里会列出。
set -u
cd "$(dirname "$0")/../.."
PY="${PY:-$HOME/venvs/pinn/bin/python}"
test -x "$PY" || PY="python3"
mkdir -p results article/fig
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
failed=0
run() { name="$1"; shift; echo "== $name"; "$@" > "results/fig_${name}.log" 2>&1
        rc=$?; echo "   exit=$rc log=results/fig_${name}.log"; [ $rc -ne 0 ] && failed=$((failed+1)); return 0; }
run j_validation "$PY" scripts/validation/validate_j_scattering.py
run j1_frames   "$PY" scripts/plotting/plot_j_scatter.py
run fig7        "$PY" scripts/plotting/plot_fig7_3d_reference_validation.py
run 3d_scan     "$PY" scripts/plotting/plot_3d_energy_scan.py
run fig1        "$PY" scripts/plotting/plot_fig1_bound_professional.py
run fig4        "$PY" scripts/plotting/plot_fig4_scatter_professional.py
run fig2        "$PY" scripts/plotting/plot_fig2_water_professional.py
echo "FIGURES DONE: $failed step(s) failed"
exit $failed
