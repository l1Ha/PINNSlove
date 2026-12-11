#!/usr/bin/env bash
# =============================================================================
# 项目服务器流水线：代码同步 → 服务器实算 → 结果回收。
#
# 用法:  bash scripts/server/run_pipeline.sh [SERVER]
#   SERVER 默认 192.168.6.24 (xb002, 192 核 + A100-40GB, venv ~/venvs/pinn)。
#
# 服务器端执行内容（全部实算；每一步的真实退出码记录在 results/pipeline_status.log）：
#   1. 9 级回归套件            scripts/validation/run_full_regression.py
#   2. 1D 散射三方法对比        scripts/pinn/run_scatter_1d.py
#   3. 无 CAP 盒式参考不收敛诊断 scripts/conventional/run_scatter2d_convergence.py
#   4. CAP 强度扫描            scripts/conventional/run_cap_scan.py
#   5-8. 2D 线性/载波基准（对照的 CAP 盒式参考已被 §15.1 判定非物理，仅作离散化研究保留）
#   9. 2D 物理参考参数收敛      scripts/conventional/run_scatter_2d_cc_convergence.py
#  10. 波函数级参考验收        scripts/conventional/run_wave_reconstruction.py
#  11. 19 点物理观测扫描       scripts/conventional/run_scatter_2d_scan.py
#  12. J>0 真实验证            scripts/validation/validate_j_scattering.py
#  13. J>0 生产计算（精确边界） scripts/conventional/run_j_scatter_bkmp2.py --production
#  14. 重生成受影响的图         scripts/server/regen_figs.sh
#  15. 回收                   scripts/server/collect_artifacts.sh
#
# 任一步失败：记录 FAIL 并继续后续步骤，最后以非零码退出并列出失败项。
# 各测试的"通过/不通过"结论只能来自对应脚本自己的判据与 JSON。
# =============================================================================
set -u
SERVER="${1:-192.168.6.24}"
LOCAL_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
REMOTE_DIR='~/PINNSlove'

echo "==> [1/3] 同步代码到 $SERVER:$REMOTE_DIR"
cd "$LOCAL_DIR"
tar czf - --exclude='__pycache__' --exclude='results' --exclude='.git' \
    --exclude='*.pyc' --exclude='peslib' --exclude='ref' --exclude='article' \
    --exclude='figures' --exclude='.zcode' . \
  | ssh "$SERVER" "mkdir -p $REMOTE_DIR && tar xzf - -C $REMOTE_DIR" || { echo "sync FAILED"; exit 1; }

echo "==> [2/3] 服务器实算（顺序执行，日志逐一存档）"
ssh "$SERVER" "cd $REMOTE_DIR && mkdir -p results && bash -s" <<REMOTE
set -u
PY="\$HOME/venvs/pinn/bin/python"
[ -x "\$PY" ] || PY=python3
export OMP_NUM_THREADS=1
STATUS=results/pipeline_status.log
: > "\$STATUS"
step() { name="\$1"; log="\$2"; shift 2
  t0=\$(date +%s)
  "\$@" > "results/\$log" 2>&1; rc=\$?
  echo "\$rc \$(( \$(date +%s) - t0 ))s \$name" >> "\$STATUS"
  printf '  [%s] %s (exit %s, %ss)\n' "\$([ \$rc -eq 0 ] && echo 'ok  ' || echo FAIL)" "\$name" "\$rc" "\$(( \$(date +%s) - t0 ))"
  return 0; }
step "1/14 regression"            regression.log        "\$PY" scripts/validation/run_full_regression.py
step "2/14 scatter_1d"            scatter_1d.log        "\$PY" scripts/pinn/run_scatter_1d.py
step "3/14 box_convergence"       convergence.log       "\$PY" scripts/conventional/run_scatter2d_convergence.py
step "4/14 cap_scan"              cap_scan.log          "\$PY" scripts/conventional/run_cap_scan.py
step "5/14 cap_benchmark"         cap_benchmark.log     "\$PY" scripts/pinn/run_scatter_2d_cap_benchmark.py
step "6/14 elm_benchmark"         elm_benchmark.log     "\$PY" scripts/pinn/run_scatter_2d_elm.py
step "7/14 carrier_benchmark"     carrier_benchmark.log "\$PY" scripts/pinn/run_scatter_2d_carrier.py
step "8/14 diabatic_benchmark"    diabatic_benchmark.log "\$PY" scripts/pinn/run_scatter_2d_diabatic.py
step "9/14 cc_convergence"        cc_convergence.log    "\$PY" scripts/conventional/run_scatter_2d_cc_convergence.py
step "10/14 wave_reconstruction"  wave_reconstruction.log "\$PY" scripts/conventional/run_wave_reconstruction.py
step "11/14 physical_scan"        S_matrix_scan.log     "\$PY" scripts/conventional/run_scatter_2d_scan.py
step "12/14 j_validation"         j_validation.log      "\$PY" scripts/validation/validate_j_scattering.py
step "13/14 j_production"         j_bkmp2_production.log "\$PY" scripts/conventional/run_j_scatter_bkmp2.py --production
step "14/14 figures"              regen_figs.log        bash scripts/server/regen_figs.sh
echo "---- status (exit-code seconds step) ----"; cat "\$STATUS"
nfail=\$(awk '\$1!=0' "\$STATUS" | wc -l)
[ "\$nfail" -eq 0 ] || { echo "\$nfail server step(s) FAILED"; exit 1; }
REMOTE
rc=$?
[ $rc -eq 0 ] || echo "WARNING: $rc -> some server steps failed (see results/pipeline_status.log on the server)"

echo "==> [3/3] 回收结果"
bash "$LOCAL_DIR/scripts/server/collect_artifacts.sh" "$SERVER" || true
scp -q "$SERVER:$REMOTE_DIR/results/pipeline_status.log" "$LOCAL_DIR/results/server_2d/pipeline_status.log" 2>/dev/null || true
echo "流水线结束。各测试的判据结论见对应 JSON/日志，本脚本不作汇总性通过声明。"
exit $rc
