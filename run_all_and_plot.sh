#!/usr/bin/env bash
# =============================================================================
# 顶层入口：同步代码 → 服务器实算 → 回收 → 重编译论文 → 重建并校验 manifest。
#
# 每一步的真实退出码都会打印；任何一步失败，脚本以非零码结束并明确列出失败项。
# 这里不打印任何预先写好的"全部通过"结论。
#
# 用法:  bash run_all_and_plot.sh [SERVER]      # SERVER 默认 192.168.6.24 (xb002)
# =============================================================================
set -u
cd "$(dirname "${BASH_SOURCE[0]}")"
SERVER="${1:-192.168.6.24}"
fail=()

echo "==> [1/4] 服务器实算（回归 + 基准 + J>0 验证/生产 + 重生成图）"
if bash scripts/server/run_pipeline.sh "$SERVER"; then echo "    OK"; else echo "    FAILED"; fail+=("server pipeline"); fi

echo "==> [2/4] 回收图与数据"
bash scripts/server/collect_artifacts.sh "$SERVER" && echo "    OK" || { echo "    FAILED"; fail+=("collect artifacts"); }

echo "==> [3/4] 重编译论文"
bash scripts/build_paper.sh && echo "    OK" || { echo "    FAILED"; fail+=("latex build"); }

echo "==> [4/4] manifest 重建与校验"
if python3 scripts/validation/generate_manifest.py > /dev/null \
   && python3 scripts/validation/verify_manifest.py | tail -1 | grep -q '^SUCCESS'; then
  echo "    OK"
else
  echo "    FAILED（运行 python3 scripts/validation/verify_manifest.py 查看失配项）"; fail+=("manifest")
fi

echo
if [ ${#fail[@]} -eq 0 ]; then
  echo "ALL STEPS EXITED 0（各测试的判据结论见对应日志与 JSON）"
else
  echo "FAILED STEPS (${#fail[@]}): ${fail[*]}"
  exit 1
fi
