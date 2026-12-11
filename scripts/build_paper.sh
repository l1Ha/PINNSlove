#!/usr/bin/env bash
# 在临时目录里编译 article/main.tex（两遍），把 main.pdf/main.log 拷回；
# 报告真实错误数与未解析引用；编译失败则非零退出且不覆盖已有 PDF。
set -u
cd "$(dirname "$0")/.."
command -v pdflatex > /dev/null 2>&1 || { echo "pdflatex not found"; exit 2; }
B="$(mktemp -d)"
cp -r article/* "$B"/
cd "$B" && rm -f main.aux main.log main.out main.pdf main.toc
pdflatex -interaction=batchmode main.tex > /dev/null 2>&1
pdflatex -interaction=batchmode main.tex > /dev/null 2>&1
if [ ! -s main.pdf ]; then echo "LATEX FAILED (no PDF)"; grep -n "^!" main.log | head -20; exit 1; fi
nerr=$(grep -c "^!" main.log)
nunref=$(grep -ci "undefined" main.log)
echo "latex: errors=$nerr, 'undefined' mentions=$nunref, pages=$(grep -o '([0-9]* pages' main.log | tail -1)"
cd - > /dev/null
cp -f "$B/main.pdf" article/main.pdf
cp -f "$B/main.log" article/main.log
rm -rf "$B"
[ "$nerr" -eq 0 ] || exit 1
exit 0
