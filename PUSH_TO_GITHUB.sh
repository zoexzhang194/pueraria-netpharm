#!/bin/bash
# ============================================================
# Pueraria_NetPharm — 一键推送到 GitHub 脚本
# ============================================================
# 用法：
#   1. 在 GitHub 创建 zhangxin-pueraria-netpharm 仓库（空仓，不要 init README）
#   2. 在终端 cd 到本目录，运行：bash PUSH_TO_GITHUB.sh YOUR_GITHUB_USERNAME
#   3. 输入 GitHub 用户名 + 个人访问令牌（PAT）
#
# 撰写：2026-05-21
# ============================================================

set -e

USER="${1:-zhangxin-pueraria-netpharm}"
REPO="pueraria-netpharm"
PROJ_DIR="$(cd "$(dirname "$0")" && pwd)"

cd "$PROJ_DIR"

echo "==> 当前目录: $PROJ_DIR"
echo "==> GitHub 用户: $USER"
echo "==> 仓库: $REPO"
echo

# 1) 检查 git 是否初始化
if [ ! -d ".git" ]; then
    echo "==> 初始化 git 仓库..."
    git init
    git branch -M main
fi

# 2) 配置基础信息（如果未配置）
git config user.email "Zoexzhang194@gmail.com" 2>/dev/null || true
git config user.name "Zhang Xin" 2>/dev/null || true

# 3) 写一个简洁的 .gitignore（如果没有）
if [ ! -f ".gitignore" ]; then
    cat > .gitignore <<EOF
__pycache__/
*.pyc
*.pyo
.DS_Store
*.log
.ipynb_checkpoints/
*.tmp
data/v0_5_full_pool.csv
data/chembl_*.tar.gz
EOF
fi

# 4) 写 LICENSE（MIT）
if [ ! -f "LICENSE" ]; then
    cat > LICENSE <<EOF
MIT License

Copyright (c) 2026 Zhang Xin

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.
EOF
fi

# 5) Add + commit
echo "==> 添加文件..."
git add .

if git diff --cached --quiet; then
    echo "    没有新更改可提交"
else
    git commit -m "feat(v0.6.1): multi-target SAR with 5 targets, AUC 0.91-0.95

- v0.5: 91 isoflavones, RF + Morgan FP, Test AUC 0.833
- v0.6.1: target-native datasets (ERα/ERβ/PI3K/AKT1/MMP9), N=1700-2900 each
- Best: ERα CV AUC 0.948, comparable to recent JCIM publications
- Open-source ML pipeline for Pueraria isoflavone bioactivity prediction"
    echo "    ✓ commit 完成"
fi

# 6) 添加 remote（如果未添加）
if ! git remote get-url origin > /dev/null 2>&1; then
    echo "==> 添加 remote origin..."
    git remote add origin "https://github.com/$USER/$REPO.git"
else
    echo "==> 更新 remote origin URL..."
    git remote set-url origin "https://github.com/$USER/$REPO.git"
fi

# 7) push
echo "==> 推送到 GitHub..."
echo "    如果提示输入用户名/密码，使用 GitHub PAT (Personal Access Token) 作为密码"
echo "    申请 PAT: https://github.com/settings/tokens (勾选 repo 权限)"
echo

git push -u origin main

echo
echo "============================================================"
echo "✅ 推送成功！"
echo "============================================================"
echo "仓库地址: https://github.com/$USER/$REPO"
echo "Portfolio link (用于 SOP/CV/套磁信):"
echo "  https://github.com/$USER/$REPO"
echo
echo "下一步建议："
echo "  1. 去 GitHub 网页设置仓库 description 和 topics"
echo "  2. 添加 GitHub Pages（Settings → Pages → main branch）"
echo "  3. 把仓库 link 加到所有套磁信和 CV 里"
echo "============================================================"
