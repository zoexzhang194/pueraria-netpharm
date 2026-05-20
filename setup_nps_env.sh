#!/usr/bin/env bash
# ============================================================
# 张馨 NPS 环境一键启动脚本（Apple Silicon Mac M1/M2/M3 优化）
# 用途：自动检测+安装 Miniforge + 创建 nps 环境 + 装齐所有库
# 用法：bash setup_nps_env.sh
# 执行时间：约 10-15 分钟
# ============================================================

set -e  # 任何命令失败立即停止

echo ""
echo "============================================================"
echo "  张馨 Natural Product Sciences 环境启动"
echo "============================================================"
echo ""

# -----------------------------------------------------------------
# Step 1 - 检查 Miniforge / Conda 是否已装
# -----------------------------------------------------------------
echo "Step 1/5 · 检查 Conda..."
if command -v conda &> /dev/null; then
    echo "  ✓ Conda 已安装：$(which conda)"
    CONDA_OK=1
elif [ -f "$HOME/miniforge3/bin/conda" ]; then
    echo "  ✓ 检测到 Miniforge：$HOME/miniforge3/bin/conda"
    export PATH="$HOME/miniforge3/bin:$PATH"
    eval "$($HOME/miniforge3/bin/conda shell.bash hook)"
    CONDA_OK=1
else
    echo "  ⚠ 未检测到 Conda，准备安装 Miniforge..."
    CONDA_OK=0
fi

# -----------------------------------------------------------------
# Step 2 - 安装 Miniforge（Apple Silicon 专版）
# -----------------------------------------------------------------
if [ "$CONDA_OK" -eq 0 ]; then
    echo ""
    echo "Step 2/5 · 下载并安装 Miniforge..."
    cd /tmp
    if [ "$(uname -m)" = "arm64" ]; then
        URL="https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-arm64.sh"
    else
        URL="https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-x86_64.sh"
    fi
    curl -LO "$URL"
    bash Miniforge3-*.sh -b -p "$HOME/miniforge3"
    export PATH="$HOME/miniforge3/bin:$PATH"
    eval "$($HOME/miniforge3/bin/conda shell.bash hook)"
    echo "  ✓ Miniforge 安装完成"
else
    echo ""
    echo "Step 2/5 · 跳过 Miniforge 安装"
fi

# -----------------------------------------------------------------
# Step 3 - 创建 nps 环境
# -----------------------------------------------------------------
echo ""
echo "Step 3/5 · 创建 nps Python 环境..."
if conda env list | grep -q "^nps "; then
    echo "  ⚠ nps 环境已存在，跳过创建"
else
    conda create -n nps python=3.10 -y
    echo "  ✓ nps 环境已创建"
fi

# -----------------------------------------------------------------
# Step 4 - 装核心化学库 RDKit（用 conda 装比 pip 稳）
# -----------------------------------------------------------------
echo ""
echo "Step 4/5 · 安装 RDKit (核心化学库)..."
conda run -n nps conda install -c conda-forge rdkit -y

# -----------------------------------------------------------------
# Step 5 - 装其他 Python 库
# -----------------------------------------------------------------
echo ""
echo "Step 5/5 · 安装其他库..."
conda run -n nps pip install --quiet \
    jupyter jupyterlab \
    pandas numpy \
    scikit-learn \
    matplotlib seaborn plotly \
    requests \
    networkx \
    bioservices \
    biopython \
    tqdm

echo ""
echo "  正在装深度学习库（可能慢，请耐心等）..."
conda run -n nps pip install --quiet torch torchvision torchaudio
conda run -n nps pip install --quiet deepchem

echo ""
echo "============================================================"
echo "  ✓ 环境装好啦！"
echo "============================================================"
echo ""
echo "下一步请手动执行（每次开新 Terminal 都需要）："
echo ""
echo "    source $HOME/miniforge3/bin/activate nps"
echo "    cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6"
echo "    jupyter lab"
echo ""
echo "或者直接跑示范代码："
echo ""
echo "    source $HOME/miniforge3/bin/activate nps"
echo "    python /Users/zoesmac/WorkBuddy/2026-05-11-task-6/pueraria_v0_3_demo.py"
echo ""
