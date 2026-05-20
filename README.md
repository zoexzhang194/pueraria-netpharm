# NPS PhD Portfolio · 张馨

> Natural Product Sciences research portfolio for PhD applications (Fall 2027 cycle).
> Owner: Zhang Xin (Zoe) | zoexzhang194@gmail.com | Created: 2026-05-21

## 项目结构

```
nps_phd_portfolio/
├── code/                # Python 代码
│   └── pueraria_v0_3_demo.py     # 葛根 v0.3 baseline (PubChem + RDKit + RF)
├── data/                # 抓取/处理后的数据集（CSV / Parquet）
├── figures/             # 输出图表（用于 preprint / SOP）
├── notebooks/           # Jupyter 探索性分析
├── results/             # 模型权重 / 评估报告
├── docs/                # 论文草稿 / 综述
├── setup_nps_env.sh     # 一键环境启动脚本
└── README.md            # 本文档
```

## 快速开始

### 1. 装环境（首次运行，约 10-15 分钟）

```bash
cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio
bash setup_nps_env.sh
```

### 2. 激活环境

```bash
source ~/miniforge3/bin/activate nps
```

### 3. 跑 baseline

```bash
cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio
python code/pueraria_v0_3_demo.py
```

### 4. 启动 Jupyter

```bash
jupyter lab
```

## 当前研究项目

| 项目 | 状态 | 路径 |
|---|---|---|
| Pueraria v0.3 baseline | 进行中 | `code/pueraria_v0_3_demo.py` |
| Essential Oil CNN classifier | 计划中 | `code/eo_cnn/` |
| TCM Multi-herb GNN | 计划中 | `code/tcm_gnn/` |
| LLM Literature Mining | 计划中 | `code/lit_mining/` |

## PhD 申请配套

| 文档 | 路径 |
|---|---|
| 综述① 标准化 (Khan 路线) | `../张馨_综述①_标准化与质量控制_Khan路线.docx` |
| 综述② 网络药理 + AI 启动 (Hu Ming) | `../张馨_综述②_网络药理学+AI项目启动手册.docx` |
| v6 申请清单（15 校三档）| `../张馨_v6_美国PhD最终清单_三档推荐.docx` |

## 关键依赖

- Python 3.10
- RDKit, scikit-learn, DeepChem, PyTorch
- 数据源：PubChem, ChEMBL, TCMSP, KEGG

## 学术规范

- 所有 PubChem / ChEMBL 数据需在论文中引用 DOI
- 代码 MIT License，发表时 GitHub 公开
- 商业化想法（QC SaaS / NDI 申报）单独存放，不进入学术 repo

---

_Last updated: 2026-05-21 by 张馨_
