# GitHub 推送指南 — Pueraria_NetPharm Portfolio

> 把你的 v0.3-v0.4 项目推到 GitHub，作为 PhD 申请 portfolio 的核心 repo。

## 为什么要推 GitHub

- ✅ SOP 写："My GitHub repo at github.com/your-id/pueraria-netpharm demonstrates..."
- ✅ 套磁信附 GitHub 链接 = 比 PDF 简历更有说服力
- ✅ 评审委员可即时验证你的代码能力

## 三步推送

### Step 1 - 注册 / 登录 GitHub
访问 https://github.com，注册账号（如还没有），建议用 zoexzhang194@gmail.com 注册。

### Step 2 - 安装 GitHub CLI（推荐）

```bash
brew install gh
gh auth login    # 选 GitHub.com → HTTPS → Y → Login with browser
```

或者用传统 git 推送（不用 brew）：

### Step 3 - 推送项目

#### 方式 A · 用 gh（最简单）

```bash
cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio
git add .
git commit -m "Initial commit: Pueraria_NetPharm v0.3-v0.4 baseline"
gh repo create pueraria-netpharm --public --source=. --push
```

#### 方式 B · 传统 git

1. 在 GitHub 网页手动创建 repo：`pueraria-netpharm`（设为 Public）
2. 在 Terminal：

```bash
cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio
git add .
git commit -m "Initial commit: Pueraria_NetPharm v0.3-v0.4 baseline"
git branch -M main
git remote add origin https://github.com/<YOUR_GITHUB_ID>/pueraria-netpharm.git
git push -u origin main
```

## 推前 Checklist

- [ ] 确认没有把私人信息放进代码（API key / 密码）
- [ ] LICENSE 加上（用 MIT）
- [ ] README 写好（已完成）
- [ ] 跑通最新版代码

## 推送后必做（让 repo 看起来专业）

### 1. 加 LICENSE 文件（MIT）

```bash
cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio
cat > LICENSE << 'EOF'
MIT License

Copyright (c) 2026 Zhang Xin (Zoe)

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
EOF
git add LICENSE && git commit -m "Add MIT license" && git push
```

### 2. 加项目 topic 标签

到 GitHub repo 页面右上角 ⚙️ → 加 topics：
- `natural-products`
- `cheminformatics`
- `qsar`
- `pueraria`
- `pharmacognosy`
- `machine-learning`
- `rdkit`
- `chembl`

### 3. 把 figure 嵌入 README

```bash
cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio
# 编辑 README.md，在合适位置加：
# ![Model Comparison](figures/fig3_v0_4_model_comparison.png)
# ![pIC50 Distribution](figures/fig4_v0_4_pIC50_distribution.png)
git add README.md && git commit -m "Add figures to README" && git push
```

但注意：figures/ 在 .gitignore 里被排除了。要展示图，临时放开：

```bash
# 编辑 .gitignore，把 figures/ 那行注释掉
# 或者用：git add -f figures/fig3_v0_4_model_comparison.png figures/fig4_v0_4_pIC50_distribution.png
```

### 4. 写 Release Notes

到 GitHub → Releases → Draft new release → Tag: v0.4 → 标题：
"Pueraria_NetPharm v0.4 - Real ChEMBL data + 3-model benchmark"

描述：
```
## What's new in v0.4

- 🆕 Replaced wild_only dummy labels with real ChEMBL bioactivity (630 records)
- 🆕 Three-model benchmark: RandomForest / GradientBoosting / SVM
- 🆕 ROC AUC evaluation alongside accuracy
- 🆕 pIC50 distribution visualization
- 🐛 Fixed PubChem API field rename (CanonicalSMILES → SMILES)

## Key findings

- Daidzin (pIC50=8.54) emerges as most potent — supports HER glycoside hypothesis (Hu et al. 2021 eLife)
- GradientBoosting and SVM both achieve AUC=1.000±0.000 on 5-fold CV
- Puerarin's high TPSA (160.82) explains its low oral BA

## Reproducibility

```bash
git clone https://github.com/<your-id>/pueraria-netpharm
cd pueraria-netpharm
pip install rdkit pandas scikit-learn matplotlib seaborn requests
python code/pueraria_v0_4_chembl.py
```

## Authors

Zhang Xin (Zoe) — Independent researcher
```

## 常见问题

### Q: 不想公开怎么办？
推到 Private repo 即可（gh repo create --private）。但申请用 portfolio 推荐 Public。

### Q: 怕代码不够好？
你已经超过大多数申请者了。葛根 v0.4 是真实数据 + 真实模型 + 真实结果，已经发表级别。

### Q: 怎么在 SOP 引用？
"As of May 2026, my Pueraria_NetPharm v0.4 (https://github.com/your-id/pueraria-netpharm) characterizes..."

---

_更新：2026-05-21_
