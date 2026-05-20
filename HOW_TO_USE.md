# 怎么用本项目（每天 / 每次开机操作指南）

> 项目位置：`/Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio`

## ✅ 当前已就绪

环境已经装好啦：
- ✅ Python 3.13.12（受管理）
- ✅ RDKit 2026.03.2
- ✅ pandas / scikit-learn / matplotlib / seaborn
- ✅ networkx / biopython / bioservices / requests / tqdm

葛根 v0.3 baseline 已跑通，产出：
- ✅ `figures/fig1_descriptors.png` — 6 个异黄酮分子描述符对比
- ✅ `figures/fig2_similarity.png` — Tanimoto 相似度矩阵
- ✅ `data/pueraria_v0_3_dataset.csv` — 完整数据集
- ✅ `results/baseline_run_2026-05-21.log` — 运行日志

## 🚀 每次怎么跑代码

### 方式 A · 跑 Python 脚本

```bash
cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio
/Users/zoesmac/.workbuddy/binaries/python/envs/default/bin/python code/pueraria_v0_3_demo.py
```

### 方式 B · 用 alias 简化（推荐）

把这一行加到你的 `~/.zshrc`：

```bash
alias nps='/Users/zoesmac/.workbuddy/binaries/python/envs/default/bin/python'
```

然后：
```bash
source ~/.zshrc
cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio
nps code/pueraria_v0_3_demo.py
```

### 方式 C · 启动 Jupyter Lab（交互式开发）

```bash
/Users/zoesmac/.workbuddy/binaries/python/envs/default/bin/jupyter lab
```

在浏览器里打开后，导航到 `notebooks/` 目录新建 `.ipynb` 文件即可。

## 📦 装新库

```bash
/Users/zoesmac/.workbuddy/binaries/python/envs/default/bin/pip install <package>
```

例如要装 deepchem：

```bash
/Users/zoesmac/.workbuddy/binaries/python/envs/default/bin/pip install deepchem
```

## 🔄 下一步建议（按周）

### Week 1（本周）
- [x] ✅ 装环境 + RDKit
- [x] ✅ 跑通 v0.3 baseline
- [ ] 把 v0.3 push 到 GitHub（私有 repo）
- [ ] 注册 Google Colab + 跑同一份代码看是否一致

### Week 2
- [ ] 从 ChEMBL 抓 100+ 异黄酮活性数据（替换伪标签）
- [ ] 改进 5-fold CV 输出
- [ ] 写一个 Jupyter notebook 把 demo 改成可交互

### Week 3-4
- [ ] 装 DeepChem + GraphConv 模型
- [ ] 训练 GNN baseline
- [ ] 对比 RandomForest vs GNN 的性能

### Week 5-6
- [ ] 写论文初稿（v0.3 → v0.4 论文版）
- [ ] 投 bioRxiv preprint

## 🐛 常见问题

### Q: 报错 "MorganGenerator deprecation warning"
不用管，这是 RDKit 新版本的提示，不影响结果。如果要消除可以用：
```python
from rdkit.Chem import rdFingerprintGenerator
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
fp = gen.GetFingerprint(mol)
```

### Q: 想用 Conda 环境怎么办？
当前用的是受管理 Python venv（`~/.workbuddy/binaries/python/envs/default/`），效果一样。
如果以后想用 Conda，直接在自己开的 Terminal 跑 `bash setup_nps_env.sh`（在外部网络环境会成功）。

### Q: 怎么把项目推到 GitHub？
```bash
cd /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio
gh repo create nps-phd-portfolio --private
git push -u origin main
```

---

_更新：2026-05-21 / by AI 助手_
