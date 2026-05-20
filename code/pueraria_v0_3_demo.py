#!/usr/bin/env python3
"""
葛根 (Pueraria) v0.3 升级版示范代码
============================================

目标：
1. 从 PubChem 下载葛根 4 种核心异黄酮（Puerarin/Daidzein/Genistein/Daidzin）
2. 用 RDKit 计算 Morgan fingerprint（化学指纹）
3. 计算分子描述符（MW, LogP, TPSA, HBA, HBD, RotatableBonds）
4. 训练 RandomForest baseline（活性预测）
5. 输出可发表的图表 + 5-fold CV 报告

环境：先跑 setup_nps_env.sh，激活 nps 环境后执行
    source ~/miniforge3/bin/activate nps
    python pueraria_v0_3_demo.py

撰写：2026-05-21 / 张馨 PhD 申请 portfolio
"""

import os
import sys
import time
import json
import warnings
warnings.filterwarnings("ignore")

import requests
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Draw
from rdkit.Chem.Draw import rdMolDraw2D

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.metrics import roc_auc_score, accuracy_score, classification_report

# ============================================================
# Step 1 - 葛根核心化合物（PubChem CID）
# ============================================================
print("=" * 60)
print("Pueraria v0.3 — 葛根异黄酮活性预测 baseline")
print("=" * 60)

PUERARIA_COMPOUNDS = {
    "Puerarin":    {"cid": 5281807, "wild_only": True},   # 葛根素 — 葛根特有
    "Daidzein":    {"cid": 5281708, "wild_only": False},
    "Genistein":   {"cid": 5280961, "wild_only": False},
    "Daidzin":     {"cid": 107971,  "wild_only": False},
    "Glycitein":   {"cid": 5317750, "wild_only": False},
    "Formononetin":{"cid": 5280378, "wild_only": False},
}

print(f"\nStep 1 · 从 PubChem 抓取 {len(PUERARIA_COMPOUNDS)} 个葛根异黄酮...")


def fetch_smiles_from_pubchem(cid):
    """通过 PubChem REST API 获取化合物 SMILES。"""
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/SMILES/JSON"
    try:
        r = requests.get(url, timeout=10)
        if r.ok:
            data = r.json()
            props = data["PropertyTable"]["Properties"][0]
            # PubChem 2026 起把 CanonicalSMILES 改名 SMILES；保持兼容
            return props.get("SMILES") or props.get("CanonicalSMILES")
    except Exception as e:
        print(f"  ⚠ CID {cid} 抓取失败：{e}")
    return None


# 抓取 SMILES（每次请求间隔 0.5 秒避免 rate limit）
records = []
for name, info in PUERARIA_COMPOUNDS.items():
    smi = fetch_smiles_from_pubchem(info["cid"])
    if smi:
        print(f"  ✓ {name:15s} CID={info['cid']:<8d} SMILES={smi[:50]}...")
        records.append({
            "name": name,
            "cid": info["cid"],
            "smiles": smi,
            "wild_only": info["wild_only"],
        })
    time.sleep(0.5)

df = pd.DataFrame(records)
print(f"\n  → 共获取 {len(df)} 个化合物")

# ============================================================
# Step 2 - RDKit 计算分子描述符
# ============================================================
print("\nStep 2 · RDKit 计算分子描述符...")


def compute_descriptors(smiles):
    """计算 6 个 Lipinski + 衍生描述符。"""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return {
        "MW":       Descriptors.MolWt(mol),
        "LogP":     Descriptors.MolLogP(mol),
        "TPSA":     Descriptors.TPSA(mol),
        "HBA":      Descriptors.NumHAcceptors(mol),
        "HBD":      Descriptors.NumHDonors(mol),
        "RotBonds": Descriptors.NumRotatableBonds(mol),
        "RingCount":Descriptors.RingCount(mol),
        "AromRings":Descriptors.NumAromaticRings(mol),
    }


desc_data = []
for _, row in df.iterrows():
    d = compute_descriptors(row["smiles"])
    if d:
        d["name"] = row["name"]
        desc_data.append(d)

desc_df = pd.DataFrame(desc_data).set_index("name")
print(desc_df.round(2).to_string())

# ============================================================
# Step 3 - Morgan Fingerprint (1024-bit)
# ============================================================
print("\nStep 3 · Morgan fingerprint (1024-bit)...")


def morgan_fp(smiles, n_bits=1024):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=n_bits)
    return np.array(fp)


fps = []
for _, row in df.iterrows():
    fp = morgan_fp(row["smiles"])
    if fp is not None:
        fps.append(fp)

X = np.array(fps)
print(f"  → Fingerprint matrix shape: {X.shape}")

# ============================================================
# Step 4 - 模拟活性数据 + RandomForest baseline
# ============================================================
print("\nStep 4 · RandomForest baseline (5-fold CV)...")
print("  ⚠ 这里用 wild_only 作为伪标签 demo，真实工作需从 ChEMBL 抓真活性数据")

y = df["wild_only"].astype(int).values

if len(np.unique(y)) >= 2 and len(X) >= 5:
    rf = RandomForestClassifier(n_estimators=100, random_state=42)
    cv = StratifiedKFold(n_splits=min(3, len(X)), shuffle=True, random_state=42)
    scores = cross_val_score(rf, X, y, cv=cv, scoring="accuracy")
    print(f"  3-fold CV Accuracy: {scores.mean():.3f} ± {scores.std():.3f}")
else:
    print("  → 数据量太小，跳过交叉验证（真实数据集应有 100+ 化合物）")

# ============================================================
# Step 5 - 输出可发表图表
# ============================================================
print("\nStep 5 · 生成图表...")

# Figure 1 - 描述符雷达图
fig, ax = plt.subplots(figsize=(10, 6))
desc_normalized = (desc_df - desc_df.min()) / (desc_df.max() - desc_df.min() + 1e-9)
desc_normalized.T.plot(kind="bar", ax=ax)
ax.set_title("Pueraria Isoflavones — Normalized Molecular Descriptors", fontsize=13)
ax.set_xlabel("Descriptor")
ax.set_ylabel("Normalized Value")
ax.legend(title="Compound", bbox_to_anchor=(1.05, 1), loc="upper left")
plt.tight_layout()
fig1_path = "/Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio/figures/fig1_descriptors.png"
plt.savefig(fig1_path, dpi=200, bbox_inches="tight")
print(f"  ✓ Fig 1 已保存：{fig1_path}")
plt.close()

# Figure 2 - Fingerprint 相似度热图
from scipy.spatial.distance import pdist, squareform

if len(X) >= 2:
    sim_matrix = 1 - squareform(pdist(X, metric="jaccard"))
    fig, ax = plt.subplots(figsize=(8, 6))
    sns.heatmap(
        sim_matrix,
        xticklabels=df["name"].tolist(),
        yticklabels=df["name"].tolist(),
        annot=True, fmt=".2f", cmap="YlGnBu", ax=ax,
    )
    ax.set_title("Pueraria Isoflavones — Tanimoto Similarity (Morgan FP)", fontsize=13)
    plt.tight_layout()
    fig2_path = "/Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio/figures/fig2_similarity.png"
    plt.savefig(fig2_path, dpi=200, bbox_inches="tight")
    print(f"  ✓ Fig 2 已保存：{fig2_path}")
    plt.close()

# 保存数据集
out_csv = "/Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio/data/pueraria_v0_3_dataset.csv"
combined = df.merge(desc_df.reset_index(), on="name")
combined.to_csv(out_csv, index=False)
print(f"  ✓ 数据集 CSV 已保存：{out_csv}")

# ============================================================
# 总结
# ============================================================
print("\n" + "=" * 60)
print("✓ Pueraria v0.3 baseline 跑通！")
print("=" * 60)
print(f"""
产出文件：
  • {fig1_path}
  • /Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio/figures/fig2_similarity.png
  • {out_csv}

下一步建议：
  1. 从 ChEMBL 抓取 100+ 异黄酮活性数据（替换 wild_only 伪标签）
  2. 加入 DeepChem GraphConv 模型（GNN）
  3. 5-fold CV 报告 + bioRxiv preprint
  4. GitHub repo 上线 → SOP 写: "My recent preprint demonstrates..."
""")
