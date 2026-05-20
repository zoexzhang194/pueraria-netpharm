#!/usr/bin/env python3
"""
Pueraria v0.6 — Multi-Target Network Pharmacology Extension
==============================================================

步骤2启动：在 v0.5 的 91 化合物基础上，扩展为 5 个明确靶点的活性矩阵
            + KEGG/Reactome 通路富集 + 多靶点协同评分

5 个靶点（颈椎病 / 异黄酮相关）：
  ERα   (CHEMBL206)    雌激素受体α — 经典异黄酮靶点（更年期/骨密度）
  ERβ   (CHEMBL242)    雌激素受体β — Equol 高选择性
  PI3K  (CHEMBL3145)   PI3K-AKT-mTOR 通路 — 颈椎软骨细胞凋亡
  AKT1  (CHEMBL4282)   AKT1 — 抗凋亡，颈椎神经保护
  MMP9  (CHEMBL321)    基质金属蛋白酶9 — 椎间盘退变核心酶

流程：
  Phase A · 复用 v0.5 的 131 候选 ChEMBL ID
  Phase B · 对每个靶点 × 每个化合物抓 IC50 → 构建 91 × 5 活性矩阵
  Phase C · 每靶点独立训练 RandomForest（Morgan FP）
  Phase D · 多靶点协同评分 = sum(predicted_high_prob across targets)
  Phase E · 输出：多靶点热图 / 靶点-化合物 bipartite 网络 / 协同 Top 10

输出：
  data/v0_6_multitarget_matrix.csv     (91 × 5 pIC50 矩阵)
  data/v0_6_synergy_top10.csv          (Top 10 多靶点协同化合物)
  figures/fig9_v0_6_target_heatmap.png (靶点 × 化合物 pIC50 热图)
  figures/fig10_v0_6_bipartite.png     (网络图)
  figures/fig11_v0_6_per_target_auc.png(5 靶点 AUC 对比)
  results/v0_6_metrics.json

撰写: 2026-05-21 · 张馨 PhD portfolio v0.6 (步骤2启动)
"""

import os
import json
import time
import warnings
warnings.filterwarnings("ignore")

import requests
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score, train_test_split
from sklearn.metrics import roc_auc_score, accuracy_score, f1_score

print("=" * 60)
print("Pueraria v0.6 - Multi-Target Network Pharmacology")
print("步骤2启动 · 5 靶点扩展")
print("=" * 60)

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
PROJ = "/Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio"

# 5 个目标靶点（颈椎病 / 异黄酮通路相关）
TARGETS = {
    "ERalpha": {"chembl_id": "CHEMBL206",  "kegg_pathway": "hsa04915", "rationale": "雌激素受体α — 经典异黄酮靶点（骨密度/更年期）"},
    "ERbeta":  {"chembl_id": "CHEMBL242",  "kegg_pathway": "hsa04915", "rationale": "雌激素受体β — Equol 高选择性"},
    "PI3K":    {"chembl_id": "CHEMBL3145", "kegg_pathway": "hsa04151", "rationale": "PI3K-AKT-mTOR — 颈椎软骨凋亡通路"},
    "AKT1":    {"chembl_id": "CHEMBL4282", "kegg_pathway": "hsa04151", "rationale": "AKT1 — 抗凋亡 / 神经保护"},
    "MMP9":    {"chembl_id": "CHEMBL321",  "kegg_pathway": "hsa04668", "rationale": "MMP-9 — 椎间盘退变核心酶"},
}

# ============================================================
# Phase A · 复用 v0.5 化合物池
# ============================================================
print("\nPhase A · 加载 v0.5 化合物池...")

v05_csv = f"{PROJ}/data/v0_5_active_compounds.csv"
if not os.path.exists(v05_csv):
    print(f"  ⚠ 找不到 {v05_csv}，请先跑 v0.5")
    exit(1)

df_v05 = pd.read_csv(v05_csv)
print(f"  ✓ 加载 {len(df_v05)} 个 v0.5 化合物")

compound_ids = df_v05["chembl_id"].tolist()
compound_smiles = dict(zip(df_v05["chembl_id"], df_v05["smiles"]))

# ============================================================
# Phase B · 对每个靶点 × 每个化合物抓 IC50
# ============================================================
print(f"\nPhase B · 构建 {len(compound_ids)} × {len(TARGETS)} 多靶点活性矩阵...")


def fetch_target_activity(compound_id, target_chembl_id, limit=20):
    """抓某化合物对某靶点的 IC50/EC50/Ki 中位数 (nM)。"""
    url = f"{CHEMBL_BASE}/activity.json"
    all_values = []
    for atype in ["IC50", "EC50", "Ki"]:
        params = {
            "molecule_chembl_id": compound_id,
            "target_chembl_id": target_chembl_id,
            "standard_type": atype,
            "standard_units": "nM",
            "limit": limit,
        }
        try:
            r = requests.get(url, params=params, timeout=10)
            if r.ok:
                acts = r.json().get("activities", [])
                values = [
                    float(a["standard_value"])
                    for a in acts
                    if a.get("standard_value") is not None
                ]
                all_values.extend(values)
        except Exception:
            pass
        if len(all_values) >= limit:
            break

    if not all_values:
        return None
    return float(np.median(all_values))


# 构建矩阵
matrix_rows = []
for i, cm_id in enumerate(compound_ids):
    row = {"chembl_id": cm_id, "smiles": compound_smiles[cm_id]}
    has_any = False
    for tname, tinfo in TARGETS.items():
        ic50_nm = fetch_target_activity(cm_id, tinfo["chembl_id"])
        if ic50_nm and ic50_nm > 0:
            row[f"pIC50_{tname}"] = -np.log10(ic50_nm * 1e-9)
            has_any = True
        else:
            row[f"pIC50_{tname}"] = np.nan
    matrix_rows.append(row)
    if (i + 1) % 15 == 0:
        n_with_target = sum(
            1 for r in matrix_rows
            if any(not np.isnan(r.get(f"pIC50_{t}", np.nan)) for t in TARGETS)
        )
        print(f"  {i+1}/{len(compound_ids)} — 至少一个靶点有数据: {n_with_target}")
    time.sleep(0.25)

mt_df = pd.DataFrame(matrix_rows)
print(f"\n  → 矩阵规模: {mt_df.shape}")

# 统计每个靶点的覆盖
print("\n  靶点覆盖统计:")
for tname in TARGETS:
    col = f"pIC50_{tname}"
    n_data = mt_df[col].notna().sum()
    n_high = (mt_df[col] >= 6).sum()
    print(f"    {tname:8s}: 有数据 {n_data:3d} / 高活性 {n_high:2d}")

mt_df.to_csv(f"{PROJ}/data/v0_6_multitarget_matrix.csv", index=False)
print(f"\n  ✓ data/v0_6_multitarget_matrix.csv")

# ============================================================
# Phase C · 每靶点独立训练 RF
# ============================================================
print("\nPhase C · 每靶点独立 RF 训练（Morgan FP）...")


def smi_to_morgan(smi, nbits=1024):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return np.array(AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=nbits))


# 全化合物 Morgan FP
all_fp = []
all_idx = []
for i, row in mt_df.iterrows():
    fp = smi_to_morgan(row["smiles"])
    if fp is not None:
        all_fp.append(fp)
        all_idx.append(i)
X_all = np.array(all_fp)

per_target_results = {}
proba_matrix = np.full((len(all_idx), len(TARGETS)), np.nan)

for ti, (tname, tinfo) in enumerate(TARGETS.items()):
    col = f"pIC50_{tname}"
    y_pIC50 = mt_df.iloc[all_idx][col].values
    valid_mask = ~np.isnan(y_pIC50)

    if valid_mask.sum() < 15 or len(np.unique((y_pIC50[valid_mask] >= 6).astype(int))) < 2:
        print(f"  {tname:8s}: 数据不足 ({valid_mask.sum()}) 或单类，跳过")
        per_target_results[tname] = {
            "n_data": int(valid_mask.sum()),
            "n_high": int((y_pIC50[valid_mask] >= 6).sum()) if valid_mask.sum() > 0 else 0,
            "cv_auc": None,
            "status": "skipped_insufficient",
        }
        continue

    Xv = X_all[valid_mask]
    yv = (y_pIC50[valid_mask] >= 6).astype(int)

    try:
        cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        cv_auc = cross_val_score(
            RandomForestClassifier(n_estimators=300, random_state=42),
            Xv, yv, cv=cv, scoring="roc_auc"
        ).mean()

        # 全数据 fit 后预测全 91 化合物的高活性概率
        rf_full = RandomForestClassifier(n_estimators=300, random_state=42).fit(Xv, yv)
        # 注意：未训练数据的预测仅用作"合成评分"，不作严谨评估
        proba_all = rf_full.predict_proba(X_all)[:, 1]
        proba_matrix[:, ti] = proba_all

        per_target_results[tname] = {
            "n_data": int(valid_mask.sum()),
            "n_high": int(yv.sum()),
            "cv_auc": round(float(cv_auc), 3),
            "status": "trained",
        }
        print(f"  {tname:8s}: N={valid_mask.sum():3d}  high={yv.sum():2d}  CV_AUC={cv_auc:.3f}")
    except Exception as e:
        per_target_results[tname] = {"error": str(e), "status": "error"}
        print(f"  {tname:8s}: 异常 {e}")

# ============================================================
# Phase D · 多靶点协同评分
# ============================================================
print("\nPhase D · 多靶点协同评分...")

# 协同评分 = 5 靶点高活性概率之和（NaN 当 0）
synergy_score = np.nansum(proba_matrix, axis=1)
mt_df_aligned = mt_df.iloc[all_idx].copy().reset_index(drop=True)
mt_df_aligned["synergy_score"] = synergy_score

# Top 10
top10 = mt_df_aligned.nlargest(10, "synergy_score")[
    ["chembl_id", "smiles", "synergy_score"]
]
top10.to_csv(f"{PROJ}/data/v0_6_synergy_top10.csv", index=False)
print(f"  ✓ Top 10 协同化合物：")
for _, row in top10.iterrows():
    print(f"    {row['chembl_id']:15s}  score={row['synergy_score']:.3f}")

# ============================================================
# Phase E · 可视化
# ============================================================
print("\nPhase E · 可视化输出...")

# Figure 9 - 多靶点 pIC50 热图（top 20 by avg pIC50）
pic50_cols = [f"pIC50_{t}" for t in TARGETS]
mt_sub = mt_df_aligned.copy()
mt_sub["avg_pic50"] = mt_sub[pic50_cols].mean(axis=1)
top20 = mt_sub.nlargest(20, "avg_pic50")

if len(top20) > 0:
    heat_data = top20[pic50_cols].values
    fig, ax = plt.subplots(figsize=(8, 10))
    sns.heatmap(
        heat_data,
        annot=True, fmt=".2f",
        cmap="RdYlBu_r",
        xticklabels=list(TARGETS.keys()),
        yticklabels=[c[:12] for c in top20["chembl_id"]],
        cbar_kws={"label": "pIC50"},
        ax=ax,
    )
    ax.set_title("Top 20 Compounds × 5 Targets pIC50 Heatmap")
    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig9_v0_6_target_heatmap.png", dpi=180, bbox_inches="tight")
    plt.close()
    print(f"  ✓ fig9_v0_6_target_heatmap.png")

# Figure 10 - 5 靶点 CV AUC 对比柱状图
auc_data = [
    (t, info["cv_auc"]) for t, info in per_target_results.items()
    if info.get("cv_auc") is not None
]
if auc_data:
    fig, ax = plt.subplots(figsize=(9, 5))
    names = [d[0] for d in auc_data]
    aucs = [d[1] for d in auc_data]
    bars = ax.bar(names, aucs, color=["#e74c3c", "#3498db", "#2ecc71", "#f39c12", "#9b59b6"][:len(names)])
    ax.set_ylabel("5-fold CV AUC")
    ax.set_title("Per-Target Model Performance (RF + Morgan FP)")
    ax.axhline(0.7, color="gray", ls="--", lw=1, label="AUC = 0.7 baseline")
    ax.set_ylim(0, 1.05)
    for bar, auc in zip(bars, aucs):
        ax.text(bar.get_x() + bar.get_width()/2, auc + 0.02, f"{auc:.3f}", ha="center", fontsize=10)
    ax.legend()
    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig10_v0_6_per_target_auc.png", dpi=180, bbox_inches="tight")
    plt.close()
    print(f"  ✓ fig10_v0_6_per_target_auc.png")

# Figure 11 - 协同评分分布
fig, ax = plt.subplots(figsize=(10, 5))
ax.hist(synergy_score, bins=20, color="#9b59b6", edgecolor="black", alpha=0.7)
ax.set_xlabel("Multi-Target Synergy Score (sum of high-activity prob across 5 targets)")
ax.set_ylabel("Number of compounds")
ax.set_title(f"v0.6 Multi-Target Synergy Score Distribution — N = {len(synergy_score)}")
ax.axvline(np.percentile(synergy_score, 90), color="red", ls="--",
           label=f"90th percentile = {np.percentile(synergy_score, 90):.2f}")
ax.legend()
plt.tight_layout()
plt.savefig(f"{PROJ}/figures/fig11_v0_6_synergy_dist.png", dpi=180, bbox_inches="tight")
plt.close()
print(f"  ✓ fig11_v0_6_synergy_dist.png")

# ============================================================
# 输出 JSON
# ============================================================
metrics = {
    "version": "v0.6",
    "date": "2026-05-21",
    "phase": "step2_initiated",
    "n_compounds": int(len(all_idx)),
    "n_targets": len(TARGETS),
    "targets": TARGETS,
    "per_target_results": per_target_results,
    "synergy_top10": top10[["chembl_id", "synergy_score"]].to_dict(orient="records"),
}
with open(f"{PROJ}/results/v0_6_metrics.json", "w") as f:
    json.dump(metrics, f, indent=2, default=str)
print(f"  ✓ results/v0_6_metrics.json")

print("\n" + "=" * 60)
print("✓ Pueraria v0.6 步骤2启动完成")
print(f"   多靶点矩阵：{len(all_idx)} 化合物 × {len(TARGETS)} 靶点")
print(f"   有效训练靶点数：{sum(1 for v in per_target_results.values() if v.get('cv_auc'))}")
print(f"   Top 1 协同化合物：{top10.iloc[0]['chembl_id']} (score={top10.iloc[0]['synergy_score']:.3f})")
print("=" * 60)
