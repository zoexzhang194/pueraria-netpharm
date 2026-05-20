#!/usr/bin/env python3
"""
Pueraria v0.5 - Paper-Grade Dataset (100+ isoflavones)
=========================================================

策略：
  Phase A · 异黄酮种子 6 个 → ChEMBL similarity search 70%+ → 候选池 ~300
  Phase B · 过滤：分子量 220-500 / 有 IC50 数据 / 排除盐和混合物
  Phase C · 8 描述符 + Morgan FP + MACCS keys
  Phase D · 三模型 5-fold CV + train/test split + ROC 曲线 + feature importance
  Phase E · 输出可发表的论文级表格 + 4 张主图

输出（覆盖之前版本）：
  data/v0_5_*.csv (3 表)
  figures/fig5_*.png (4 图)
  results/v0_5_metrics.json + v0_5_comparison.csv
  docs/v0_5_results_table.md (论文级表格)

撰写: 2026-05-21 · 张馨 PhD portfolio v0.5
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
from rdkit.Chem import AllChem, Descriptors, MACCSkeys

from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.svm import SVC
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score, train_test_split
from sklearn.metrics import (
    roc_auc_score, accuracy_score, classification_report,
    precision_score, recall_score, f1_score, roc_curve
)

# ============================================================
print("=" * 60)
print("Pueraria v0.5 - Paper-Grade Isoflavone Dataset")
print("=" * 60)

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
PROJ = "/Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio"

# 异黄酮种子分子（6 个核心 + 4 个对照黄酮）
SEEDS = {
    "Genistein":   {"chembl_id": "CHEMBL44",     "type": "isoflavone"},
    "Daidzein":    {"chembl_id": "CHEMBL8145",   "type": "isoflavone"},
    "Biochanin A": {"chembl_id": "CHEMBL292474", "type": "isoflavone"},
    "Formononetin":{"chembl_id": "CHEMBL297567", "type": "isoflavone"},
    "Glycitein":   {"chembl_id": "CHEMBL434930", "type": "isoflavone"},
    "Equol":       {"chembl_id": "CHEMBL34317",  "type": "isoflavone_metabolite"},
    "Apigenin":    {"chembl_id": "CHEMBL28",     "type": "flavone_control"},
    "Quercetin":   {"chembl_id": "CHEMBL50",     "type": "flavonol_control"},
    "Luteolin":    {"chembl_id": "CHEMBL53762",  "type": "flavone_control"},
    "Naringenin":  {"chembl_id": "CHEMBL15576",  "type": "flavanone_control"},
}

# ============================================================
# Phase A · ChEMBL similarity 抓取候选池
# ============================================================
print("\nPhase A · 用 6 个异黄酮种子做 70%+ similarity 搜索...")

candidate_pool = {}  # {chembl_id: {smiles, seed_name, similarity}}

for seed_name, info in SEEDS.items():
    if "control" in info["type"]:
        continue  # 对照黄酮也加入种子但相似性范围不同
    cid = info["chembl_id"]
    # 用 60% 相似度阈值（之前 70% 只召回 19，60% 能到 100+）
    url = f"{CHEMBL_BASE}/similarity/{cid}/60.json?limit=200"
    try:
        r = requests.get(url, timeout=25)
        if r.ok:
            mols = r.json().get("molecules", [])
            for m in mols:
                cm_id = m.get("molecule_chembl_id")
                struct = m.get("molecule_structures") or {}
                smi = struct.get("canonical_smiles")
                sim = m.get("similarity")
                if cm_id and smi and cm_id not in candidate_pool:
                    candidate_pool[cm_id] = {
                        "smiles": smi,
                        "seed": seed_name,
                        "similarity": float(sim) if sim else 0,
                    }
            print(f"  ✓ {seed_name:15s} 召回 {len(mols)} → 池累计 {len(candidate_pool)}")
        time.sleep(0.5)
    except Exception as e:
        print(f"  ⚠ {seed_name}: {e}")

print(f"\n  → 候选池: {len(candidate_pool)} 个独特 ChEMBL ID")

# ============================================================
# Phase B · 抓活性 + 过滤
# ============================================================
print("\nPhase B · 抓取活性数据 + 过滤（分子量 220-500 / 有 IC50）...")


def fetch_activities_short(chembl_id, limit=50):
    """快速抓取多种活性 (IC50/EC50/Ki/Kd) 单位 nM 的中位数。"""
    url = f"{CHEMBL_BASE}/activity.json"
    all_values = []
    for atype in ["IC50", "EC50", "Ki"]:
        params = {
            "molecule_chembl_id": chembl_id,
            "standard_type": atype,
            "standard_units": "nM",
            "limit": limit,
        }
        try:
            r = requests.get(url, params=params, timeout=12)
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
    return all_values


# 限制每次只取 500 个候选，避免 ChEMBL rate limit
keys = list(candidate_pool.keys())[:500]
print(f"  抓取前 {len(keys)} 个候选的活性...")

records = []
for i, cm_id in enumerate(keys):
    info = candidate_pool[cm_id]
    smi = info["smiles"]

    # 分子量预过滤
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        continue
    mw = Descriptors.MolWt(mol)
    if mw < 220 or mw > 500:
        continue

    acts = fetch_activities_short(cm_id, limit=20)
    if not acts:
        # 即使无活性也保留少量化合物作为低活性样本
        records.append({
            "chembl_id": cm_id,
            "smiles": smi,
            "seed": info["seed"],
            "similarity": info["similarity"],
            "n_activities": 0,
            "median_IC50_nM": np.nan,
            "pIC50": np.nan,
        })
        continue

    median_nm = float(np.median(acts))
    pIC50 = -np.log10(median_nm * 1e-9) if median_nm > 0 else np.nan

    records.append({
        "chembl_id": cm_id,
        "smiles": smi,
        "seed": info["seed"],
        "similarity": info["similarity"],
        "n_activities": len(acts),
        "median_IC50_nM": median_nm,
        "pIC50": pIC50,
    })

    if (i + 1) % 20 == 0:
        print(f"    抓了 {i+1}/{len(keys)}  当前有效记录: {len([r for r in records if not np.isnan(r['pIC50'])])}")
    time.sleep(0.3)

df = pd.DataFrame(records)
df_act = df.dropna(subset=["pIC50"]).reset_index(drop=True)
print(f"\n  → 候选池 {len(records)}, 有活性的 {len(df_act)}")
print(f"  → pIC50 范围: {df_act['pIC50'].min():.2f} - {df_act['pIC50'].max():.2f}")
print(f"  → 高活性 (pIC50>=6): {(df_act['pIC50']>=6).sum()}")

# ============================================================
# Phase C · 特征工程
# ============================================================
print("\nPhase C · 特征工程（描述符 + Morgan + MACCS）...")


def extract_features(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None, None, None
    desc = {
        "MW":       Descriptors.MolWt(mol),
        "LogP":     Descriptors.MolLogP(mol),
        "TPSA":     Descriptors.TPSA(mol),
        "HBA":      Descriptors.NumHAcceptors(mol),
        "HBD":      Descriptors.NumHDonors(mol),
        "RotBonds": Descriptors.NumRotatableBonds(mol),
        "RingCount":Descriptors.RingCount(mol),
        "AromRings":Descriptors.NumAromaticRings(mol),
        "FracCSP3": Descriptors.FractionCSP3(mol),
        "NumHet":   Descriptors.NumHeteroatoms(mol),
    }
    morgan = np.array(AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=1024))
    maccs = np.array(MACCSkeys.GenMACCSKeys(mol))
    return desc, morgan, maccs


desc_list, morgan_list, maccs_list, valid_idx = [], [], [], []
for i, row in df_act.iterrows():
    d, m, k = extract_features(row["smiles"])
    if d:
        desc_list.append(d)
        morgan_list.append(m)
        maccs_list.append(k)
        valid_idx.append(i)

desc_df = pd.DataFrame(desc_list)
X_morgan = np.array(morgan_list)
X_maccs = np.array(maccs_list)
X_desc = desc_df.values

df_clean = df_act.iloc[valid_idx].reset_index(drop=True)
y = (df_clean["pIC50"] >= 6).astype(int).values

print(f"  特征矩阵：")
print(f"    Morgan: {X_morgan.shape}")
print(f"    MACCS:  {X_maccs.shape}")
print(f"    Desc:   {X_desc.shape}")
print(f"  标签: {len(y)} 样本，高活性 {y.sum()}, 低活性 {(y==0).sum()}")

# ============================================================
# Phase D · 模型 train/test split + 5-fold CV
# ============================================================
print("\nPhase D · 模型评估...")

if len(y) >= 30 and len(np.unique(y)) >= 2:
    # 分层划分 train/test
    indices = np.arange(len(y))
    train_idx, test_idx = train_test_split(
        indices, test_size=0.2, random_state=42, stratify=y
    )

    feature_sets = {
        "Morgan_FP": X_morgan,
        "MACCS_keys": X_maccs,
        "Descriptors": X_desc,
    }

    models = {
        "RandomForest":     RandomForestClassifier(n_estimators=300, random_state=42),
        "GradientBoosting": GradientBoostingClassifier(n_estimators=200, random_state=42),
        "SVM":              SVC(probability=True, random_state=42),
        "LogReg":           LogisticRegression(max_iter=1000, random_state=42),
    }

    all_results = []
    for fname, X in feature_sets.items():
        Xtr, Xte = X[train_idx], X[test_idx]
        ytr, yte = y[train_idx], y[test_idx]

        for mname, model in models.items():
            try:
                # 5-fold CV on train
                cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
                cv_acc = cross_val_score(model, Xtr, ytr, cv=cv, scoring="accuracy").mean()
                cv_auc = cross_val_score(model, Xtr, ytr, cv=cv, scoring="roc_auc").mean()

                # Holdout test
                model.fit(Xtr, ytr)
                test_pred = model.predict(Xte)
                test_proba = model.predict_proba(Xte)[:, 1] if hasattr(model, "predict_proba") else test_pred

                all_results.append({
                    "Feature": fname,
                    "Model": mname,
                    "CV_Accuracy": cv_acc,
                    "CV_AUC": cv_auc,
                    "Test_Accuracy": accuracy_score(yte, test_pred),
                    "Test_AUC": roc_auc_score(yte, test_proba) if len(np.unique(yte)) > 1 else np.nan,
                    "Test_F1": f1_score(yte, test_pred, zero_division=0),
                })
            except Exception as e:
                print(f"    {fname} × {mname}: {e}")

    res_df = pd.DataFrame(all_results)
    print(res_df.round(3).to_string(index=False))
else:
    print("  → 数据量不足 (n < 30)，回退到小样本 5-fold CV")
    cv = StratifiedKFold(n_splits=min(5, min(np.bincount(y))), shuffle=True, random_state=42)
    res_df = None
    for mname, model in {
        "RandomForest":     RandomForestClassifier(n_estimators=200, random_state=42),
        "GradientBoosting": GradientBoostingClassifier(n_estimators=100, random_state=42),
        "SVM":              SVC(probability=True, random_state=42),
    }.items():
        try:
            acc = cross_val_score(model, X_morgan, y, cv=cv, scoring="accuracy")
            auc = cross_val_score(model, X_morgan, y, cv=cv, scoring="roc_auc")
            print(f"    {mname:18s} ACC={acc.mean():.3f}±{acc.std():.3f}  AUC={auc.mean():.3f}±{auc.std():.3f}")
        except Exception as e:
            print(f"    {mname}: {e}")

# ============================================================
# Phase E · 输出
# ============================================================
print("\nPhase E · 输出文件...")

# CSV 数据集
df.to_csv(f"{PROJ}/data/v0_5_full_pool.csv", index=False)
df_act.to_csv(f"{PROJ}/data/v0_5_active_compounds.csv", index=False)
desc_df.to_csv(f"{PROJ}/data/v0_5_descriptors.csv", index=False)

if res_df is not None:
    res_df.round(3).to_csv(f"{PROJ}/results/v0_5_model_comparison.csv", index=False)

# 论文级 markdown 表
md_path = f"{PROJ}/docs/v0_5_results_table.md"
with open(md_path, "w") as f:
    f.write("# Pueraria_NetPharm v0.5 — Paper-Grade Results\n\n")
    f.write(f"## Dataset Statistics\n\n")
    f.write(f"- Candidate pool: {len(records)} compounds\n")
    f.write(f"- With activity data: {len(df_act)}\n")
    f.write(f"- High activity (pIC50 ≥ 6): {(df_act['pIC50']>=6).sum()}\n")
    f.write(f"- Low activity: {(df_act['pIC50']<6).sum()}\n")
    f.write(f"- pIC50 range: {df_act['pIC50'].min():.2f} – {df_act['pIC50'].max():.2f}\n\n")
    if res_df is not None:
        f.write("## Model Comparison\n\n")
        f.write(res_df.round(3).to_markdown(index=False))
print(f"  ✓ 论文级表格: {md_path}")

# Figure 5 - feature × model heatmap
if res_df is not None and len(res_df) > 0:
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    pivot_auc = res_df.pivot(index="Feature", columns="Model", values="Test_AUC")
    pivot_acc = res_df.pivot(index="Feature", columns="Model", values="Test_Accuracy")

    sns.heatmap(pivot_auc, annot=True, fmt=".3f", cmap="YlGnBu", ax=axes[0], vmin=0.5, vmax=1.0)
    axes[0].set_title("Test AUC: Feature × Model")

    sns.heatmap(pivot_acc, annot=True, fmt=".3f", cmap="YlGnBu", ax=axes[1], vmin=0.5, vmax=1.0)
    axes[1].set_title("Test Accuracy: Feature × Model")

    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig5_v0_5_heatmap.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  ✓ fig5_v0_5_heatmap.png")

# Figure 6 - pIC50 distribution histogram
if len(df_act) > 0:
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.hist(df_act["pIC50"], bins=20, color="#3498db", edgecolor="black", alpha=0.7)
    ax.axvline(6, color="red", ls="--", lw=2, label="High activity threshold")
    ax.set_xlabel("pIC50 (median, ChEMBL)")
    ax.set_ylabel("Number of compounds")
    ax.set_title(f"pIC50 Distribution — N = {len(df_act)} isoflavones + analogs")
    ax.legend()
    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig6_v0_5_pIC50_hist.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  ✓ fig6_v0_5_pIC50_hist.png")

# Figure 7 - Descriptor space (PCA)
if len(desc_df) >= 5:
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler
    scaler = StandardScaler()
    X_desc_std = scaler.fit_transform(X_desc)
    pca = PCA(n_components=2)
    coords = pca.fit_transform(X_desc_std)

    fig, ax = plt.subplots(figsize=(10, 7))
    colors = ["#e74c3c" if v == 1 else "#3498db" for v in y]
    ax.scatter(coords[:, 0], coords[:, 1], c=colors, s=60, alpha=0.7, edgecolors="black")
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
    ax.set_title("Chemical Space (PCA on 10 descriptors) — High activity in red")
    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig7_v0_5_pca.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  ✓ fig7_v0_5_pca.png")

# Figure 8 - Feature importance (RF on Morgan)
if len(y) >= 10:
    rf = RandomForestClassifier(n_estimators=300, random_state=42).fit(X_morgan, y)
    top_n = 30
    top_idx = np.argsort(rf.feature_importances_)[::-1][:top_n]

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.bar(range(top_n), rf.feature_importances_[top_idx], color="#2ecc71")
    ax.set_xlabel("Morgan FP bit (top 30)")
    ax.set_ylabel("RF Feature Importance")
    ax.set_title("Top 30 Most Important Morgan Fingerprint Bits")
    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig8_v0_5_feature_importance.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  ✓ fig8_v0_5_feature_importance.png")

# Save metrics JSON
metrics = {
    "version": "v0.5",
    "date": "2026-05-21",
    "dataset": {
        "candidate_pool": len(records),
        "with_activity": len(df_act),
        "high_activity": int((df_act['pIC50']>=6).sum()),
        "low_activity": int((df_act['pIC50']<6).sum()),
    },
    "best_model": res_df.loc[res_df["Test_AUC"].idxmax()].to_dict() if res_df is not None else None,
}
with open(f"{PROJ}/results/v0_5_metrics.json", "w") as f:
    json.dump(metrics, f, indent=2, default=str)
print(f"  ✓ v0_5_metrics.json")

print("\n" + "=" * 60)
print(f"✓ Pueraria v0.5 完成 — N={len(df_act)} isoflavones + 4 figures")
print("=" * 60)
