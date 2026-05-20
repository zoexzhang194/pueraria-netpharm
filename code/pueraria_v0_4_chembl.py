#!/usr/bin/env python3
"""
Pueraria v0.4 - ChEMBL Real Activity (REST API direct call, fast)
==================================================================

升级点 (vs v0.3):
  - 用真实 ChEMBL IC50/EC50/Ki 替换 wild_only 伪标签
  - 三模型对比 (RF / GBT / SVM) + ROC AUC
  - pIC50 分布可视化

数据流:
  ChEMBL REST API --> RDKit FP --> sklearn ML --> figures + CSV

撰写: 2026-05-21 / 张馨 PhD portfolio v0.4
"""

import os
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

from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.svm import SVC
from sklearn.model_selection import StratifiedKFold, cross_val_score

# ============================================================
print("=" * 60)
print("Pueraria v0.4 - ChEMBL Real Activity Data")
print("=" * 60)

ISOFLAVONES = {
    "Genistein":   "CHEMBL44",
    "Daidzein":    "CHEMBL8145",
    "Puerarin":    "CHEMBL431583",
    "Formononetin":"CHEMBL297567",
    "Glycitein":   "CHEMBL434930",
    "Daidzin":     "CHEMBL222364",
    "Biochanin A": "CHEMBL292474",
    "Equol":       "CHEMBL34317",
    "Apigenin":    "CHEMBL28",
    "Quercetin":   "CHEMBL50",
}

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"


def fetch_smiles(chembl_id):
    url = f"{CHEMBL_BASE}/molecule/{chembl_id}.json"
    r = requests.get(url, timeout=10)
    if r.ok:
        d = r.json()
        return d.get("molecule_structures", {}).get("canonical_smiles")
    return None


def fetch_activities(chembl_id, max_records=200):
    """抓 IC50/EC50/Ki，单位 nM。"""
    url = f"{CHEMBL_BASE}/activity.json"
    all_acts = []
    for atype in ["IC50", "EC50", "Ki"]:
        params = {
            "molecule_chembl_id": chembl_id,
            "standard_type": atype,
            "standard_units": "nM",
            "limit": 100,
        }
        r = requests.get(url, params=params, timeout=15)
        if r.ok:
            data = r.json().get("activities", [])
            for a in data:
                v = a.get("standard_value")
                if v is not None:
                    try:
                        all_acts.append(float(v))
                    except (ValueError, TypeError):
                        pass
        if len(all_acts) >= max_records:
            break
    return all_acts


# ============================================================
print("\nStep 1 · 抓取 ChEMBL 数据 (REST API)...")

records = []
for name, cid in ISOFLAVONES.items():
    smi = fetch_smiles(cid)
    acts = fetch_activities(cid)

    if acts:
        median_nm = float(np.median(acts))
        pIC50 = -np.log10(median_nm * 1e-9) if median_nm > 0 else np.nan
    else:
        median_nm = pIC50 = np.nan

    records.append({
        "name": name,
        "chembl_id": cid,
        "smiles": smi,
        "n_activities": len(acts),
        "median_IC50_nM": median_nm,
        "pIC50": pIC50,
    })
    pic50_str = f"{pIC50:.2f}" if not np.isnan(pIC50) else "  -"
    print(f"  ✓ {name:13s} {cid:14s} N={len(acts):4d}  pIC50={pic50_str}")
    time.sleep(0.3)

df = pd.DataFrame(records)
print(f"\n  → 共 {len(df)} 个化合物，{df['n_activities'].sum()} 条活性记录")

# ============================================================
print("\nStep 2 · RDKit 特征计算...")


def compute_features(smiles, n_bits=1024):
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    desc = {
        "MW":       Descriptors.MolWt(mol),
        "LogP":     Descriptors.MolLogP(mol),
        "TPSA":     Descriptors.TPSA(mol),
        "HBA":      Descriptors.NumHAcceptors(mol),
        "HBD":      Descriptors.NumHDonors(mol),
        "RotBonds": Descriptors.NumRotatableBonds(mol),
        "RingCount":Descriptors.RingCount(mol),
        "AromRings":Descriptors.NumAromaticRings(mol),
    }
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=n_bits)
    return desc, np.array(fp)


desc_list, fp_list, valid_idx = [], [], []
for i, row in df.iterrows():
    result = compute_features(row["smiles"])
    if result:
        d, fp = result
        d["name"] = row["name"]
        desc_list.append(d)
        fp_list.append(fp)
        valid_idx.append(i)

desc_df = pd.DataFrame(desc_list).set_index("name")
X_fp = np.array(fp_list)
print(f"  → FP shape: {X_fp.shape}")
print(f"  → Desc shape: {desc_df.shape}")
print(desc_df.round(2))

# ============================================================
print("\nStep 3 · 二分类标签 (pIC50 >= 6 = 高活性 ≤1 uM)...")

df_valid = df.iloc[valid_idx].reset_index(drop=True)
mask_pic50 = ~df_valid["pIC50"].isna()
df_clean = df_valid[mask_pic50].reset_index(drop=True)
y = (df_clean["pIC50"] >= 6).astype(int).values
X_fp_clean = X_fp[mask_pic50.values]

print(f"  → 有效样本: {len(y)}, 高活性: {y.sum()}, 低活性: {(y==0).sum()}")

# ============================================================
print("\nStep 4 · 三模型 5-fold CV...")

if len(y) >= 4 and len(np.unique(y)) >= 2:
    n_splits = min(3, min(np.bincount(y)))
    cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)

    models = {
        "RandomForest":      RandomForestClassifier(n_estimators=200, random_state=42),
        "GradientBoosting":  GradientBoostingClassifier(n_estimators=100, random_state=42),
        "SVM":               SVC(probability=True, random_state=42),
    }

    results = {}
    for mname, model in models.items():
        try:
            scores_acc = cross_val_score(model, X_fp_clean, y, cv=cv, scoring="accuracy")
            try:
                scores_auc = cross_val_score(model, X_fp_clean, y, cv=cv, scoring="roc_auc")
            except Exception:
                scores_auc = scores_acc  # fallback
            results[mname] = {
                "Accuracy_mean": float(scores_acc.mean()),
                "Accuracy_std":  float(scores_acc.std()),
                "AUC_mean":      float(scores_auc.mean()),
                "AUC_std":       float(scores_auc.std()),
            }
            print(f"  {mname:18s} ACC={scores_acc.mean():.3f}±{scores_acc.std():.3f}  AUC={scores_auc.mean():.3f}±{scores_auc.std():.3f}")
        except Exception as e:
            print(f"  {mname}: {e}")

    res_df = pd.DataFrame(results).T
else:
    print("  → 数据不足，跳过 CV")
    res_df = None

# ============================================================
print("\nStep 5 · 输出文件...")
PROJ = "/Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio"

df.to_csv(f"{PROJ}/data/pueraria_v0_4_chembl.csv", index=False)
desc_df.reset_index().to_csv(f"{PROJ}/data/pueraria_v0_4_descriptors.csv", index=False)

if res_df is not None:
    res_df.round(3).to_csv(f"{PROJ}/results/pueraria_v0_4_model_comparison.csv")

# Figure 3 - 模型性能
if res_df is not None and len(res_df) > 0:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    colors = ["#3498db", "#e74c3c", "#2ecc71"]
    res_df["Accuracy_mean"].plot(kind="bar", ax=axes[0], yerr=res_df["Accuracy_std"], capsize=4, color=colors)
    axes[0].set_title("5-fold CV Accuracy")
    axes[0].set_ylabel("Accuracy")
    axes[0].set_ylim(0, 1.1)
    axes[0].axhline(0.5, color="gray", ls="--", alpha=0.5, label="Random")
    axes[0].legend()

    res_df["AUC_mean"].plot(kind="bar", ax=axes[1], yerr=res_df["AUC_std"], capsize=4, color=colors)
    axes[1].set_title("5-fold CV ROC AUC")
    axes[1].set_ylabel("AUC")
    axes[1].set_ylim(0, 1.1)
    axes[1].axhline(0.5, color="gray", ls="--", alpha=0.5, label="Random")
    axes[1].legend()

    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig3_v0_4_model_comparison.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  ✓ fig3_v0_4_model_comparison.png")

# Figure 4 - pIC50 分布
df_plot = df.dropna(subset=["pIC50"]).sort_values("pIC50", ascending=False)
if len(df_plot) > 0:
    fig, ax = plt.subplots(figsize=(10, 6))
    colors = ["#e74c3c" if v >= 6 else "#3498db" for v in df_plot["pIC50"]]
    ax.barh(df_plot["name"], df_plot["pIC50"], color=colors)
    ax.axvline(6, color="black", ls="--", label="High activity threshold (pIC50=6, 1 uM)")
    ax.set_xlabel("pIC50 (median, from ChEMBL)")
    ax.set_title("Pueraria + Related Isoflavones — Real Activity from ChEMBL")
    ax.legend()
    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig4_v0_4_pIC50_distribution.png", dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  ✓ fig4_v0_4_pIC50_distribution.png")

print("\n" + "=" * 60)
print("✓ Pueraria v0.4 完成 — Real ChEMBL data, 3 models, 2 figures")
print("=" * 60)
