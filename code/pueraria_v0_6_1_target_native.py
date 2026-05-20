#!/usr/bin/env python3
"""
Pueraria v0.6.1 — Target-Native Datasets
==========================================

v0.6 发现：v0.5 池(N=91)在 5 个具体靶点上覆盖几乎为 0（ERα=3，PI3K=0）
            说明 v0.5 用的是"混合靶点 IC50"，不是单一靶点的真实活性
            必须扩展为「每个靶点独立的、足够大的数据集」

v0.6.1 策略：
  - 不再限定 v0.5 池
  - 对每个靶点直接抓 ChEMBL 全部 IC50 记录
  - 过滤：分子量 220-500（类药范围）+ 含异黄酮/黄酮骨架（SMARTS 匹配）
  - 每靶点独立训练，避免污染
  - 输出 5 个独立 SAR 模型 + 通用模式分析

撰写: 2026-05-21 · 张馨 PhD portfolio v0.6.1
"""

import os, sys, json, time, warnings
warnings.filterwarnings("ignore")
sys.stdout.reconfigure(line_buffering=True)

import requests
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score

print("=" * 60, flush=True)
print("Pueraria v0.6.1 — Target-Native SAR", flush=True)
print("=" * 60, flush=True)

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
PROJ = "/Users/zoesmac/WorkBuddy/2026-05-11-task-6/nps_phd_portfolio"

TARGETS = {
    "ERalpha": {"chembl_id": "CHEMBL206",  "rationale": "ER-α — 异黄酮经典靶点（骨密度/更年期）"},
    "ERbeta":  {"chembl_id": "CHEMBL242",  "rationale": "ER-β — Equol 高选择性"},
    "PI3K":    {"chembl_id": "CHEMBL3145", "rationale": "PI3K — 颈椎软骨细胞凋亡"},
    "AKT1":    {"chembl_id": "CHEMBL4282", "rationale": "AKT1 — 抗凋亡/神经保护"},
    "MMP9":    {"chembl_id": "CHEMBL321",  "rationale": "MMP-9 — 椎间盘退变核心酶"},
}

# 异黄酮/黄酮骨架 SMARTS（用于过滤"类葛根"化合物）
ISOFLAVONE_SMARTS = "c1cc2c(cc1)OC=C(C2=O)c1ccccc1"  # 异黄酮基本骨架
FLAVONE_SMARTS = "c1cc(-c2cc(=O)c3ccccc3o2)ccc1"     # 黄酮基本骨架
patt_iso = Chem.MolFromSmarts(ISOFLAVONE_SMARTS)
patt_flav = Chem.MolFromSmarts(FLAVONE_SMARTS)


def smi_to_morgan(smi, nbits=1024):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return np.array(AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=nbits))


def is_flavonoid_like(smi):
    """检查是否含异黄酮或黄酮骨架"""
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return False
    return mol.HasSubstructMatch(patt_iso) or mol.HasSubstructMatch(patt_flav)


def in_druglike_mw(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return False
    mw = Descriptors.MolWt(mol)
    return 220 <= mw <= 500


# ============================================================
# Phase A · 每靶点独立抓取全部 IC50
# ============================================================
print("\n[A] 按靶点抓全部 IC50（每靶点一次）...", flush=True)

target_datasets = {}

for tname, tinfo in TARGETS.items():
    tid = tinfo["chembl_id"]
    print(f"\n  抓 {tname} ({tid})...", flush=True)

    all_records = []
    offset = 0
    while True:
        url = f"{CHEMBL_BASE}/activity.json"
        params = {
            "target_chembl_id": tid,
            "standard_type": "IC50",
            "standard_units": "nM",
            "limit": 1000,
            "offset": offset,
        }
        try:
            r = requests.get(url, params=params, timeout=30)
            if not r.ok:
                break
            data = r.json()
            acts = data.get("activities", [])
            if not acts:
                break
            for a in acts:
                cid = a.get("molecule_chembl_id")
                val = a.get("standard_value")
                struct = a.get("canonical_smiles")
                if cid and val and struct:
                    try:
                        all_records.append({"chembl_id": cid, "smiles": struct, "ic50_nm": float(val)})
                    except (ValueError, TypeError):
                        pass
            page_meta = data.get("page_meta", {})
            total = page_meta.get("total_count", 0)
            if offset + 1000 >= total:
                break
            offset += 1000
            if offset > 15000:
                break
        except Exception as e:
            print(f"    异常: {e}", flush=True)
            break
        time.sleep(0.3)

    df = pd.DataFrame(all_records)
    if len(df) == 0:
        print(f"    ⚠ 无数据", flush=True)
        target_datasets[tname] = pd.DataFrame()
        continue

    # 同 chembl_id 取中位数
    df = df.groupby(["chembl_id", "smiles"], as_index=False)["ic50_nm"].median()
    df = df[df["ic50_nm"] > 0]
    df["pIC50"] = -np.log10(df["ic50_nm"] * 1e-9)

    # 过滤：类药 MW + 黄酮骨架（注意：MMP9/PI3K 可能黄酮匹配少，先不强制）
    df["druglike"] = df["smiles"].apply(in_druglike_mw)
    df["flavonoid_like"] = df["smiles"].apply(is_flavonoid_like)

    print(f"    总记录 {len(all_records)} → 去重化合物 {len(df)}", flush=True)
    print(f"    类药 MW: {df['druglike'].sum()}, 黄酮骨架: {df['flavonoid_like'].sum()}", flush=True)

    # 优先黄酮骨架；如果不够 30 则放开到全类药
    df_flav = df[df["flavonoid_like"] & df["druglike"]].reset_index(drop=True)
    if len(df_flav) < 30:
        df_flav = df[df["druglike"]].reset_index(drop=True)
        df_flav["data_source"] = "all_druglike"
        print(f"    黄酮不足，回退到全类药: {len(df_flav)}", flush=True)
    else:
        df_flav["data_source"] = "flavonoid_only"

    target_datasets[tname] = df_flav
    df_flav.to_csv(f"{PROJ}/data/v0_6_1_{tname}_dataset.csv", index=False)
    print(f"    ✓ 保存 data/v0_6_1_{tname}_dataset.csv (N={len(df_flav)})", flush=True)


# ============================================================
# Phase B · 每靶点独立训练 RF + 5-fold CV
# ============================================================
print("\n[B] 每靶点训练 RF + 5-fold CV...", flush=True)

per_target_results = {}
for tname, df in target_datasets.items():
    if len(df) < 30:
        per_target_results[tname] = {
            "n": len(df),
            "status": f"skipped (n={len(df)} < 30)",
        }
        print(f"  {tname:8s}: 跳过（n={len(df)} < 30）", flush=True)
        continue

    # 特征
    fps = [smi_to_morgan(s) for s in df["smiles"]]
    valid = [(i, f) for i, f in enumerate(fps) if f is not None]
    Xv = np.array([f for _, f in valid])
    pIC50_v = df["pIC50"].values[[i for i, _ in valid]]
    yv = (pIC50_v >= 6).astype(int)

    n_high = int(yv.sum())
    n_low = int((1 - yv).sum())

    if n_high < 5 or n_low < 5:
        per_target_results[tname] = {
            "n": len(yv),
            "n_high": n_high,
            "n_low": n_low,
            "status": f"class imbalance (h={n_high}, l={n_low})",
        }
        print(f"  {tname:8s}: 类不平衡 (high={n_high}, low={n_low})", flush=True)
        continue

    try:
        cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        cv_auc = cross_val_score(
            RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=-1),
            Xv, yv, cv=cv, scoring="roc_auc"
        ).mean()
        cv_acc = cross_val_score(
            RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=-1),
            Xv, yv, cv=cv, scoring="accuracy"
        ).mean()

        per_target_results[tname] = {
            "n": int(len(yv)),
            "n_high": n_high,
            "n_low": n_low,
            "cv_auc": round(float(cv_auc), 3),
            "cv_acc": round(float(cv_acc), 3),
            "data_source": df["data_source"].iloc[0],
            "status": "trained",
        }
        print(f"  {tname:8s}: N={len(yv):4d}  high={n_high:3d}  low={n_low:3d}  CV_AUC={cv_auc:.3f}  ACC={cv_acc:.3f}", flush=True)
    except Exception as e:
        per_target_results[tname] = {"error": str(e), "status": "error"}
        print(f"  {tname:8s}: 异常 {e}", flush=True)


# ============================================================
# Phase C · 可视化
# ============================================================
print("\n[C] 可视化...", flush=True)

# Fig 10 - per-target AUC
aucs = [(t, info.get("cv_auc"), info.get("n", 0))
        for t, info in per_target_results.items() if info.get("cv_auc")]
if aucs:
    fig, ax = plt.subplots(figsize=(10, 5))
    names = [a[0] for a in aucs]
    vals = [a[1] for a in aucs]
    ns = [a[2] for a in aucs]
    colors = ["#e74c3c", "#3498db", "#2ecc71", "#f39c12", "#9b59b6"][:len(names)]
    bars = ax.bar(names, vals, color=colors)
    ax.set_ylabel("5-fold CV AUC")
    ax.set_title("v0.6.1 Per-Target Model Performance (RF + Morgan FP)")
    ax.axhline(0.7, color="gray", ls="--", lw=1, label="AUC = 0.7 baseline")
    ax.set_ylim(0, 1.05)
    for bar, auc, n in zip(bars, vals, ns):
        ax.text(bar.get_x() + bar.get_width()/2, auc + 0.02,
                f"{auc:.3f}\n(N={n})", ha="center", fontsize=9)
    ax.legend()
    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig10_v0_6_1_per_target_auc.png", dpi=180, bbox_inches="tight")
    plt.close()
    print("    ✓ fig10_v0_6_1_per_target_auc.png", flush=True)

# Fig 12 - per-target N + high/low bar
fig, axes = plt.subplots(1, 2, figsize=(14, 5))
trained = [(t, info) for t, info in per_target_results.items() if info.get("cv_auc")]
if trained:
    tnames = [t for t, _ in trained]
    ns = [i["n"] for _, i in trained]
    highs = [i["n_high"] for _, i in trained]
    lows = [i["n_low"] for _, i in trained]

    axes[0].bar(tnames, ns, color="#3498db")
    axes[0].set_title("Dataset Size per Target")
    axes[0].set_ylabel("N compounds")
    for i, n in enumerate(ns):
        axes[0].text(i, n + max(ns)*0.02, str(n), ha="center")

    x = np.arange(len(tnames))
    width = 0.35
    axes[1].bar(x - width/2, highs, width, label="High activity (pIC50≥6)", color="#e74c3c")
    axes[1].bar(x + width/2, lows, width, label="Low activity", color="#95a5a6")
    axes[1].set_xticks(x); axes[1].set_xticklabels(tnames)
    axes[1].set_title("Activity Class Distribution per Target")
    axes[1].set_ylabel("N compounds")
    axes[1].legend()

    plt.tight_layout()
    plt.savefig(f"{PROJ}/figures/fig12_v0_6_1_dataset_summary.png", dpi=180, bbox_inches="tight")
    plt.close()
    print("    ✓ fig12_v0_6_1_dataset_summary.png", flush=True)

# JSON
metrics = {
    "version": "v0.6.1_target_native",
    "date": "2026-05-21",
    "approach": "每个靶点独立从 ChEMBL 抓全部 IC50，避免 v0.6 混合靶点污染",
    "targets": {k: v["rationale"] for k, v in TARGETS.items()},
    "per_target_results": per_target_results,
}
with open(f"{PROJ}/results/v0_6_1_metrics.json", "w") as f:
    json.dump(metrics, f, indent=2, default=str)
print(f"    ✓ results/v0_6_1_metrics.json", flush=True)

# Markdown 表
md = f"{PROJ}/docs/v0_6_1_results_table.md"
with open(md, "w") as f:
    f.write("# Pueraria_NetPharm v0.6.1 — Target-Native Multi-Target SAR\n\n")
    f.write("## Approach\n\n")
    f.write("每个靶点独立从 ChEMBL 抓全部 IC50 数据，避免 v0.6 中混合靶点池的偏倚。\n\n")
    f.write("## Per-Target Results\n\n")
    f.write("| Target | Rationale | N | High | Low | CV AUC | CV ACC | Source |\n")
    f.write("|---|---|---|---|---|---|---|---|\n")
    for tname, info in per_target_results.items():
        rat = TARGETS[tname]["rationale"]
        n = info.get("n", "—")
        h = info.get("n_high", "—")
        l = info.get("n_low", "—")
        auc = info.get("cv_auc", "—") if info.get("cv_auc") else info.get("status", "—")
        acc = info.get("cv_acc", "—")
        src = info.get("data_source", "—")
        f.write(f"| {tname} | {rat} | {n} | {h} | {l} | {auc} | {acc} | {src} |\n")
print(f"    ✓ docs/v0_6_1_results_table.md", flush=True)

print("\n" + "=" * 60, flush=True)
print(f"✓ v0.6.1 完成", flush=True)
trained_count = sum(1 for v in per_target_results.values() if v.get("cv_auc"))
print(f"  成功训练靶点数: {trained_count}/{len(TARGETS)}", flush=True)
if trained_count > 0:
    best = max([(t, i["cv_auc"]) for t, i in per_target_results.items() if i.get("cv_auc")],
               key=lambda x: x[1])
    print(f"  最佳: {best[0]} CV AUC = {best[1]}", flush=True)
print("=" * 60, flush=True)
