# Pueraria_NetPharm v0.6.1 — Target-Native Multi-Target SAR

## Approach

每个靶点独立从 ChEMBL 抓全部 IC50 数据，避免 v0.6 中混合靶点池的偏倚。

## Per-Target Results

| Target | Rationale | N | High | Low | CV AUC | CV ACC | Source |
|---|---|---|---|---|---|---|---|
| ERalpha | ER-α — 异黄酮经典靶点（骨密度/更年期） | 2939 | 1712 | 1227 | 0.948 | 0.88 | all_druglike |
| ERbeta | ER-β — Equol 高选择性 | 1726 | 1001 | 725 | 0.924 | 0.871 | all_druglike |
| PI3K | PI3K — 颈椎软骨细胞凋亡 | 2858 | 1382 | 1476 | 0.912 | 0.843 | all_druglike |
| AKT1 | AKT1 — 抗凋亡/神经保护 | 2688 | 1891 | 797 | 0.933 | 0.884 | all_druglike |
| MMP9 | MMP-9 — 椎间盘退变核心酶 | 1826 | 1046 | 780 | 0.935 | 0.87 | all_druglike |
