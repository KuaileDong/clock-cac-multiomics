# 分析与结果对应

## 处理顺序

1. `download.py`和`metadata.py`获取公开资料并建立匿名供体配对。
2. `qc.py`屏蔽无效检测值，按供体筛查，保存共同CpG及基因矩阵。`modules.py`生成共同可测Hallmark集合。
3. `train.py`执行外五折、内三折。`diagnose.py`比较初始化、训练轮次、20次RNA置换及固定参数敏感性分析。
4. `validate.py`冻结模型、评价留出数据，并进行PESA分级关联。`extra.py`补充人口学对照、校准和阈值斜率检验。
5. `check.py`核对供体无重叠及乘积预测一致性。两个误差分解脚本分别分析输出分支和实测钙化分层。
6. `extract.py`提取全基因组矩阵。`rna.R`与`methyl.R`分析有无钙化、阳性程度及eQTM。`replicate.py`复核时钟位点。
7. `go.R`、`network.R`、`attrib.py`和`atac.py`完成GO、WGCNA、模型归因及开放染色质复核。
8. 两个绘图入口生成17张图，默认600 dpi，另保存SVG和PDF。

## 结果对应

| 论文内容 | 本地生成文件 |
|---|---|
| 样本与配对 | `results/qc/MESA.csv`、`PESA.csv` |
| 模型表现与配对差 | `results/prediction/metrics.csv`、`test_metrics.csv`、`contrasts.csv` |
| RNA置换 | `trajectory.csv`、`permutation.csv` |
| 分支及人群误差 | `branch_decomposition.csv`、`stratified_prediction_errors.csv` |
| 甲基化、表达与通路 | `results/molecular/EWAS_*.csv`、`RNA_*.csv`、`GSEA_*.csv`、`CAMERA_*.csv` |
| 跨队列复核 | `rep_MESA.csv`、`rep_PESA.csv`、`replicated10.csv` |
| 位点贡献与关联强度 | `IG.csv`、`model_EWAS.csv`、`importance_overlap.csv` |
| 开放染色质 | `ATAC_overlap.csv`、`ATAC_RNA.csv` |

`expected/`提供主要汇总结果，便于核对。完整EWAS等大表从原始公共资料重建，不在GitHub重复分发。

## 解释边界

- 分类概率与阳性均值相乘得到检查前的总体预测，已知阳性时评价条件均值。两类误差不能混用。
- 同向eQTM复核不等于该基因对CAC有显著作用，模型归因也不能证明因果机制。
- 对照包含相同输入的回归、早期融合、双编码器、线性旁路、后期融合与约束集成。
- 高变基因对照和通路网络的输入维数不同，不能将两者差异完全归因于算法。
- PESA评价的是不同部位病变分级的关联，不是CAC精度的外部复现。
- 发布整理只做路径迁移、格式整理和Python版本兼容修正，没有重新选择模型或改变已报告结果。
