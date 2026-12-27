# 数据来源与获取

| 用途 | GEO编号 | 材料 |
|---|---|---|
| 主分析RNA | GSE56045 | MESA分选单核细胞表达芯片 |
| 主分析甲基化 | GSE56046 | MESA单核细胞450K甲基化M值及检测P值 |
| 留出供体清单 | GSE56581 | 仅用CD4样本的供体编号定义留出，不将CD4矩阵输入模型 |
| 外部甲基化 | GSE220622 | PESA全血甲基化 |
| 外部RNA | GSE221615 | PESA全血标准化表达 |
| 染色质复核 | GSE193140、GSE193141 | PBMC开放染色质与RNA计数 |

下载地址和已核对文件的SHA256见`manifest.csv`。文件应下载到`data/raw/`，平台注释与基因集下载到`data/annotations/`。`python scripts/download.py`自动建立这些文件。

GEO主页格式为`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56046`，替换编号即可查阅各数据集说明。

Horvath、Hannum和PhenoAge系数表来自biolearn数据资源，随附原许可证。这里只使用位点清单，不据此宣称构建了新的年龄时钟。Hallmark使用Enrichr的MSigDB_Hallmark_2020公开接口。GPL10558用于表达探针映射，GPL13534用于CpG坐标和基因注释。基因组坐标转换使用UCSC hg19ToHg38链文件。

`metadata.py`根据GEO矩阵头重建样本信息，PESA和ATAC还核对实际表达、计数矩阵列名。年龄和性别仅用于协变量，不用于猜测供体配对。公共资料仍应按原数据集条款使用并引用原作者。仓库不重新分发受试者级临床记录或大矩阵。
