# 衰老时钟位点、基因表达与冠状动脉钙化

这个仓库保存论文的 Python 和 R 分析代码。研究使用人类单核细胞的甲基化和转录组数据，回答两个问题：衰老时钟位点与哪些基因表达相关？加入转录组后，能否更好地估计冠状动脉钙化负担？

代码按数据处理、预测建模、分子分析和绘图分开存放。第一次使用建议先运行下面的快速检查，再下载数据进行完整分析。

## 1. 获取代码和安装环境

原分析使用 **Python 3.9.6、R 4.4.3 和 Bioconductor 3.20**。需要本机已有 Python、R 和 curl。以下命令适用于 macOS/Linux，在终端依次执行：

```bash
git clone https://github.com/KuaileDong/clock-cac-multiomics.git
cd clock-cac-multiomics
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
Rscript scripts/install_r.R
```

仓库目前为私有，克隆时需要有访问权限。也可在 GitHub 点击 **Code → Download ZIP**，解压后进入项目目录，从创建虚拟环境这一步开始。

绘图使用 Times New Roman，字体需自行安装。不同系统和包版本可能带来小幅数值差异。

## 2. 先检查代码是否能运行

不需要下载组学大矩阵。安装依赖后，在项目根目录运行：

```bash
python run.py --stage verify
python -m unittest discover -s tests -v
```

第一条核对 `expected/` 中保存的主要汇总数值；第二条用合成数据检查网络输出、训练和指标计算。**这两项通过，不代表已经重新训练了全部模型。**

## 3. 下载数据并运行完整分析

所有命令都在项目根目录执行。数据下载量为数 GB，中间文件还会占用额外空间；全基因组分析和嵌套交叉验证需要较长时间。

```bash
# 下载公开数据、核对文件并重建样本配对信息
python run.py --stage download

# 质控、预处理和通路特征构建
python run.py --stage preprocess

# 模型比较、嵌套交叉验证、消融与敏感性分析、留出评价
python run.py --stage model

# 差异分析、通路分析、跨队列复核和开放染色质分析
python run.py --stage molecular

# 生成论文图片
python run.py --stage figures
```

也可以用 `python run.py --stage all` 按上述顺序全部运行。单独运行 `python run.py` 只核对已保存结果，不会启动训练。

某一步失败时，先处理终端中的报错，再重新运行该阶段。下载脚本支持续传和文件校验；如果提示大小或 SHA256 不一致，请核对原数据库是否更新，不要跳过校验。

## 4. 数据来自哪里

| 数据 | 用途 |
|---|---|
| MESA：GSE56045、GSE56046 | 配对转录组和甲基化，开发模型并分析分子关联 |
| GSE56581 | 确定留出供体编号 |
| PESA：GSE220622、GSE221615 | 复核甲基化—表达关联，分析与病变分级的关系 |
| GSE193140、GSE193141 | 开放染色质及 RNA 分析 |

样本按公开供体编号配对。详细来源见 [data/sources.md](data/sources.md)，下载地址、文件大小和校验值见 [data/manifest.csv](data/manifest.csv)。大型矩阵和受试者级数据不放在 GitHub，由下载与预处理脚本在本地重建。

## 5. 文件在哪里，结果保存在哪里

| 路径 | 内容 |
|---|---|
| `run.py` | 统一运行入口 |
| `scripts/preprocessing/` | 质控、预处理与通路特征 |
| `scripts/modeling/` | 预测模型、算法对照、消融和敏感性分析 |
| `scripts/molecular/` | 差异分析、eQTM、富集、WGCNA 和 ATAC 分析 |
| `scripts/plotting/` | 论文绘图 |
| `data/annotations/` | 时钟系数；第三方许可见 `third_party/` |
| `tests/` | 合成数据测试 |
| `expected/` | 原分析的汇总结果，供核对使用 |
| `docs/analysis.md` | 分析顺序、输出文件与论文结果的对应关系 |

运行后，下载数据放在 `data/` 下，处理矩阵放在 `data/processed/`，统计结果放在 `results/`，图片放在 `figures/`。这些生成文件已由 `.gitignore` 排除。图片输出包括高清位图和矢量格式。

## 6. 已有结果和解释范围

- MESA 开发集 943 人、留出集 198 人，PESA 391 人。
- 主要输入为 850 个共同可测的时钟 CpG 和 48 个 Hallmark 表达分数；另有高变基因回归等对照。
- 10 对 CpG—表达关联在 MESA 留出样本和 PESA 中同向，并通过多重校正。
- 留出集双组学网络 MSE 为 5.483，甲基化网络为 5.735；差值为 −0.252，95% CI 为 −0.654 至 0.161，尚不能确认稳定的转录组增益。

分析从原作者公开的处理矩阵开始，没有从 IDAT 或 FASTQ 重做平台级处理。MESA 公开年龄是基线年龄，模型输出不能换算成“血管年龄”。PESA 的病变分级与 CAC 不是同一终点，其结果用于关联复核，不能作为相同终点的外部预测精度验证。模型归因和分子关联也不代表因果关系。

本次代码整理已完成 Python/R 语法检查、三项合成数据测试、汇总结果核对、配对元数据重建核对及下载地址检查。**整理后的完整流程尚未从头重新训练。** 部分误差分解和人口学对照属于首次留出评价后的事后分析；固定预测的 Bootstrap 区间未包含完整训练过程的不确定性。

## AI参与说明

AI参与了研究设计建议、分析代码生成与调试、运行分析、制图及论文整理。本仓库不能作为“全部由作者独立完成”的证明。使用者需独立理解和核验代码、结果，并按课程规则如实披露。课程对AI参与核心工作有限制，是否可提交应由任课教师确认。
