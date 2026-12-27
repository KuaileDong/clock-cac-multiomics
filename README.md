# 衰老时钟位点与冠状动脉钙化

完整分析代码位于 `clock-cac-multiomics-source.zip`，解压后有69个文件，包含Python/R脚本、运行环境、公开数据下载与校验清单、README、合成数据测试和不含受试者记录的汇总结果。

```sh
unzip clock-cac-multiomics-source.zip
cd clock-cac-multiomics
python run.py --stage verify
```

完整分析步骤见解压目录中的README.md。下载的公共组学大矩阵、临床记录和缓存不在压缩包中，由脚本从原数据库获取。压缩包SHA256见SHA256SUMS.txt。

本次完成了语法检查、三个合成数据测试、主要汇总数值核对、配对元数据重建核对及下载地址检查。整理后的全流程尚未从头重新训练，不能把这些检查表述为完全独立复现。PESA评价病变分级关联，不提供相同CAC终点的外部精度验证。
