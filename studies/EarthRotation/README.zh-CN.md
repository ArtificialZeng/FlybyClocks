# 两份地球自转预测与零变化基线的比较

[English](README.md) · [天文学](../../README.zh-CN.md) · [输入数据](source-excerpts.txt) · [Python](analysis.py) · [文件校验](SHA256SUMS)

**部分结果。** 2025 年 7 月至 2026 年 6 月，[Malkin 公式 2](https://doi.org/10.1134/S1063772924700884)预测同比变化的绝对误差中位数据报为 **84.89 毫秒**，预测同比不变则为 **29.02 毫秒**。差值超过 25 毫秒。另一份预测仍无法判定。

|预测|绝对误差中位数比基线高出|判定|
|---|---:|---|
|Malkin 公式 2|55.87 毫秒|超过 25 毫秒|
|[Agnew 图 2d](https://doi.org/10.1038/s41586-024-07170-0)|给定假设下为 24.46–31.96 毫秒|范围跨过 25 毫秒|

以每月首日 UTC 零时为准，做 12 次同比比较。实测值来自 [IERS C04](https://datacenter.iers.org/data/254/eopc04_20u24.1962-now.txt)。Agnew 的[原始发布表格](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-07170-0/MediaObjects/41586_2024_7170_MOESM2_ESM.csv)与目标时点及平滑口径并不完全对应，需要能按原时点求值的模型才能解决。程序已嵌入输入。

各窗口相互重叠，无法据此评价业务预报、判断成因或预测闰秒决策。

## 本地运行

在本目录执行以下命令。

```sh
python3 -m pip install numpy
python3 analysis.py
```

分析由 Gemini 完成。发布时核对了交付文件和结论范围，未独立复算。
