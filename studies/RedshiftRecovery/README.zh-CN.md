# 重新分组后，能找回人为加入的速度信号吗？

[查看保留全部边缘天体的三类样本检验](../RedshiftShells/README.zh-CN.md)

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.zh-CN.md)

**固定星系分组时，拟合几乎找回全部注入信号。按改变后的红移重新分组，响应系数只剩约 0.000048。** 这是对 DESI 亮星系的两种处理流程做的对照。响应衡量对人工信号的敏感度，不能用来估计太阳系的真实速度。

## 两次处理有何差异

取 [DESI DR1 目录](https://data.desi.lbl.gov/doc/releases/dr1/)的 300,043 个亮星系，沿微波背景偶极方向及反方向分别加入幅度为 369.82 千米每秒的红移扰动。把两次拟合速度之差投影到注入方向，除以两倍注入幅度。系数为 1 意味着沿该方向恢复全部信号。

| 红移分组 | 正向样本数 | 反向样本数 | 报告的响应系数 |
|---|---:|---:|---:|
| 注入前固定 | 278,306 | 278,306 | 0.9999996126 |
| 注入后重分 | 278,765 | 277,823 | 0.0000475394 |

预设标准为第一项在 0.90 至 1.10 之间，第二项绝对值低于 0.10。两组均保留中间 2,800 个宽度为 0.0001 的红移区间。外边缘成员也会进出，无法从此次实验单独分离外边缘和内部跨区间的影响。[原研究](https://arxiv.org/abs/2608.30914)讨论多类天体，表三汇总模拟结果。我们没有确认作者代码的实际分组顺序，结论也不能外推到其类星体结果。

## 如何重建数据

使用目录总权重 WEIGHT 和银道坐标（264.021°，48.253°）。区间均值用一次权重，残差平方用区间内归一化的权重平方。[输入表](DZ01.txt)每行从标签、天体数、非空区间数开始，随后给出五次拟合各自所用的对称矩阵上三角。

拟合使用 Python 3.11 与 NumPy。另行重建输入时，把[预处理脚本](prepare_desi.py)和[北天](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/BGS_BRIGHT-21.5_NGC_clustering.dat.fits)、[南天](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/BGS_BRIGHT-21.5_SGC_clustering.dat.fits)两份 FITS 放入新目录。安装 NumPy 和 Astropy 后运行 `python3 prepare_desi.py`。脚本检查文件摘要并写出 DZ01.txt。请先比较新旧输入表，数值库差异可能影响末位。拟合脚本读取内嵌冻结表。Gemini 使用了提供的矩阵，独立检验宜从原始目录出发，逐天体计算残差。

导出时梯度输出标签少了一个空格。补回该空格后，文件恢复到报告注明的 19,349 字节，摘要完全一致。拟合表达式未改动。

## 交付与复查

[脚本](verify.py)的字节数和 SHA-256 与原报告一致。[记录](reported-output.txt)摘自 Gemini 报告，尚未独立复算。

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```
