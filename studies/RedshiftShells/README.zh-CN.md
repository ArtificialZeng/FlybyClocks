# 保留所有天体，重新分组还会让注入信号消失吗？

[English](README.md) · [简体中文](README.zh-CN.md) · [Index / 索引](../../README.zh-CN.md)

**固定每个天体原来的红移分组，三类样本几乎都能找回全部注入信号。** 改用扰动后的红移重新分组，报告中最大的响应绝对值约为 0.001128。即使保留母样本全部天体，响应依然很小。

[亮星系实验](../RedshiftRecovery/README.zh-CN.md)留下一个疑问，信号减弱是否源于边界附近天体被剔除？这次用了 [DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/) 的亮红星系、发射线星系和类星体，增加了保留全部天体的对照。

## 三种分组方法

沿微波背景偶极方向（银经 264.021°、银纬 48.253°）分别注入正负 369.82 千米每秒对应的红移扰动。把两次拟合速度之差投影到该方向，除以 739.64 千米每秒，得到无量纲响应系数。1 代表完整恢复，0 代表该方向没有响应，小负值表示微弱反向响应。

- **FIX** 按原始红移分组，两端各去掉三个壳。
- **OBS** 按扰动后的红移分组，两端同样各去掉三个壳。
- **ALL** 按扰动后的红移分组，保留所有母样本天体及新出现的边缘壳。

| 样本 | 母样本量 | 壳数 | FIX | OBS | ALL |
|---|---:|---:|---:|---:|---:|
| LRG | 2,138,627 | 280 | +0.99999865 | +0.00001312 | +0.00112772 |
| ELG_LOPnotqso | 2,432,072 | 240 | +1.00000040 | -0.00075776 | +0.00100778 |
| QSO | 856,831 | 390 | +0.99999929 | -0.00055476 | +0.00017342 |

Gemini 报告的 18 次拟合通过全部九项事先写明的检验。三项 FIX 必须都在 [0.90, 1.10] 内，六项 OBS 和 ALL 的绝对值必须都小于 0.10。表中列出初始壳数。ALL 中天体稀少的新壳和内部壳等权，比较时边缘权重也会改变。

## 结论边界

这里测的是拟合对单一方向已知输入的敏感度。实验没有测量太阳系真实速度，也没有确认 [Wu 与 Xia](https://arxiv.org/abs/2608.30914) 使用了哪种分组顺序。模拟和校准方式都可能影响结论。日志里有一个合成反例，增大壳宽后能恢复更多信号。结论依赖分组方法、壳宽和数据分布。

独立团队可从逐天体残差重建拟合，与原分析程序比较，并沿三个独立方向做注入实验。同一输入下九项条件有一项失败，就应推翻本项判断。

## 原始数据与复现

拟合依赖 Python 3、NumPy 和 SciPy。Gemini 收到由原始目录按总权重 WEIGHT 生成的 [18 行固定矩阵](DZ02.txt)，覆盖三类天体、三种分组和正负两个方向。每行有标签、天体数、非空壳数及 11 × 11 对称矩阵的 66 个上三角元素。

另建空目录，放入[预处理脚本](prepare_desi_three.py)和以下六份 FITS 文件，安装 NumPy 和 Astropy 后运行 `python3 prepare_desi_three.py`。脚本先校验原始文件摘要，再写出 DZ02.txt。请另存固定输入用于比对，数值库差异可能影响末位。

- LRG  [NGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/LRG_NGC_clustering.dat.fits) · [SGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/LRG_SGC_clustering.dat.fits)
- ELG_LOPnotqso  [NGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/ELG_LOPnotqso_NGC_clustering.dat.fits) · [SGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/ELG_LOPnotqso_SGC_clustering.dat.fits)
- QSO  [NGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/QSO_NGC_clustering.dat.fits) · [SGC](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/QSO_SGC_clustering.dat.fits)

## 交付与复查

[脚本](verify.py)的字节数和 SHA-256 与原报告一致。[记录](reported-output.txt)摘自 Gemini 报告，尚未独立复算。

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py
```
