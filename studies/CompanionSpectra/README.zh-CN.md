# UCAC2 9255556 旁边能藏下一群普通恒星吗？

[English](README.md) · [简体中文](README.zh-CN.md) · [项目目录](../../README.zh-CN.md)

**恒星的颜色会改变结论。** [此前的一次模拟](../CompanionDrift/README.zh-CN.md)允许每个波长的发光位置各自移动，结果可能漏检。现在每颗恒星固定在同一处，按实测光谱在三个波段同时发光。Gemini 报告，模型中最难发现的构型仍有 **0.1300° 至 0.1432°** 的信号，高于预设的 0.10°。

这些数值用于设计未来的观测。实测光谱取自其他恒星。**UCAC2 9255556 的伴星身份仍未确定。**

## 扣除仪器漂移后还剩多少信号？

[动力学研究](https://doi.org/10.5281/zenodo.25217392)讨论了普通恒星群能否解释不可见质量。[干涉观测提案](https://github.com/macrogrants/skydex/blob/main/findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/interferometry-test-and-spm4.md)建议寻找这群恒星的光。这里检验仪器零点随时间变化能否把这些光掩盖掉。

三台望远镜构成一个三角形，测得一个闭合相位。对每个三角形的每个波长，在中天前两小时、中天和中天后两小时各取一个相位，分别拟合直线，使最大绝对残差尽可能小。这个残差等于首尾两次相位之和减去中间相位两倍，再取绝对值除以四。取四个三角形和三个波长中最大的残差，寻找最难察觉的伴星构型。

| 模型 | Gemini 报告数值 | 含义 |
| --- | ---: | --- |
| 发光位置可随波长自由移动 | 0.097314° | 此前研究的一个例子低于目标 |
| 每个位置采用实测恒星光谱的混合 | 0.130010° | 三个巨星模板均适用的报告下界 |
| 在实测光谱模型中寻找弱信号 | 0.143128° | 一个可行例子给出最小值的上界 |
| 将相对颜色的取值范围向外扩展 25% | 0.115190° | 此项扰动检验的报告下界 |

0.143128° 来自局部搜索，精确最小值仍待确定。程序以浮点数计算，将位置扇区细分并逐块求界。程序检查了分区对 352 × 272 个索引单元恰好覆盖一次。仅凭这项覆盖检查无法验证每个区间内部的数值不等式。结果区间没有统计置信水平。

## 模型假设

- [2027.25 历元轨道预报](https://raw.githubusercontent.com/macrogrants/skydex/main/findings/followups/ucac2-9255556-heaviest-neutron-star-or-lightest-black-hole/code/interferometry-test-and-spm4/orbit_forecast.json)给出的两项边际范围为角距 8.6 至 19.6 毫角秒和从北向东 260° 至 277° 的位置角。巨星视为点源。四小时内伴星的光分布不变，限于伴星中心半径 0.30 毫角秒以内。
- 采用 [ESO 的 U1 至 U4 水平坐标](https://www.eso.org/observing/etc/doc/viscalc/vltistations.html)，在 2.05、2.20 和 2.35 微米三个单色通道观察。每个通道的全部伴光比巨星暗 3.7 至 5.9 星等。
- 选用 20 条 K0 至 M4 矮星光谱的非负混合和三条 K 型巨星光谱中的一条。每一项的位置和 2.20 微米权重固定，另两个通道的通量取决于该矮星相对巨星的实测颜色。

## 数据和独立检验

[Rayner 等人](https://arxiv.org/abs/0909.0818)介绍了 [IRTF 光谱库](https://irsa.ipac.caltech.edu/data/IRTF_Extra/SpectralLibrary/overview.html)。冻结的[输入表](colors.tsv)含 658 条记录，用空白字符分隔。各通道保留距中心不超过 0.0025 微米且波长、通量和误差均为有限正数的记录，分析采用通量中位数。核查提取过程时，从 [IRTF 档案](https://irtf.ifa.hawaii.edu/~spex/IRTF_Spectral_Library/Data/)取得[清单](SPECTRA.sha256)内的 23 份文本，在本目录运行 **python3 [extract.py](extract.py) 光谱文件夹路径**。程序核对每份文件摘要并逐字节比对重建的输入表。

独立团队可换一套光谱库重做检验，再向 VLTI/GRAVITY 的四小时校准星序列注入模拟信号。带宽、实际基线、非线性漂移、噪声、恒星运动和库外光谱都可能改变结论。对这个目标能否达到 0.10° 灵敏度尚待实测。

## 核验状态

[程序](verify.py)和[报告输出](reported-output.txt)由 Gemini 提供。报告环境为 Python 3.11.8、NumPy 2.1.3 和 SciPy 1.13.1。输出节选保留主检验，略去探索性扫描。请在本目录运行 `python3 verify.py`，保留断言。已核对程序摘要、语法与输入设定。程序使用浮点计算，尚未独立复算或通过外部检验。[文件校验清单](SHA256SUMS)
