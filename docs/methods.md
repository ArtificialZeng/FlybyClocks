# FlybyClocks 复核笔记

[返回图文故事](../README.zh-CN.md) · [离线程序](../verify.py) · [双站记录](../data/pairs.csv)

## 分母和时间

统计单位是一次飞掠。一次飞掠由天体名和最近点时刻共同识别。主时窗从 2016 年初到 2025 年末，共 1,144 次，涉及 1,127 个天体。范围取 JPL 筛选的近地小行星，距地心的名义最近距离不超过一倍平均地月距离。样本没有包含未编目目标。地心距离不能当作距地面高度。

我们从 [iXam 的逐次发现表](https://www.ixam.net/uploads/blog/near-earth-asteroids-found-after-passing/asteroid-close-approaches-discovery.csv)取得最初的发现分钟，并独立从现有 MPC 测量取带星号的观测、核对时间和测站。2026 WQ8 在外部逐次表中没有对应行，直接取 MPC 时间。合并旧编号后有 5 个天体各有两个星号，取最早的一个。星号并不等于最早的照片。

JPL 的 jd 和 cd 字段采用 TDB。主计算用 ERFA 将儒略日转换为 UTC。离线复核以 2016 年 68.184 秒、之后 69.184 秒的差值另算，忽略毫秒级周期项，容差 0.005 秒。站点代码按文本处理，距离用地心纬度、经度和 6,371 公里球半径近似。

在 MPC 返回的公报里，取标题等于某个现用或已知旧临时编号、或以该编号加冒号开头的最早一份。这个定义允许公报比本次飞掠早多年。没有匹配专门公报不等同于没有其他渠道发布过信息。

| 截止点 | 已有发现标记 | 已有匹配公报 | 发现标记在前、公报在后 | 已有发现标记但缺公报 |
|---|---:|---:|---:|---:|
| 最近点前 24 小时 | 382 | 181 | 197 | 4 |
| 最近点前 6 小时 | 520 | 330 | 180 | 10 |
| 最近点 | 554 | 375 | 169 | 10 |

总计 1,117 次能匹配公报，27 次缺失。只在有公报的 544 次早期发现观测中计算，169 次占 31.1%。若每个天体只取时窗内首次飞掠，169 变为 168。例如 2022 UR4 在表内出现两次，2018 年与 2022 年的飞掠分开计算，只有 2022 年那次进入双站组。

## 双站判据

1. 在上述 169 次中，有 120 次在发现标记之后、最近点之前另有可定位地面站的 CCD 或 CMOS 测量。发现标记和公报分别在最近点两侧，另留出 JPL 提供的时间不确定范围加三分钟的裕量，距离上界不超过 384,400 公里。169 次都满足。另一侧的边缘例子 2018 UA 只比最近点早约三分钟刊出，保留名义分类。
2. 要求发现站及另一个相隔至少 1,000 公里的站均有两条以上普通光学记录，同站间隔至少 60 秒。发现站从星号观测开始，另一站须严格晚于星号。两站记录都须早于上述保守界。106 次达标。
3. 两站代码必须在最早专门公报的 Project Pluto 索引中出现，发布时间与 MPC 相差不超过一分钟。该索引只列最前四个站号。剩余 94 次。站距改为 1,100 公里仍为 94 次，3,000 公里为 84 次。
4. 若有多个合格站，选最早满足复测要求的另一站，再取两站达到要求时间中的较晚者。这里并不要求观测已经送达或成功定轨。

在 169 次中，26 次从发现星号到专门公报超过一年。94 次双站案例中，82 次的这一间隔不超过七天。9.33 小时与 11.74 小时是两个分布的中位数，不能相加作为公报处理时间。

### 如何从公报核对一例

在 [pairs.csv](../data/pairs.csv) 找 2024 LH1，读取两个站的 min2a、max2a、min2b、max2b。这里 max2 是最早达到 60 秒间隔的时刻。在 [公报摘录](../data/circular_observations.csv) 过滤 2024-L71，再对照[原文](https://www.minorplanetcenter.net/mpec/K24/K24L71.html)。日期使用十进制日，站号在记录末端。离线程序允许公报与当前记录相差至多一秒。

原文检查覆盖历史 94 次中的 52 次。其中距地心不超过 38,440 公里或刊出晚于最近点 24 小时的 49 次全部覆盖。另查 2026 年的 3 次。55 次均能匹配四个关键时刻。其余双站案例使用观测档案和索引，不能说全部直接复核过公报正文。公报摘录与索引属于同一资料链的交叉核对。

## 时间外检查

| 时窗 | 飞掠 | 发现标记在前 | 公报在前 | 标记在前且公报在后 | 双站子集 |
|---|---:|---:|---:|---:|---:|
| 2016–2025 | 1,144 | 554 | 375 | 169 | 94 |
| 2026 年 1–9 月 | 120 | 66 | 34 | 32 | 22 |
| 2026 年 10–11 月 | 39 | 22 | 16 | 6 | 4 |

另对 2026 年 9–11 月的 52 次飞掠检索第三方候选页历史，其中 23 次可靠匹配。9 次发现标记在前、公报在后的案例中，4 次在最近点前已有候选记录，1 次在最近点后，4 次缺失。此窗口与上表重叠。第三方时间戳无法确定 MPC 首次收到观测的时间。

## 资料来源

资料截取日期为 2026 年 12 月 20 日 UTC。原始数据、站码及公报的归属以各机构为准。本项目是独立档案分析。

| 文件 | 来源与内容 |
|---|---|
| [主窗口](../data/cad-2016-25.json) 与 [2026 年](../data/cad-2026.json) | NASA/JPL Solar System Dynamics，SBDB Close-Approach Data API。[字段说明](https://ssd-api.jpl.nasa.gov/doc/cad.html)及[主查询](https://ssd-api.jpl.nasa.gov/cad.api?date-min=2016-01-01&date-max=2025-12-31&dist-max=1LD&body=Earth&neo=true&nea=true&fullname=true) |
| [events.csv](../data/events.csv) | 逐次联表。cross 标记最近点前已有发现观测但正式公报在后，pair 标记严格双站子集。原始十年发现比例来自 [iXam](https://www.ixam.net/en/blog/2026/12/near-earth-asteroids-found-after-passing/) |
| [observations.csv](../data/observations.csv) 与 [stations.csv](../data/stations.csv) | [MPC 观测接口](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/)、[80 列格式](https://docs.minorplanetcenter.net/mpc-ops-docs/observations/mpc1992-format/)和[站码](https://minorplanetcenter.net/iau/lists/ObsCodes.html)。仅摘取时刻、站号、方式、星号和计算需要的坐标 |
| [circulars.csv](../data/circulars.csv) 与 [papers.csv](../data/papers.csv) | [MPC 别名](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/query-identifier/)、[MPEC 检索](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/mpecs/)、[Project Pluto 索引](https://projectpluto.com/mpecs/mpecs.htm)和直接打开的 62 份公报核对表。其中 55 份用于双站复核 |
| [raw_check.csv](../data/raw_check.csv) 与 [historical.csv](../data/historical.csv) | 重取发现标记、最早测量记录及分年、去重、绝对星等敏感性表 |
| events.csv 的 arrival 和 tag | 用[候选页历史](https://get-cp-orbits.jostjahn.de/object-timeline.html)及[编号关联表](https://get-cp-orbits.jostjahn.de/downloads.html)配对 |

[起始计划](notes/plan.md)、[时间口径补充](notes/addendum.md)、[双站检验的由来](notes/sites.md)和[反向核查](notes/backcheck.md)均为本地研究笔记。双站限制在查看部分事件之后提出。笔记记录当时的计划，最终采用的时间裕量是误差字段换算为分钟再加三分钟。

在根目录运行 `python3 verify.py` 可核对冻结数据。外部服务可能补入新记录或修改轨道。重绘使用 `python3 draw.py`，需要 Matplotlib 及中文字体。可用 CJK_FONT 指定中文字体文件路径。
