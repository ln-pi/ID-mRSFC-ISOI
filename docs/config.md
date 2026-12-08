# 配置与数组契约

配置使用 YAML；系列数据路径相对包含 `run.py` 的项目根目录解析，论文 YAML 中 G/H 资产路径相对 YAML 所在目录解析；绝对路径保持原义。`configs/default.yaml` 是可用的 A 系列示例，不再是全 null 的占位模板。系列配置记录有序鼠名单，各周实际有效样本数由数据审计决定。

## 配置字段

| 字段 | 含义 |
| --- | --- |
| paths.raw / processed | 每次采集的原始/处理后数据根目录 |
| paths.mask | ROI PNG 与 Chamber_mask.png；默认 `data/mask` |
| paths.output | 批次父目录；日志随批次保存，旧 `paths.log` 字段不再使用 |
| variables.dataset | 路径附加目录 ID，可为空 |
| variables.Mouse_ids / Week_ids / Run_ids | 显式、有序、唯一的采集维度标签 |
| variables.Atlas | ROI 排除集合列表；每个分区独立 edge store |
| preprocess.keepna / resume | 旧读取行为参数；逐步骤校验续跑 |
| correlation.resume | 校验 FC/图缓存后复用 |
| analysis.split_axis | combined 的 week 或 run 拆分轴 |
| analysis.selection_mode | combined 对另一轴采用 single 或 cumulative |
| analysis.statistics_file | combined 聚合结果文件名，默认 statistics.pkl |
| ID.completeness_mode | strict 全配置完整队列，或 cover 最大完整鼠×连续周窗口；只影响 combined |
| ID.group_mode / session_seed | sequential/random、不重叠拆分及种子 |
| ID.shuffle / n_iter | combined 身份重标记；包含并列的上尾 (b+1)/(B+1) |
| Edge.threshold / gap / cross_only / save_mat | edge 环形图显示参数；B5 起迁 `visualization.edge_graph`（L3），不再是 `edges` 的数值选项 |
| pairwise.phases | 阶段名称→周标签，仅用于完整数组之后的选择 |
| pairwise.phase_comparisons | 两个不重叠阶段的有向比较 |
| pairwise.week_positions | 可选周数值位置，必须覆盖全部 Week_ids 且严格递增；默认解析 00w 等数字标签 |
| pairwise.window_interpretation | N 疾病时间窗或 A 对齐观察窗的解释记录 |
| descriptive.reference_week | 自身变化参照；默认 03w |
| visualization | 热图色图、色阶、展示周次、报告布局和诊断图样式 |
| plugins.function.seedfc_supplement | SeedFC 补充分析开关、队列、数值阈值与矩阵示例周 |
| plugins.source.seedfc | 外部 SeedFC 来源、分区和采集标签设置 |
| plugins.function | 可选分析功能的开关和参数 |

数据范围、来源和处理选项及计算代码决定 data_tag。metadata/data_identity.json 保存数据身份。数值阶段在 metadata/stages 中记录自己的选项、输入和产品摘要；同目录内根据依赖重算。显示参数只影响报告。--tag 可追加目录后缀。

已移除 Session_ids/Trial_ids、数值 group_mode 12/13/14、非空 repeat_id、supplement/DD/ND、重复固定配对的 Edge.repeat，以及无任何数值消费者的 Edge.seed。旧数字脚本入口改为根 run.py/run.ps1；不对旧 YAML 进行隐式转换。

## 连续色图与显示范围

`configs/default.yaml` 提供绘图默认值。运行配置可覆盖具体字段，所有项目配置键均带英文注释。已有结果可以应用一份只含 `visualization` 的 YAML 独立重绘。

```yaml
visualization:
  time_start: baseline
  colormaps:
    sequential: inferno
    diverging: coolwarm
  color_scale:
    mode: auto
    scope: batch
  metrics:
    within_similarity:
      color_scale:
        mode: fixed
        limits: [0.15, 1]
```

- `sequential` 用于大小、离散度、相似度和 direction 正负两侧各自的 RMS 幅度。图上颜色按原始数值递增，有符号 CV 保留原符号。 `diverging` 用于有符号 FC、带符号偏移和 ICC(A,1)/ICC(C,1)，0 位于色图中心。同一指标的角色通过 `metrics.<metric>.color_mode` 控制。
- `auto` 从实际展示的有限值取最小和最大值。方差、SD、direction RMS 和 CV 的范围包含 0。相似度包含展示的对角线，组内相似矩阵还须有异鼠配对。相关距离的理论域为 [0,2]，模式 Pearson r 的理论域为 [-1,1]。分层热图分别按 network pair、ROI 汇集同批次的系列、视图、周次和分面，按量纲和指标确定各自色条。
- 自动色阶按跨度除以 5，从 1、2、2.5、5、10 乘以 10 的整数次幂中选取不小于该间隔的最小值，向外取整。发散色阶以绝对值最大端为半宽，取对称范围。全零发散范围取 [-1,1]，从零起的全零顺序范围取 [0,1]。其他常量展开小跨度，全空值跳过对应色阶。刻度算法和 Pearson 理论边界是显示规则。
- `fixed` 需要一对有限、严格递增的 `limits`，发散范围须关于 0 对称。指标覆盖优先于全局设置。默认 FC 和补充 ICC 采用 [-1,1]。越界细胞使用配置的 `under_color`、`over_color`，色条显示扩展端并记录越界数量。缺失颜色由 `missing_color` 设置。适用报告中的 `color_scales.json` 记录实测范围、显示范围、色图和有效、缺失、越界数量。
- `time_start: start` 显示保存的全部分析周，`baseline` 从 `descriptive.reference_week` 开始显示。基线必须存在于选择的分析周次。阶段纵向统计复用可见周的结果，阶段相似性在阶段窗口变化时读经校验的 edge store 在内存中聚合。数值阶段输出保留原周次。 `display_cohorts` 控制几何、纵向和合并区域图的队列。
- 组别、Run 标记、图网络类别及配准脑区类别由 `series_colors`、`view_markers`、`graph_palette` 和 `alignment.atlas_palette` 控制。旧保存配置的 pairwise 与 ID 色条限值仍可作为兼容入口，新配置统一使用 `metrics`。

## NIID 论文图与空间面板 G

通过 `--function niid_figure --paper-config <YAML>` 在新 A/N 批次启用论文图插件。`--paper-config` 省略时使用 [默认论文配置](../configs/niid_figure.yaml)：该配置请求 A–G，其中 G 仅使用探索性 NBS；默认 `t0: 2.5`、5000 次置换、`alpha: 0.05`。启用 G 且 `t0` 非空时执行置换，不需要额外的确认字段。论文 YAML 顶层分为 `analysis` 和 `render`，空间资产的相对路径以该 YAML 所在目录解析，不以工作树根解析。

| 论文配置字段 | 含义 |
| --- | --- |
| `analysis.graph.enabled` / `render.panels` | 前者启用 G 的数值审计，后者需包含 `G` 才会尝试出图；G 依赖启用的 F 数值分析，不要求显示 F 面板。 |
| `analysis.graph.mask` / `coordinates` / `outline` / `frame` / `version` | 二值 chamber mask（仅作背景与裁剪，不参与组比较）、ROI 坐标 CSV、经审阅轮廓 JSON；三份资产与 YAML 的 `frame`、`version` 必须一致，mask 尺寸与 chamber 形状须与轮廓同向匹配。 |
| `analysis.graph.cohort` | 使用 F 的鼠级 03w→11–13w 变化和纳入标准（`available_paired` 或 `fixed_window`）。G 的唯一边空间是逐采集减去全边均值的 `demeaned_F_z`，不是 GSR；绘制 G 时 `render.cohort` 必须与之相同。 |
| `analysis.graph.t0` | 一次检验只用一个正阈值；分别用 `t > t0` 和 `t < −t0` 构图。正负单独找分量，不混合连边。`null` 不运行 NBS。 |
| `analysis.graph.permutations` / `seed` / `alpha` | 固定组鼠数，整鼠标签置换；全部边同步。每轮取正、负两方向共同最大分量边数，输出含观测排列的分量级校正 p 值；没有单边 NBS p 值。 |
| `render.graph_width_range` | 只控制样式，不限边数。G 画出通过校正的完整分量，沿用 F 的 `demeaned_F_z` 零中心效应色阶。 |

坐标 CSV 必须且仅含 `roi_id,hemisphere,x,y,frame,source,version`；每个保存的 ROI 恰有一行，坐标有限、互异，位于轮廓之内或边界上，并符合审阅的中线和半球方向。FourNetworks 要求 14 个成对的 `_L`/`_R` ROI。轮廓 JSON 必须包含 `reviewed: true`、`source`、`frame`、`version`、`midline_x`、`orientation`（`left: left|right`、`anterior: up|down`）及显式闭合、不自交的 `outline` 坐标数组；绘图坐标为 x 向右、y 向上。`source` 记录依据是采集 seed 还是 ROI 质心近似，不用通用图谱或推断方向替代。chamber mask 为二值栅格，要求轮廓落在其尺寸内、mask 的 chamber 范围与轮廓跨度一致，且轮廓按 y 向上约定落在 chamber 内；不符即视为方向或尺寸不一致。

默认论文配置指向 `data/mask/Chamber_mask.png`、`data/SeedFC/seed_coordinates.csv` 和 `data/SeedFC/chamber_outline.json`（`seedfc_chamber_px`、`v1`）；均为本地数据，不随干净检出提供。状态分别为：无显著分量 `no_significant_component`、缺空间资源 `missing_spatial_asset`、关闭 `disabled`；它们都省略 G 且不影响 F，缺空间资产不阻止统计结果发布。旧 G 参数须按新默认 YAML 迁移，旧候选表不能用于重绘 NBS。参见[运行示例](workflow.md)和[批次产物](batch_output.md#niid-论文图产物)。

## 配置重叠与维护建议

`configs/` 当前有 6 份 YAML，没有完全相同的两份。按解析后的字段比较（列表和空映射各算一个字段）：

| 配置 | 比较结果 | 建议 |
| --- | --- | --- |
| [默认配置](../configs/default.yaml) | 显式可用的 A 系列示例，也是运行时读取的可视化默认值来源；CLI 无参数选原生 A/N 两份配置 | 保留；其他 YAML 不会继承其整棵配置树。 |
| [原生 A](../configs/Aseries.yaml) / [原生 N](../configs/Nseries.yaml) | 103 项中 99 项相同；不同的是鼠名单、系列标签、窗口解释和 `paths.log` | 两份都保留。共用设置多，但系列和队列不同。 |
| [SeedFC A](../configs/SeedFC_Aseries_noGSR.yaml) / [SeedFC N](../configs/SeedFC_Nseries_noGSR.yaml) | 126 项中 121 项相同；除上述四项外，来源插件的 `series` 也不同 | 两份都保留；同一数据根不等于同一系列。 |
| [默认论文](../configs/niid_figure.yaml) | 唯一的 NIID 论文预设，显式请求 A–G，H 保持禁用 | 从 SeedFC 或导入 FC 跑论文图都用这一份。 |

四份系列预设各有 71 个 `visualization` 字段与默认值相同，可以作为后续精简候选；SeedFC 的 `time_start` 和 `display_cohorts` 是实际覆盖值。精简前需考虑历史批次依赖完整配置摘要：即使生效的绘图参数不变，删除重复字段也可能影响续跑匹配。

## 补充指标与代码内约束

SeedFC 使用 `descriptive.weeks`、`descriptive.run_views`、`descriptive.reference_week` 与网络映射。 `plugins.function.seedfc_supplement.options.cohorts: [available_pair]` 下，周内指标取本周、该视图有效动物，参考周识别和 ICC 对两端有效鼠按 ID 对齐。 `mean_fc` 需要该鼠该周全部配置 Run 都有效。 `fixed_window` 按补充分析全范围共同完整及模式条件筛选，主 descriptive 的固定队列按视图定义。常量模式不参与模式 Pearson，仍可参与 SD。

变量和公式约束留在计算实现里。包括 Fisher-z 的数值裁剪、唯一上三角边序、样本 SD 的 `ddof=1`、ICC 单次测量公式的两个测量端、每周离散度的分母及 NPZ 轴顺序。 `plugins.function.seedfc_supplement.options.icc_min_mice` 可调，默认 3。 `visualization.supplement.formats` 必须包含 PNG 供 HTML 预览。

### 仍在代码中定义的可调策略

| 范围 | 目前的设置 |
| --- | --- |
| 原生预处理 | 30 Hz 输入、5 Hz 输出、0.009–0.08 Hz 四阶 Butterworth，配准 4.2 mm 标定距离及 bin4 atlas 资源，Suite2p 注册参数组在代码中定义 |
| 推断与稳定性 | 部分不确定区间分位点及纵向区间的最少有效重采样数在对应算法中定义 |
| 图面细节 | 部分分面尺寸、每排图数、字号、透明度、布局和报告格式仍由各绘图函数指定 |

这些条目属于本轮硬编码核查。上面的色图、色阶、显示窗口和补充分析选项可从配置调整。

## FC / edge store

`correlation/<week>_correlation_matrices_<atlas>_excluded.pkl`：行是配置鼠，列是 Run，每个有效单元格为带一致 ROI 行列标签的 Pearson FC 方阵。原始表保持导入字节，以便来源复核和 FC 往返。

`results/edges/<atlas>.npz`，schema=`fc_edges`：

| 键 | 形状/口径 |
| --- | --- |
| F_r | N×W×R×E，原始 Pearson FC 唯一边 |
| F_z | 同形，atanh(clip(F_r,-0.999999,0.999999)) |
| valid_record | N×W×R；表示 FC 有效，不等于模式相关可定义 |
| invalid_reason | N×W×R；缺失、审计失败、ROI 顺序/FC 无效的原因 |
| edge_index | 2×E，numpy.triu_indices(K,k=1) |
| metadata | JSON Unicode scalar；维度顺序、ID、ROI、schema、参数、源 FC/audit SHA256、源配置、Git commit/dirty 状态、代码逐文件哈希、包版本 |

全常量边可以是有效 FC，但无法定义模式 Pearson；其原因在派生 S 中标记。不根据阶段、Run 或完整 14 周预先筛掉动物。

每个 NPZ 原子写入，无 pickle 对象。JSON sidecar 包含数组文件 SHA256；后续步骤同时核对文件、源 FC/audit、配置和代码哈希。源或计算代码变化后显式重建 edges，不能静默复用旧数组。sidecar 的非原子双文件更新时间差最多导致明确校验失败，不会把不一致文件视为有效缓存。

## 每 Run 的 S

`results/pairwise/<atlas>/<run_id>.npz`，schema=`pairwise_similarity`：

| 键 | 形状/口径 |
| --- | --- |
| S_r | N×N×W×W；Pearson_over_edges(F_z[i,u,run],F_z[j,v,run]) |
| S_z | 同形；atanh 仅用 nextafter(1,0) 处理数值边界，无 ±4 展示截断 |
| valid_similarity | 同形；模式 Pearson 可定义，包含有效自比较 |
| statistical_mask | 同形；另排除 i=j 且 u=v 的同一采集自比较 |
| invalid_reason | 同形 uint8；0=定义有效，1=端点无效，2=自比较排除 |
| pattern_reason | N×W；端点缺失/审计失败/常量边原因 |
| metadata | Run ID、分区、鼠/周顺序、尺度、算法、edge store 校验值和代码来源 |

无效位置 S_r/S_z=NaN；同一采集自比较 S_r=1、S_z=NaN。不同采集恰好相关 ±1 时使用 nextafter 边界得到有限 z，并明确记录此规则。周对面板行=i@u、列=j@v，反向面板为转置。

```python
from srcs.utils.edge_store import EdgeStore
from srcs.utils.storage import load_arrays
from srcs.analysis.connectome import SIM_SCHEMA
store = EdgeStore.load("/absolute/output/results/edges/AUDv.npz")
meta, values = load_arrays("/absolute/output/results/pairwise/AUDv/Run01.npz", SIM_SCHEMA)
panel = values["S_r"][:, :, 4, 7]       # 04w → 07w (按保存标签核对位置)
trajectory = values["S_r"][0, 0, :, :]  # 第一只鼠的跨周自身矩阵
```

常规阶段入口会额外校验来源和缓存，直接数组加载只做 schema/维度读取，适合明确知道来源的检查。

combined 原生接口为 `EdgeStore.average_halves(...)`，返回两个 mouse×edge 的 F_z 均值数组，再传给 `srcs.analysis.identification.identify(first, second)`。Phi/DP 通过 `srcs.analysis.edge_contribution.edge_contributions(...)` 直接消费 mouse×week×run×edge 的 F_r。旧的嵌套 DataFrame 半组接口及 Identify/Edgewise_Contribution 类已移除。

## 选择与描述结果

pairwise 的 subjects_by_pair.csv 保留每周对、鼠、Run、窗口、cohort、候选 ID、周间隔、尺度、相似度、自身优势、百分位及识别结果。subjects_by_window.csv 先按周对计算，再逐鼠取均值；同时保留有效/请求周对数和候选数范围。所有窗口/无结果原因及完整来源在 selection.json。

两个策略并行：available_pair 取本周对两端共同有效鼠；fixed_window 取整个所选周窗口均有效鼠。少于两只候选时不伪造排名，记入选择审计。baseline 内部零周对，保留 no_cross_week_pairs 状态。默认阶段内周对计数：onset/early/late 各 3，middle 6，baseline 0；early→middle 为 3×4 个有向周对。

本版没有预设更宽松的“阶段最低有效周数”、单 Run 替代或匹配间隔推断。CSV 保存实际标签对应的周数间隔，供后续相邻周/匹配间隔筛选。它不是实际采集日差；本次输入没有新增采集日期或失访原因资料。

## 幅度与拓扑（descriptive）

不改配置即可执行 `python run.py --stage descriptive`；数值结果通过 `--stage report --report-section descriptive` 独立绘图。代码更新后，先执行 `--stage edges` 重建代码身份已变化的缓存。

可选配置（省略时采用下列默认策略；weeks 默认为全部配置周）：

```yaml
descriptive:
  reference_week: 03w
  run_views: [per_run, mean_fc]
  # weeks: [03w, 04w, 05w]
  # network_mapping:
  #   PF-PL_L: association
  #   ... 每个实际使用的 ROI 都必须显式映射
```

`per_run` 保留各 Run；`mean_fc` 在 Fisher-z FC 边空间平均所有配置 Run，再计算指标，要求所有 Run 均有效。不得将平均 FC 的距离当作各 Run 距离的平均。`weeks` 按基础配置时间顺序选择分析窗口，不改变 edge store；自身参照周可以位于所选窗口之外。

两套队列：`available_week` 使用本周/本视图有效鼠；`fixed_window` 使用选定所有周均有效的鼠，按各视图分别确定。均保留完整鼠轴，以掩码/NaN 表达不参与位置。LOO 参照名单逐鼠记录，不混合 A/N 或其他不同配置。

定义（f 为 Fisher-z FC 唯一边向量）：

| 指标 | 公式/含义 |
| --- | --- |
| Euclidean | sqrt(sum_e((f_i−f_j)^2)) |
| RMS | Euclidean / sqrt(E) |
| correlation distance | 1−Pearson_over_edges(f_i,f_j)，常量模式不可定义 |
| residual_group_loo | f_i−mean(f_j,j≠i)，同队列、同周、同视图 |
| individual deviation | RMS(residual_group_loo) |
| group dispersion | mean_i(mean_e((f_i−全组均值)^2))，分母 N |
| edge_variance | var_i(f,ddof=1)，分母 N−1 |
| delta_from_reference | f_i,t−f_i,reference，独立于群体 LOO ΔFC |

N<2 时离散度、样本方差、LOO 偏离均标记未定义，不用单鼠制造零群体差异；单鼠自身欧式/RMS 距离仍为 0。缺失记录不填零，常量模式仍可计算幅度距离。距离矩阵主对角线不参与唯一成对距离汇总。

输出目录 `results/descriptive/`，schema=`descriptive_magnitude_topology`：

- `<atlas>/<cohort>.npz`：`distance_euclidean/rms/correlation[W,V,N,N]`；`residual_group_loo/delta_from_reference[N,W,V,E]`；`edge_variance/group_mean[W,V,E]`；`valid_record[N,W,V]`、`n_valid_mice[W,V]`、`edge_index`。V 的 ID、Run 汇总规则和网络映射保存在 metadata。
- `distances.csv`：每周/视图/队列的唯一非自身鼠对及三种距离，常量模式原因。
- `subjects.csv`：LOO RMS/欧式/平均有符号偏离、正负边比例、偏离度降序排名、参照鼠名单及自身参照周变化。
- `dispersion.csv`：群体离散度、平均逐边方差、有效鼠数、唯一鼠对数和状态。
- `regional.csv`：逐鼠 ΔFC 和群体逐边方差的 ROI、network_pair、hemisphere_pair 汇总。
- `edges_<atlas>.csv`：边到两端 ROI、网络、半球的映射。
- `examples.csv`：每周/视图/队列中 LOO RMS 最大的描述性示例；保存全部精确并列名单，绘图按配置鼠顺序破同分。不实施离群显著性检验或自动剔鼠。
- `reliability.csv`：所有同日 Run 对的原始 FC 重复性。
- `selection.json`、`methods.json`、`index.json`：实际队列、公式、来源、数据哈希和数值产品索引。

ROI 贡献将每条边的平方偏离能量（或边方差）各分一半给两端，再除以全体唯一边总能量；各 ROI 贡献之和为 1。网络对/半球对按无序对归属唯一边，各层贡献也分别为 1。另报边数和每边均值，避免边多的模块被误判为每边差异大。总能量为 0 时贡献比例为 NaN。

ΔFC 正值表示相对参照 FC 更强，负值表示更弱；不解释为兴奋/抑制。有符号均值与正/负方向 RMS、正负边比例同时保存，避免方向抵消。方差是无方向量，不生成“负方差”。默认按 atlas 已定义的 AUD/LAT/MED/PF/SM/VIS 解剖分组；这不是独立估计的功能网络。自定义 `network_mapping` 必须覆盖所用 ROI；未知 atlas 标签无映射时只提供可确定的 ROI 汇总。

`report/descriptive/` 生成每视图的两队列离散度/样本数、逐鼠偏离轨迹、首个有效周的三种距离矩阵与全部小鼠 ΔFC 图、全周方差图、ROI/网络方差和示例方向图。所有周的全部鼠与两队列数值保存在上述数组/表中；图表使用保存产品，核查哈希后独立重绘。图中矩阵对角线不代表自连接，保持遮罩。

`residual_group_loo` 表示同组同周的群体 ΔFC，`delta_from_reference` 表示相对自身参照周的变化。`descriptive` 阶段不估计置信区间、ICC、随机效应或组间推断；稳定性与纵向模型在独立阶段计算。

## 稳定性与纵向演化

`stability` 和 `longitudinal` 读取校验后的 descriptive 与 edge store；共同采用 `descriptive.weeks` 选择的窗口。时间位置沿用 `pairwise.week_positions`，默认从 `00w` 等数字周标签提取，非数字标签必须显式配置。位置是数值时间单位，不自动等于实际采集日期。

```yaml
stability:
  n_bootstrap: 200
  seed: 42
longitudinal:
  n_bootstrap: 200
  seed: 42
  model_network_pairs: within  # within=网络内均值；all=另加网络间均值
  maxiter: 300
```

这些都是省略时采用的默认值，不要求修改现有配置。bootstrap 次数可为 0（不生成区间）或至少 20，种子为非负整数。默认 200 次用于可重复的初步区间，正式研究可增加次数检查 Monte Carlo 精度。

### Run 重复性与 ΔFC 跨周相似

每个同日 Run 对使用两次 Run 均有效的共同鼠名单，在各 Run 内重新计算 LOO ΔFC，避免把两次不同的模板组成误当成 Run 差异。保存原始 FC 与 ΔFC 的模式 r、RMS、有符号差和 Run 均值—差值数据；这些是同日重复性，不能代替跨周稳定性。

`residual_similarity[i,view,u,v] = Pearson_edges(ΔFC[i,u,view], ΔFC[i,v,view])`。只保留可定义模式，缺失/常量模式为 NaN；同一记录主对角线始终排除。输出 dynamic `available_week` 和固定成员 `fixed_window` 两套结果。动态模板下相似度也可能受模板成员变化影响，不能与固定成员结果混称。

### Edgewise ICC 与稳定个体成分

逐边模型定义：

```text
y[i,t,r,e] = fixed_week[t,e] + fixed_Run[r,e]
             + u[i,e] + v[i,t,e] + error[i,t,r,e]
stable_ICC[e] = sigma_mouse² / (sigma_mouse² + sigma_mouse_week² + sigma_error²)
same_week_ICC[e] = (sigma_mouse² + sigma_mouse_week²) / total
mean_Run_stable_ICC[e] = sigma_mouse² / (sigma_mouse² + sigma_mouse_week² + sigma_error²/R)
```

这是调整分类周次、Run 固定效应后的单 Run 方差比例，不冒用未调整的传统 ICC 类型名称。`u` 是时间不变的鼠随机截距；`v` 是鼠×周共同项，也可能包含同日成像状态；Run 残差不被直接命名为纯技术噪声。

估计器使用所选周与所有 Run 均完整的平衡固定队列，至少 3 鼠、2 周、2 Run。不会为了凑齐平衡数据插补。无法支持的设计明确写 `unsupported`，方差/ICC 为 NaN；动态可用观测仍用于其他分析。实际保留/排除名单和缺失原因记录在 cohorts.csv。

在平衡设计下，扣除固定周次和 Run 后存在三个正交限制对比子空间：

| 子空间 | 自由度 | 特征方差 |
| --- | --- | --- |
| cell 内 Run 残差，扣除 Run 固定主效应 | (N×W−1)(R−1) | λ0=σerror² |
| mouse×week 交互 | (N−1)(W−1) | λ1=σerror²+Rσmouse_week² |
| mouse | N−1 | λ2=σerror²+Rσmouse_week²+R×Wσmouse² |

相应平方和分别来自 `y−cell_mean−Run_mean+grand_mean`、`cell_mean−mouse_mean−week_mean+grand_mean` 及 `mouse_mean−grand_mean`（后两者乘以 R 和 R×W）。REML 限制似然为 `0.5*sum_k[df_k*log(λk)+SS_k/λk]`，约束 `0≤λ0≤λ1≤λ2`。若无约束均方违反顺序，则按自由度加权合并相邻子空间，再反解非负方差分量。这是包含零边界的约束 REML，不是把负矩估计逐项截成零。独立检查将其与完整观测协方差矩阵的直接 REML 数值优化比较。

同时保存绝对方差、ICC、零边界状态、各子空间均方/自由度、群体周均值、Run 偏移、`stable_mouse_blup[N_complete,E]`、`mouse_week_blup[N_complete,W,E]` 与 `conditional_residual[N_complete,W,R,E]`。稳定成分是条件预测/收缩估计，不能等同于独立观测到的纯神经身份特征。

方差与 stable ICC 的 95% 区间使用完整动物轨迹 block bootstrap，每次重算模型；同一动物的周和 Run 不拆散。这是 percentile 区间，不替代零边界参数的正式假设检验。网络汇总分别命名 `mean_edge_stable_icc` 和 `ratio_of_summed_variances`，后者为该网络各边稳定方差之和除以总方差之和；两者不混用。

### 纵向轨迹、收敛/分化与随机斜率

逐周群体离散度沿用描述阶段公式；对整只动物的时间轨迹重采样，每次重新计算本周群体中心和离散度，保存点估计及 percentile 95% 区间。逐鼠 LOO RMS、有符号偏离及排名保持（共同鼠之间的 Spearman r）同时保存，不对共享周对生成伪独立 p 值。

对离散度随数值时间的整体 OLS 斜率使用相同 bootstrap。95% 区间完全大于/小于 0 时，分别标记 increasing/decreasing_dispersion，否则为 inconclusive。该标签描述整体线性趋势，不证明全程单调或疾病导致分化/收敛；必须结合可用/固定队列、Run 重复性与独立 QC。尚未补齐的临床/QC 变量不会被软件假装调整。

网络随机斜率模型以每次采集的**原始 Fisher-z FC 网络均值**为响应，不把共享 LOO 模板的偏离分数作为独立响应：

```text
network_mean[i,t,r] = beta0 + beta_time*time + fixed_Run[r]
                      + u0[i] + u1[i]*time + v[i,t] + error[i,t,r]
```

默认拟合 all_edges 与各解剖/自定义网络内部均值；all 可加入网络间均值。使用 [Statsmodels MixedLM](https://www.statsmodels.org/stable/generated/statsmodels.regression.mixed_linear_model.MixedLM.html) 的 REML，鼠随机截距和斜率允许相关，另含鼠×周随机截距。使用全部有效 Run 观测，至少 4 鼠、每鼠至少 3 周且存在足够同周 Run 重复。时间在拟合时中心化/标准化以改善计算，输出斜率和协方差还原到原时间单位。

保存固定斜率、随机截距/斜率方差及协方差、鼠×周与残差方差、条件逐鼠斜率、拟合值/残差、优化器尝试、收敛、边界、Hessian/奇异警告。未收敛时不生成个体 BLUP 斜率；不支持/全优化器失败有明确状态。线性模型不自动证明合理，需检查残差随时间的结构和方差不齐；必要时另行预设分类时间/分段模型。死亡相关缺失不会因使用全部有效观测或 REML 自动得到校正。

### 输出与运行

```powershell
python run.py --stage edges
python run.py --stage descriptive
python run.py --stage stability
python run.py --stage longitudinal
python run.py --stage report --report-section stability
python run.py --stage report --report-section longitudinal
```

| 位置 | 内容 |
| --- | --- |
| results/stability/repeatability.csv | 原始/共同模板 ΔFC 的 Run 重复性与均值—差值 |
| results/stability/residual_pairs.csv | 逐鼠、视图、队列的唯一跨周 ΔFC 相似 |
| results/stability/edge_icc.csv / regional_icc.csv | 逐边方差/ICC/区间、区域汇总 |
| results/stability/cohorts.csv | 平衡模型的保留/排除原因 |
| results/stability/&lt;atlas&gt;/variance_components.npz | 方差、ICC、稳定/鼠×周 BLUP、残差、设计标签 |
| results/stability/&lt;atlas&gt;/residual_&lt;cohort&gt;.npz | N×V×W×W 残差相似矩阵及有效掩码 |
| results/longitudinal/dispersion.csv / trends.csv | 逐周区间、整体斜率区间和方向标签 |
| results/longitudinal/subjects.csv / rank_pairs.csv | 逐鼠轨迹、描述性斜率、共同鼠排名保持 |
| results/longitudinal/random_slopes.csv / mouse_slopes.csv | 网络模型、条件逐鼠斜率 |
| results/longitudinal/models.json / model_diagnostics.csv | 结构化模型诊断与逐记录拟合值/残差 |
| results/longitudinal/&lt;atlas&gt;/trajectories_&lt;cohort&gt;.npz | W×V 离散度、2×W×V 区间、N×W×V 偏离度、群体 FC/相邻周变化 |
| report/stability / report/longitudinal | PNG/PDF、索引；无需源 FC/edge cache 的独立重绘 |

两阶段各有 methods/index.json，保存 schema、数值输入 SHA256、完整规则、代码和 Statsmodels 等依赖版本。它们与幅度/拓扑分开保存，不改写旧指标的含义。
