# 统一流程

在项目根目录运行，先激活项目环境（也可直接指定已安装环境的 Python）：

```powershell
# 在本仓库根目录运行（包含 run.py 和 configs/）
$python = 'python'
& $python run.py --help
& $python run.py -c configs/SeedFC_Aseries_noGSR.yaml --stage seedfc --dry-run
```

上面的 SeedFC 检查命令已在本机验证。源文件含 22 个 seed；当前 FourNetworks 分区通过 exclude 保留指定的 14 个 ROI，noGSR 两组存在有效记录，可运行后续分析。原生 FC 入口还需先在配置中设置实际可用的处理后信号和 mask 路径。

数据来源、比较和重绘使用同一入口。

```powershell
python run.py -c configs/SeedFC_Aseries_noGSR.yaml --stage seedfc --dry-run
python run.py --compare "<A系列输出目录>" "<N系列输出目录>"
python run.py --compare "<同一系列的GSR输出目录>" "<同一系列的noGSR输出目录>"
python run.py --from "<旧输出目录>" --stage report
```

输入及插件配置见 [插件契约](plugin_contract.md)。重绘和显式比较都创建新批次，已有输入系列保持只读。配对比较按鼠 ID、周次和 Run 对齐，双方有效采集必须一致，不自动取交集。`--configs` 不会自动触发 GSR/noGSR 配对。示例见 [批次输出布局](batch_output.md)。

论文主图另有默认关闭的 [NIID 论文图插件](../plugins/function/niid_figure/README.md)。在新建、完整的 A/N 批次使用 `--function niid_figure`，可从原生采集或已处理信号起步，也可分别导入两组已完成的 FC，或选择 SeedFC 来源；数值分析与作图在同一批次发布。要从已整理的 SeedFC 运行论文图，并在满足设计条件时将显著 NBS 子网络映射到本地空间资产，在项目根目录运行：

```powershell
python run.py --configs configs/SeedFC_Aseries_noGSR.yaml configs/SeedFC_Nseries_noGSR.yaml --start seedfc --function niid_figure --paper-config configs/niid_figure.yaml
```

先附加 `--dry-run` 可检查执行计划和首阶段输入，但不表示 G 的 mask/坐标/轮廓已经通过校验。省略 `--paper-config` 则使用 `configs/niid_figure.yaml`。G 启用且 `t0` 非空即按无约束整鼠标签置换运行；若设计不适用，请关闭 G。只绘制通过两方向共同 FWER 校正且三份空间资产一致的分量，mask 仅作背景与裁剪。资产与设计要求见 [NIID 配置说明](config.md#niid-论文图与空间面板-g)。新数值包支持[仅修改样式的 NIID 重绘](../plugins/function/niid_figure/README.md#rerender-without-computing-statistics)；旧候选表不可重绘为 NBS。常规报告入口与 Geometry 不变。

独立的 [NIID Identity 插件](../plugins/function/niid_identity/README.md) 也可在新 SeedFC A/N 批次启用。它在两组完成后读取新生成的 EdgeStore，发布 A–E 身份识别图与对应数表，不要求启用论文图插件，也不接受 `--paper-config` 作为身份图配置。

```powershell
python run.py --configs configs/SeedFC_Aseries_noGSR.yaml configs/SeedFC_Nseries_noGSR.yaml --start seedfc --function niid_identity
```

相对路径以当前 `run.py` 所在的工作树为根。入口不依赖 VS Code debug 或手工设置 PYTHONPATH。

```powershell
conda activate ID-mRSFC-ISOI
# 在本仓库根目录运行（包含 run.py 和 configs/）
python run.py --dry-run
.\run.ps1 --dry-run
```

`run.ps1` 默认调用已激活环境的 python，也可通过 `ISOI_PYTHON` 指定解释器。两种入口传递相同参数和退出码。命令行配置路径及系列 YAML 的数据路径相对项目根解析；论文 YAML 的 G/H 资产路径相对其自身目录解析。协调器按配置、阶段启动独立 worker。失败返回非零码，批次根的 `batch_summary.json` 保留执行状态。`--output-root` 指定批次的父目录，`--dry-run` 只打印计划和校验首阶段，不落盘。

## 阶段

| 阶段 | 输入 | 输出 |
| --- | --- | --- |
| preprocess | 每个 week/mouse/run 的 info.txt、img*.bin | Suite2p 校正、人工 atlas 配准、FiltDRR |
| fc | 分别计算的每次采集信号、ROI mask | 带 ROI 标签的周 FC 表、逐记录审计 |
| edges | FC 表及审计 | 完整 N×W×Run×E 边数组 |
| pairwise | edge store | 每分区、每 Run 的 N×N×W×W；阶段选择与逐鼠指标 |
| descriptive | edge store | 同日模式相关/RMS/偏移、03w 变化、同组 LOO 偏离、ΔFC/逐边方差 |
| stability | descriptive 与 edge store | 逐边方差分量与稳定性 |
| longitudinal | descriptive 与 edge store | 整鼠轨迹和网络随机斜率 |
| combined | edge store；strict/cover 选择规则 | P1 汇总 ID、shuffle、Phi/DP |
| statistics | 保存的 combined 数值 | 逐鼠自身匹配优势/百分位、重复测量统计与表 |
| report | 保存的 pairwise、combined、statistics 数值 | 阶段图、ID/edge 图、统计图及输入校验索引 |

默认 Aseries→Nseries，从 `fc` 连续执行；启用 SeedFC 的配置默认从 `seedfc` 开始。预处理含人工操作，必须显式指定。`--stage` 单阶段，`--start` 连续执行该阶段及后续阶段。后续单阶段需要已有上游结果时，用 `--resume-batch` 明确指定原批次；只重画图时优先用 `--from`，不会修改原批次。

```powershell
python run.py -c configs/Nseries.yaml --stage preprocess
python run.py -c configs/Nseries.yaml --stage fc
python run.py -c configs/Nseries.yaml --start edges --resume-batch "data/output/<fc批次>"
python run.py --from "data/output/<批次名>/<N系列目录>" --stage report --report-section combined
```

`report` 默认绘制所有已有数值结果；`--report-section` 可选 `pairwise/descriptive/stability/longitudinal/combined/statistics/all`，已启用的功能插件还可注册报告分节。combined 和 statistics 阶段不再直接绘图，统计数值统一写入 `results/statistics/`，原 `report/tables/` 中初版遗留文件不作为新流程输入。独立重绘从保存的结果读取。阶段相似性展示窗口改变阶段成员时，还会读取经校验的 edge store。FC 阶段仍可生成采集诊断图，生成逻辑位于 visualization，不在 FC 计算核心中。

幅度与拓扑分析（这些阶段续用指定批次）：

```powershell
python run.py --stage edges --resume-batch "data/output/<fc批次>"
python run.py --stage descriptive --resume-batch "data/output/<fc批次>"
python run.py --stage report --report-section descriptive --resume-batch "data/output/<fc批次>"
```

默认对每个 Run 及所有 Run 的 Fisher-z FC 均值分别计算欧式/RMS/1−r 距离、LOO ΔFC、群体离散度、逐边样本方差及 ROI/网络方向和贡献。`results/descriptive/` 保存两套队列的全部数值、选择规则和描述性离群示例；`report/descriptive/` 保存 PNG/PDF 和索引。参数和公式见 [配置与数据契约](config.md)。

## SeedFC 批次补充报告

```powershell
conda activate ID-mRSFC-ISOI
python run.py --configs configs/SeedFC_Aseries_noGSR.yaml configs/SeedFC_Nseries_noGSR.yaml --start seedfc
```

所有输入均启用 SeedFC 和 `plugins.function.seedfc_supplement.enabled` 时，完整报告批次在主流程和适用的 compare 完成后，按 atlas 生成补充报告。单系列完整批次也适用。单阶段和局部报告只执行指定工作。补充失败时，批次摘要记录失败原因和已生成的产物，可用如下入口读取保存的输出、另起新批次。

```powershell
python -m plugins.function.seedfc_supplement --outputs "<A输出目录>" "<N输出目录>" --atlas FourNetworks --config configs/SeedFC_Aseries_noGSR.yaml
python -m plugins.function.seedfc_supplement --outputs "<A输出目录>" "<N输出目录>" --atlas FourNetworks --config configs/SeedFC_Aseries_noGSR.yaml --redraw --numeric-source "<批次>/compare/results/seedfc_supplement/FourNetworks"
python run.py --from "<已有输出目录>" --stage report --report-section longitudinal --visualization-config "<绘图配置.yaml>"
python run.py --compare "<A输出目录>" "<N输出目录>" --visualization-config "<绘图配置.yaml>"
```

双系列补充数值和报告分别位于新批次的 `compare/results/seedfc_supplement/<atlas>/` 和 `compare/report/seedfc_supplement/<atlas>/`；单系列批次改放在系列根内。手动补算可用 `--destination` 指定新批次的父目录。数值清单核验 edge store、选项和产品散列；补充报告只重绘时须通过 `--numeric-source` 指定已有数值目录，源目录不改写。A/N compare 直接读取双方共有的 pairwise、descriptive 和 longitudinal 产物，输出按功能放在 `compare/results/` 和 `compare/report/`。

## 显式导入已有 FC

```powershell
python run.py -c configs/Aseries.yaml --stage edges --import-fc "F:\path\to\saved_output" --dry-run
python run.py -c configs/Aseries.yaml --start edges --import-fc "F:\path\to\saved_output"
```

每个导入源接受一套系列输出根目录或其 `correlation` / `Correlation` 子目录。双系列同批导入时使用 `--configs A.yaml N.yaml --start edges --import-fc <A源> --import-fc <N源>`；来源与配置按顺序一一对应。只读取可信本地 PKL；导入保持原字节，先核验全部表、范围、ROI 顺序及已有目标，再写入新批次。缺失单元格保留为缺失。格式损坏或源审计不一致直接失败，不会为了导入而改变鼠名单。没有源审计时从单元格重建，并注明来源资料缺失。

新路径使用小写 correlation。仅有历史大写目录时允许读取；在区分大小写的文件系统发现两个不同目录则报错。源配置、原始 FC SHA256 和审计被记录。导入路径本身不能证明 GSR/Suite2p 等处理等价，也不表示本次决定了正式主分析的预处理来源。

## 数据和分析口径

基础层不全局删鼠，不拆阶段，不平均 Run。不同分区分开保存；E 是固定 ROI 顺序下严格上三角的唯一边。F_r 为原始 FC，F_z 为边级有限截断后的 atanh。

pairwise 对每个 Run 的 F_z 边向量求 Pearson，r 与相似度 z 分开保存。S[i,j,u,v]=S[j,i,v,u]；指定周对面板通常不对称。同一份 FC 与自身的 r=1 保留以便检查，但 statistical_mask=False、S_z=NaN。缺失和常量模式不能产生零相似度。

阶段从完整 S 选择。阶段内只取 u<v；baseline 内无跨周结果；阶段间保留有方向的矩形周块。输出每周对的候选鼠、周间隔、逐鼠指标及其窗口平均。先算每个周对的排名再汇总，候选集合变化后重算。

本版同时输出 available_pair 和 fixed_window 两种队列。前者只要求本周对两端有效；后者要求所选窗口的所有周有效。没有引入尚未商定的最低有效周数。窗口平均是描述性结果，保留 n_valid_pairs/n_requested_pairs 和候选数范围；周对不作为独立动物。

combined 从 F_z 平均后重新计算相关，保留有效 P1 14 周、7+7 拆分与旧相似度 z 的 ±4 截断。Phi/DP 为兼容 P1 继续平均原始 FC 边；配对与 ID 共用，不重复 50 次相同计算。奇数长度变为不重叠的 floor/ceil 两组，记录组大小，不复用一周制造相同样本量。

## 时间含义和研究范围

00w 是注射第一周；03w 是研究指定的注射后参照，不能称健康基线。N 使用起病/早/中/晚时间窗，A 使用相同观察时间窗。时间窗标签不代表每鼠临床进度相同。

当前实现提供基础数组、幅度/拓扑、稳定性、纵向轨迹与网络随机斜率，以及兼容 combined。stability 对完整平衡队列估计逐边方差分量和条件稳定 ICC；longitudinal 提供动物 block bootstrap 轨迹区间、固定/可用队列对照及网络随机斜率诊断。残差模式的跨周识别、临床表型预测、非线性病程模型和信息性失访校正仍未实现。预处理沿用迁移模块，注册依赖 Suite2p 1.1.0；不因下游升级自动重做原始采集配准或 FC。

稳定性和纵向演化在 descriptive 后运行：

```powershell
python run.py --stage stability --resume-batch "data/output/<批次名>"
python run.py --stage longitudinal --resume-batch "data/output/<批次名>"
python run.py --stage report --report-section stability --resume-batch "data/output/<批次名>"
python run.py --stage report --report-section longitudinal --resume-batch "data/output/<批次名>"
```

首次升级先重建 edges/descriptive。也可使用 `--start descriptive` 连续运行后续全部阶段；这包含原 combined/statistics，不是仅运行新增两个模块。新阶段的方差模型、固定队列限制和输出详见 [数据契约](config.md)。

旧二进制读取器对缺帧的 unsigned 整数表示限制仍在；不能将 keepna 当成已验证的原始缺失保留方案。预处理实际固定采用 30Hz 输入、0.009–0.08Hz 带通、5Hz 输出；删除了未被实现读取的 bin/filter/robust 配置项，避免造成可配置的假象。

## 验证

```powershell
python -m unittest discover -s validation -v
```

幅度与拓扑检查包含独立公式恒等式、缺失与常量模式、ROI/网络贡献守恒及独立重绘。详细参数见 [数据契约](config.md)。


## 阶段矩阵与 A/N 合并展示

pairwise.summary_phases 指定 baseline、early、middle、late，周名单沿用 pairwise.phases。Run 独立保存，并额外计算所有有向 Run 对。results/pairwise/<atlas>/phase_similarity.npz 保存每个 Run 对、阶段对、队列和平均方法的 N×N 矩阵，以及每格有效周对数。correlate_mean_fc 先逐鼠在阶段内平均 Fisher-z FC 边，再做边模式 Pearson；mean_correlations 先计算各周对的模式 Pearson，再对 r 作算术平均。后者排除同鼠、同 Run、同周的同一采集自比较；baseline 同 Run 的自身对角线缺失，异鼠比较保留。前者同 Run 同阶段的自身对角线屏蔽。跨周自身相关仍保留，各矩阵格的有效周对数分别保存。

available_phase 要求各端点阶段在对应 Run 的全部周均有效；fixed_window 进一步要求四阶段窗口全部周在参与的 Run 中有效。缺失与常数模式保留为 NaN，计数随矩阵保存。

longitudinal 的 phase_subjects.csv 和 phase_dispersion.csv 汇总已算好的每周指标。阶段 LOO RMS 是每周 RMS 的均值，不先平均偏移向量。有符号偏离均值单独保存，允许方向抵消。每指标保留有效周数；阶段图是描述性均值，不平均逐周置信区间。

先运行各系列计算和 report，再使用 python run.py --compare <A输出目录> <N输出目录>。新批次的 `compare/report/core/` 保存统一坐标中的每周与四阶段 trajectories、方向热图和跨 Run 阶段矩阵。A/N 使用固定颜色，Run 使用固定点形，模式相关色条在 [-1,1] 的理论范围内由配置决定，方向 RMS 两侧共用非负色条。各组 LOO 模板分别计算。
