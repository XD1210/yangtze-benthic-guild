# 长江口潮间带底栖功能诊断 v0.46

本仓库以长江口两处典型潮间带湿地的实测数据为例（下文简称长江口数据1、长江口数据2），并附瓦登海公开数据复算。为保护调查地与数据许可，两处湿地的原始调查资料不随仓库分发，随附的是由此整理的性状表与示例结果。

该模型根据逐样方大型底栖动物调查记录，诊断站位或潮位带的生产耦合、碎屑利用与颗粒搬运潜力。输出主导类型、复合型候选、主要贡献类群、摄食编码敏感性和部分 BPc 覆盖率。

命令行版本为 `0.4.6`，输出 58 列。中文名对照库缺失时，模型使用分类学快照继续运行。[版本变更](CHANGELOG.md)

## 间接推断复核

生成报告后打开 `index.html`，在整站合并参考列点击首位类群，查看贡献排名和样方分布。切换个体数与配对质量可分别确定优先复核对象。下载 `contributions.csv` 查看全部站次和资料链接。两类占比的定义见[整站报告](docs/stations.md)。

## 全名录证据

v0.46 默认按文献资料修订摄食分组。在长江口名录两个工作表的 211 个原名中，98 个使用种级参考，111 个使用间接推断，2 个保留未归类。请同时报告间接推断占比。此统计按原名去重，包含同物异名和高阶记录。核名请保留随附中文对照表。

仅鉴定到拟沼螺属的记录保留属级。长江口资料对植食／刮食和表层碎屑食的分组有分歧，默认各赋 0.5，并比较分别赋 1 的结果。堇拟沼螺按异名核对种级资料，另比较悬浮食情景。分组权重表示模型假设，不能当作实测摄食比例。

默认 `--reference-mode literature`。与 `--reference-mode species` 和 `--reference-mode input` 分目录比较可检查推断影响。历史复算资料基于早期版本的规则，不能直接作为新默认值的验收结果。

## 运行示例

实测示例使用长江口数据1 2019 年 5 月和 10 月调查，覆盖 3 个站位的光滩与植被区，共 48 个样方、12 个站位—生境—批次单元。随附默认文献优先模式（`literature`）下这 12 个单元的判定结果，复算时读取工作区调查工作簿。[长江口数据1示例结果](examples/changjiang1-2019-expected.csv) · [复算命令与结果解读](reproduce/README.md#长江口数据1-2019-年实测示例)

### 快速检查

需要 Python 3.10 或更新版本，使用标准库。在本目录运行以下命令。

```powershell
python src/diagnose.py --samples examples/samples.csv --traits examples/traits.csv --output demo_result.csv --report-dir demo_report --guild-audit demo_audit.csv
```

先打开 `demo_report/index.html` 查看分工和站间比较。详见[整站指数和补充判读](docs/stations.md)。省略 `--report-dir` 可单独生成原有明细。

快速检查使用虚构样方和类群。[合成数据预期结果](examples/expected.csv)列出五个单元的判定和部分 BPc 状态。需提交新数据时，参照[输入字段与判据](docs/methods.md)整理两个 CSV。食源证据可通过 `--food-evidence` 单独提供。

新整理的样方表和性状表可填写 `scientific_name`，同时用 `taxon` 保存原标签。模型可按共同学名匹配名称不同的记录。中文名依据随附对照库精确查找，可用 `--crosswalk` 和 `--taxonomy` 指定新版。每个单元最多显示 5 个贡献最大的未归类类群。可用 `--unresolved-output unresolved.csv` 导出未解析类群。

默认使用[名录食性证据库](config/feeding_references.json)。可省略 `--traits` 单独进行摄食判读，此时无 M/R 评分，BPc 不可算。

用 `--infer-guilds` 为缺少性状行的类群试算属级或科级摄食先验，默认关闭。用 `--guild-audit guild-audit.csv` 查看学名、摄食权重与 `guild_source`。先验个体占比超过 30% 时，结果的 `inferred_high_share` 标为“是”。

## 本地验证

可在本目录用 `python -m unittest discover -s tests` 运行回归测试。实测验证覆盖长江口数据1 2019 年和 2024 年、长江口数据2与瓦登海共 148 个单元。2019 年复算时可加 `--check-expected` 核对随附结果。[v0.46 验证记录与默认口径影响](docs/validation.md)

瓦登海公开数据可用 `python reproduce/build_inputs.py wadden` 复算。历史长江口数据2验证使用本地调查工作簿或导出的站表。[各数据集的复算说明](reproduce/README.md) · [逐类群摄食性状敏感性](docs/sensitivity.md)

长江口数据2 2022 年 11 月 25 日的站位复算和论文优势度核对另有记录。[长江口数据2复算与论文核对](docs/changjiang2-check.md)

## 目录

| 路径 | 内容 |
|---|---|
| [src/diagnose.py](src/diagnose.py) | 逐样方汇总、摄食诊断、敏感性计算、部分 BPc 和逐单元输出 |
| [config/rules.json](config/rules.json) | 主导与复合判据、BPc 覆盖率和摄食编码情景 |
| [config/aliases.json](config/aliases.json) | 历史名称到现用名的映射 |
| [docs/methods.md](docs/methods.md) | 输入字段、计算口径、功能标签及其适用范围 |
| [docs/references.md](docs/references.md) | 相关论文、学位论文和数据发布入口 |
| [examples/](examples/) | 长江口数据1 2019 年实测示例结果和用于快速检查的合成数据 |
| [tests/](tests/) | 主导阈值、输入兼容性、名称合并和两套部分 BPc 口径的回归测试 |

当前程序复现四维诊断所用的原始指标与站位分工标签。长江口数据1历史报告中的批次百分位综合分及 231 组权重遍历，另见工作区历史报告。

## 代码与数据可得性

代码采用 MIT 许可证。`data/` 下的文件按各自条款提供。`vernacular_crosswalk.csv` 采用 CC BY-NC 4.0，商业目的使用须另获授权。数据副本省略该文件时模型仍可运行，中文名解析率可能下降。[软件许可证](LICENSE) · [数据授权声明](data/LICENSE-DATA.md)

项目仓库为 https://github.com/XD1210/yangtze-benthic-guild。瓦登海原始数据随附，长江口数据2与长江口数据1的逐样方调查使用本地资料复跑。[数据来源](data/README.md)

发布前在两目录的父目录运行以下命令。脚本校验源码、配置、数据、示例、测试和文档，每个文件按字节计算 SHA-256。发现差异时返回非零状态。

```powershell
python v0.46/scripts/check_release.py v0.46 yangtze-benthic-guild
```


报告末尾可下载逐类群食性证据及逐样点审计。[证据优先级、局限和对照运行](docs/stations.md#食性证据与补全对照)
