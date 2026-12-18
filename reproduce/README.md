# 复算长江口数据1、瓦登海和长江口数据2

在 `v0.46` 目录运行以下命令。Python 版本要求与模型相同。可用 `--output-dir` 指定本地输出目录。瓦登海和长江口数据2默认输出至 `local/reproduction/`。

## 长江口数据1 2019 年实测示例

2019 年 5 月和 10 月调查均覆盖 S1–S3 的光滩与植被区，每个站位—生境有 4 个样方。春秋共 12 个单元、48 个样方、1,187 个体，其中 1,175 个体可配对称重（99.0%）。2024 年有 74 个样方，春秋站位有所不同，春季 B2 无可用称重。2023 年现有资料为 11 月单批调查。

```powershell
python reproduce/build_changjiang1.py --year 2019 --check-expected `
  --archive-2019 "../数据参考/2019 长江口数据1调查样品数据.zip" `
  --observations "../长江口大型底栖动物摄食分工_第一版.xlsx" `
  --feeding "../长江口底栖摄食诊断_MacroTraits双口径.xlsx" `
  --bpc "../outputs/bioturbation-20261208/长江口底栖活动性_沉积物搬运与生物量.xlsx"
```

上例使用代称。请将压缩包路径替换为本地实际路径。若原工作簿的「区域」列使用原地名，需增加 `--source-region "原表区域名"`，两个工作簿按该值筛选，输出仍使用长江口数据1。复算 2024 年时改用 `--year 2024`，移除 `--archive-2019` 及其路径和 `--check-expected`。

脚本用「样方台账」和「正计数明细」核对样方及个体数，用「站位批次功能」核对单元总数与面积，再按批次、站位、生境、样方和类群接入「称重配对」。2019 年逐样方与原表核对，补入旧整理表遗漏的 19 个昆虫幼虫，继续归入未知摄食组。16 个可核对称重栏类群名，3 个因称重栏缺类群名，质量留空。春季 S2 光滩的 `光5右` 对应称重栏 `光5`。春季 S3 植被区原表区分「沙蚕1」和「沙蚕2」，沿用整理表的「沙蚕」标签并保留合计。脚本也支持 `--year 2023` 和 `--year 2024`，这两年使用核验后的整理表。

### 默认文献优先模式

脚本从「证据调整组权重」读取初始权重，随后调用模型默认的 `literature` 模式，应用名录中的种级参考和符合条件的间接推断。可选摄食先验保持关闭。谭氏泥蟹在本组数据仍按沉积食，M/R 沿用工作区评分，缺值保留。结果默认保存在 `local/changjiang1-2019/` 或相应年份目录，含 samples.csv、traits.csv、result.csv、guild-audit.csv 和 unresolved.csv。原始工作簿和逐样方数据不随程序分发。

`--check-expected` 按批次、站位和生境匹配[2019 年预期结果](../examples/changjiang1-2019-expected.csv)，核对 12 行 × 9 列。缺单元、重复单元或字段值不符时返回错误。仅在复核随附的 2019 年数据时启用。

| 默认 literature 结果 | 2019 春秋 | 2024 春秋 |
|---|---:|---:|
| 单元数／样方数 | 12／48 | 10／74 |
| 可配对称重个体 | 1,175/1,187（99.0%） | 1,210/1,432（84.5%） |
| 个体数口径为碎屑利用型 | 10/12 | 10/10 |
| 配对质量口径为碎屑利用型 | 9/12 | 6/9 |
| 两套标签相同（含两者皆待判） | 9/12 | 6/9 |
| M/R 性状覆盖率中位数 | 28.6% | 26.8% |
| 兼具底床再搬运潜力 | 4 | 1 |

2024 年春季 B2 缺少可用称重，质量统计和标签对比均只计 9 个可比较单元。2019 年 10 月 S2 光滩的沉积／碎屑食占个体数 78.7%，植食／刮食占配对质量 79.1%，两种口径分别判为碎屑利用型和生产耦合型。可在 guild-audit.csv 中核查无齿螳臂相手蟹的摄食分组，该类群从输入的捕食／食腐改为植食／刮食。

### 复核旧口径

先执行上面的默认复算，再使用相同的样方和性状表单独生成对照文件。

```powershell
python src/diagnose.py --reference-mode input `
  --samples local/changjiang1-2019/samples.csv `
  --traits local/changjiang1-2019/traits.csv `
  --output local/changjiang1-2019/result-input.csv
```

旧口径下，2019 年个体数和配对质量分别有 9 和 4 个碎屑利用型单元，两套标签相同的有 7 个。旧结果仅用于对照。[验证记录与口径差异](../docs/validation.md)

## 瓦登海 54 个单元

```powershell
python reproduce/build_inputs.py wadden
```

脚本校验随附原表，生成 `wadden-samples.csv`，读取随附性状表，再运行 `src/diagnose.py`，得到 `wadden-result.csv`。原表、性状表出处和校验值见[数据说明](../data/README.md)。

原表 `island` 映射到 `region`，年份与 `season` 拼为 `batch`，`transect` 和 `station` 拼为站位。`measurementID` 为样芯编号，`scientific_name` 为类群名。`abundance` 为个体数，`biomass_g` 是记录所含个体的湿重总量。每个样芯用 0.0078 m²，同一样芯内同类群的分行合计。已知湿重的上下界相等，缺测湿重保持为空。有一条 Spiekeroog 春季的 *Manayunkia aestuarina* 按样芯编号 `Sp_TC_IV_spr_87` 从 C–II 归到 C–IV。复算应得到 162 个样芯、1,810 条长表记录、32,252 个体和 54 个站位—季节单元。

## 长江口数据2 72 个单元

长江口数据2数据由有权使用工作簿的人员在本地提供。支持两种输入方式，任选一种。

如果已把站表导出为 UTF-8 CSV，可以使用纯标准库运行。准备四批站表，批次日期为 `20221125`、`20230401`、`20230715`、`20230928`，每批包含 `D2-A`、`D2-B`、`D2-C`、`D2-D`、`D2-E`、`D2-F` 六个站。用 `批次-站位.csv` 命名文件，如 `20221125-D2-E.csv`。保留原站表位置，第一行 **B–M** 列为 12 个样方的编号，第 2–63 行 **A** 列为类群名，**B–M** 列为逐样方个体数，**S–AD** 列为按同样顺序记录的质量（克）。由左至右每四列对应低、中、高潮位，各样方面积 0.0625 m²。空样方保留为 0 个体，`<x` 转为质量区间 `[0, x]`，缺测和记录为零的质量留空。

```powershell
python reproduce/build_inputs.py changjiang2 --changjiang2-exports local/changjiang2-stations --changjiang2-traits data/changjiang2-traits.csv
```

若已安装 `xlrd`，也可读原始 `.xls` 调查压缩包。压缩包中四个调查工作簿的文件名以 `2022.11.25`、`2023.04.01`、`2023.07.15`、`2023.09.28` 开头。已有 `xlrd` 安装在独立目录时可加 `--xls-library 路径`。核心模型、瓦登海路径、长江口数据2 CSV 路径均无需 `xlrd`。

可用符合[模型输入格式](../docs/methods.md)的 `--changjiang2-traits`，也可提供两份原始性状来源，由脚本生成模型性状表。

| 选项 | 本地来源与字段 |
| --- | --- |
| `--changjiang2-feeding` | `长江口底栖摄食诊断_MacroTraits双口径.xlsx` 的 `AphiaID与编码对照`，或该页单独导出的 UTF-8 CSV。使用 A 列的类群名和 P 列的证据调整组权重。 |
| `--changjiang2-bpc` | `长江口底栖活动性_沉积物搬运与生物量.xlsx` 的 `类群性状及证据`，或该页单独导出的 UTF-8 CSV。使用 B 列的类群名和 P–S 列的 M 下界、M 上界、R 下界、R 上界。 |

由工作簿生成性状表时，启用 8 个摄食类群的复核口径。加 `--changjiang2-baseline` 可复算旧摄食权重。加 `--changjiang2-mr-scenario` 可为缺失 M/R 的类群采用带出处的参照分。也可直接用 `data/changjiang2-traits-mr-scenario.csv` 试算。工作簿路径会补采 MacroTraits 原库参考编号，单页 CSV 只提供该页已有的证据字段。

谭氏泥蟹延用 100% 杂食情景，拟沼螺延用 M2R1。样方导出保留原始类群名，模型读取 `config/aliases.json` 应用历史归并口径。复算应得到 288 个样方、850 条长表记录、3,605 个体和 72 个潮位带单元。输出文件为 `changjiang2-samples.csv`、`changjiang2-result.csv`，从两份性状来源转换时还会生成 `changjiang2-traits.csv`。

## 一条命令运行历史长江口数据2和瓦登海验证

```powershell
python reproduce/build_inputs.py both --changjiang2-archive local/changjiang2-source.zip --changjiang2-feeding local/changjiang2-feeding.xlsx --changjiang2-bpc local/changjiang2-bpc.xlsx
```

也可把上面的长江口数据2参数换成 CSV 方案的 `--changjiang2-exports` 和 `--changjiang2-traits`。两套调查都采用随版本发布的默认规则与别名配置，运行结束时分别核对 54 和 72 个输出单元。
