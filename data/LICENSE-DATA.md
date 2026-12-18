# 数据授权与署名

根目录的 MIT 许可证适用于本项目的代码、测试和文档。数据文件按下表提供，项目整理部分的授权仅覆盖项目组有权授权的内容。

| 文件 | 许可与使用条件 | 来源 |
|---|---|---|
| `macrozoobenthos_wadden_sea_2019.csv` | CC0 1.0。建议引用数据集。 | Dewenter 等（2023）。[Dryad DOI 10.5061/dryad.g4f4qrfvd](https://doi.org/10.5061/dryad.g4f4qrfvd) · [标明 CC0 的 Zenodo 归档](https://zenodo.org/records/10306338) |
| `wadden-traits.csv` | 项目组整理部分采用 MIT。上游资料依各自条款使用，表中保留逐类群出处。 | [软底大型底栖动物性状数据](https://doi.org/10.34894/Z43J6I) · [Queirós 等的 M/R 参考](https://doi.org/10.1002/ece3.769) |
| `changjiang2-traits.csv`、`changjiang2-traits-mr-scenario.csv` | 项目组整理部分采用 MIT。上游资料依各自条款使用。情景表中的参照评分由项目组整理。 | Beauchard 与 Soetaert 的 [MacroTraits 论文](https://doi.org/10.5194/essd-18-8497-2026)和[数据库](https://doi.org/10.5281/zenodo.24318255)，以及项目组活动性与再搬运评分表。 |
| `taxonomy_snapshot.csv` | 项目组核查表含 WoRMS 记录节选。WoRMS 网站条目适用其公布的 CC BY 条款，使用时按站方格式署名。完整数据库再分发另有条件。 | [WoRMS 使用与引用条款](https://www.marinespecies.org/about.php) · [WoRMS DOI 10.14284/170](https://doi.org/10.14284/170) |
| `vernacular_crosswalk.csv` | CC BY-NC 4.0。对照表包含项目组匹配与审核，使用时注明来源、许可证及改动。商业目的使用须另获授权。 | 中国科学院发布的《中国生物物种名录 2023》v1.1，GBIF UUID `7e276a96-73ea-4efc-8ffb-e74ef573ef6c`。另保留表内 WoRMS 等逐行来源。[名录及权利声明](https://www.gbifchina.org.cn/resource?r=chinacol2023&v=1.1) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) |

## 使用中文名对照库

模型默认读取随附的 `data/vernacular_crosswalk.csv`。只省略命令行的 `--crosswalk` 参数时，模型仍会读取默认文件。若使用不含该数据的副本，模型会提示并仅用 `taxonomy_snapshot.csv`、输入表里的学名和别名配置继续解析。也可通过 `--crosswalk` 提供有相应用途授权的对照表。

引用中文名对照库时，请保留 The Biodiversity Committee of Chinese Academy of Sciences（2024）、*Catalogue of Life China 2023 Annual Checklist* v1.1、CAS、来源链接和许可证，并注明项目组对照处理。使用 WoRMS 匹配记录时，请保留 WoRMS Editorial Board、访问日期和 DOI。瓦登海原始调查数据建议引用 Dewenter 等（2023）的数据集。 [名录推荐引用](https://www.gbifchina.org.cn/resource?r=chinacol2023&v=1.1) · [WoRMS 推荐引用](https://www.marinespecies.org/aphia.php?p=cite) · [瓦登海数据集](https://doi.org/10.5061/dryad.g4f4qrfvd)

证据配置 config/feeding_references.json 中各项附原资料链接。功能编码及外推为本项目解释。上游文献及数据库按各自条款使用，分类名称的来源见中文对照库和分类学快照。
