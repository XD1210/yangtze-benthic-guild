# 随附数据的来源

各文件的许可和署名要求见[数据授权声明](LICENSE-DATA.md)。

## 瓦登海 2019 年公开复算材料

[`macrozoobenthos_wadden_sea_2019.csv`](macrozoobenthos_wadden_sea_2019.csv) 是 Dewenter 等发表的大型底栖动物原始调查数据。请引用 [Dryad 数据集（DOI 10.5061/dryad.g4f4qrfvd）](https://doi.org/10.5061/dryad.g4f4qrfvd)。随附文件来自 [Zenodo 归档](https://zenodo.org/records/10306338)，归档标注 CC0 1.0。文件的 MD5 与归档记录一致，转换脚本另用 SHA-256 校验原始字节。采样设计和资料解释见 [原论文](https://doi.org/10.1002/ece3.10815)及数据集说明。

| 校验算法 | 值 |
| --- | --- |
| MD5 | `0602c9416d4f56695f3679afb7554308` |
| SHA-256 | `84ade7a8340ef97dde1ebab8af292347b032cb1dcf2738b946604f259064b30c` |

[`wadden-traits.csv`](wadden-traits.csv) 是本项目为 58 个调查类群整理的复算性状表。摄食赋值主要参考[软底底栖动物性状数据库](https://doi.org/10.34894/Z43J6I)，M/R 评分主要参考 [Queirós 等的补充材料](https://doi.org/10.1002/ece3.769)。表中逐行保留资料链接、参考类群名和匹配类型，供核查同名、异名、同属替代和待核记录。`weight_5` 采用旧版兼容列名，读取时按杂食组处理。CC0 声明对应上面的瓦登海调查数据。

## 去标识说明

长江口数据1、长江口数据2 分别指长江口两处典型潮间带湿地的调查。为保护调查地与数据许可，原始样方资料不随仓库分发，正文与文件以中性编号指代；文献引用保留原题名与 DOI。

## 长江口数据2性状与分类对照

- [长江口数据2摄食复核表](changjiang2-traits.csv)由工作区 MacroTraits 双口径表及活动与搬运表生成。[M/R 情景表](changjiang2-traits-mr-scenario.csv)在相同摄食编码下为 16 个缺项类群提供带来源参照。调查原始样方在本地提供。[复算说明](../reproduce/README.md)
- [分类学快照](taxonomy_snapshot.csv)来自测试与修改包，其中河蚬属的同名冲突已有人工更正。[中文名对照库](vernacular_crosswalk.csv)采用工作区 2026-12-11 更新后的 228 条记录。模型读取已确认和较高分类层级的记录，使用快照补查其他精确名称。
- 数据保留各自的来源与使用条款。中国生物物种名录 2023 v1.1 的公开数据条款为 CC BY-NC 4.0。[中国生物物种名录](https://www.gbifchina.org.cn/resource?r=chinacol2023&v=1.1) · [WoRMS](https://www.marinespecies.org/)
