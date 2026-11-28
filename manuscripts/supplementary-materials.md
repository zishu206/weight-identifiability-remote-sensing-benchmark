% 第二轮修订补充材料

本补充材料将直接参数恢复、事后诊断和预测性能分层报告。CSV保留全部组合，不以代表性行替代完整结果。五个新增重复是独立split/response实例；原核心三个种子仅表示算法初始化变异；第二轮非零缓冲拟合不覆盖原始结果。

## 表S1—S12：沿用的完整结果

| 表 | 文件与内容 |
|---|---|
| S1 | Table_S1_original_core_all_combinations.csv：原核心120个模型–机制–协议组合及算法种子变异 |
| S1b | Table_S1b_explicit_weight_direct_rmse.csv：所有显式约束权重的直接RMSE，含单调链接 |
| S2 | Table_S2_five_independent_repeats_all_combinations.csv：五个独立数据–响应重复的全部120个组合 |
| S3 | Table_S3_rank_and_topk_all_diagnostics.csv：全部Spearman、Top-1、Top-3及诊断记录 |
| S4 | Table_S4_all_stress_conditions.csv：48个压力条件的全部模型、诊断和重复 |
| S5 | Table_S5_threshold_and_truncation_sensitivity.csv：R²/余弦阈值及正部截断敏感性 |
| S6 | Table_S6_explanation_only_repeats_raw.csv与Table_S6b_explanation_repeat_summary.csv：固定拟合后的解释算法重复及汇总 |
| S7 | Table_S7_oracle_known_and_estimated_parameters.csv：oracle已知量、待估量、初始化、目标和优化器；S7b保存五重复全部起点 |
| S8 | Table_S8_discrete_response_optimization.csv与Table_S8b_all_optimization_starts.csv：三水平离散响应优化及全部起点 |
| S9 | Table_S9a_multivariate_shift_support.csv与Table_S9b_shift_response_scale_and_errors.csv：联合分布支持、响应方差、RMSE与R² |
| S10 | Table_S10a—S10c：最小值分支激活、分层误差及非正交函数分支贡献 |
| S11 | Table_S11_input_channel_metadata.csv：输入通道可确认元数据与明确缺失字段 |
| S12 | Table_S12_nearest_neighbour_comparison.csv：最近邻研究的对象、输入、空间协议与本文差异 |

## 表S13：分析总体映射

文件：Table_S13_analysis_population_map.csv。

| 分析总体 | 拟合数 | 诊断记录数 | 实验单位 |
|---|---:|---:|---|
| 原三算法种子核心 | 360 | 540 | 一个数据—响应实例；三个算法种子 |
| 五独立split/response重复 | 600 | 900 | 五个独立split/response；模型种子101 |
| 仅解释重复 | 0次新拟合 | 600 | repeat-0固定模型上的五个解释种子 |
| 五重复空间分区 | 45 | 75 | 五个空间分区 |
| 压力实验 | 720 | 1,200 | 每条件五个响应或抽样重复 |
| 第二轮非零缓冲 | 450 | 675 | 与五重复匹配的split/response；0缓冲复用 |

这些总体不得混为同一分母。132/90筛查计数仅来自原线性、单调链接和非线性加性核心记录。

## 表S14：直接恢复不确定性与相对基线

- Table_S14a_direct_recovery_uncertainty.csv：28个同尺度机制—协议—模型组的五重复中位数、范围、百分位bootstrap区间、NRMSE和skill。
- Table_S14b_per_fit_relative_metrics.csv：每次拟合的NRMSE、均匀基线skill、signed cosine和Spearman相关。

均匀向量RMSE为0.0353846154，零向量RMSE为0.0846713102。表1的20个组NRMSE_u中位数为0.019—0.123。10,000次重抽样种子为20300001；只有五个重复时，区间是粗糙描述而非渐近置信保证。

## 表S15：配对模型比较与偏差—方差

- Table_S15a_paired_model_comparisons.csv：线性机制Ridge、Elastic Net和oracle按重复配对的中位差、均值差、SD、区间、$d_z$及方向计数。
- Table_S15b_bias_variance_decomposition.csv：逐通道MSE汇总为偏差和重复间方差，使用分母5的描述性分解。

Ridge—oracle四协议配对中位差区间均跨0；Elastic Net相对oracle在四协议的五个配对中均较大。线性Elastic Net偏差占MSE的86.8%—96.7%，不支持只凭小RMSE作简单模型排序。

## 表S16：仅解释与跨拟合变异

文件：Table_S16_explanation_variance_comparison.csv。

仅保留60个具有匹配解释-only记录的GAM、MLP和随机森林组。55组的仅解释余弦SD小于跨独立拟合SD，SD比值中位数为0.282867。五个例外均位于NLI选择偏移，包括四个GAM组和一个随机森林置换组。未匹配行不计为独立拟合。

## 表S17：空间缓冲拟合与预测

- Table_S17a_buffer_direct_recovery.csv：0、1、2、4缓冲下同尺度直接RMSE中位数和范围。
- Table_S17b_buffer_prediction.csv：全部机制—模型的R²、响应RMSE和清洁函数RMSE。
- Table_S17c_buffer_diagnostics.csv：主诊断余弦和诊断—目标RMSE。

线性直接RMSE中位数：

| 模型 | 0切片 | 1切片 | 2切片 | 4切片 |
|---|---:|---:|---:|---:|
| Ridge | 0.001563 | 0.001113 | 0.001305 | 0.002845 |
| Elastic Net | 0.004241 | 0.004063 | 0.003925 | 0.004844 |
| Oracle | 0.001211 | 0.001163 | 0.001286 | 0.001530 |

缓冲作用非单调，且同时改变最近距离、空间支持和训练组成，不能解释为纯距离—反应定律。

## 表S18：空间覆盖、最近距离与相关图

- Table_S18a_buffer_coverage.csv：各缓冲的训练切片数和保留比例。
- Table_S18b_nearest_distances.csv：训练到validation/test的最近距离，单位已由像元转换为切片。
- Table_S18c_spatial_distance_correlation.csv：1—8切片距离的PC1和13通道切片对相关。
- Figure_S1_spatial_distance_correlation.png/pdf：PC1与全通道相关图。

| 缓冲（切片） | 训练切片数中位数 | 保留比例范围 | 最近距离最小值 | 最近距离中位数的跨重复中位数 |
|---:|---:|---:|---:|---:|
| 0 | 438 | 100% | 1 | 1.5—2 |
| 1 | 270 | 56.22%—61.87% | 2 | 3 |
| 2 | 100 | 21.43%—30.59% | 3 | 5 |
| 4 | 19 | 1.44%—6.62% | 5 | 16 |

PC1相关由距离1的0.898497降至距离8的0.157021；13通道相关中位数由0.861224降至0.119196。相关图是描述性诊断，不是拟合变异函数或空间独立证明。

## 表S19：切片级地理边界

- Table_S19_tile_geographic_bounds.csv：全部771个共同域切片的GR、GC、源栅格像素起止位置、四至经纬度和中心坐标。
- spatial_reference_mapping.json：CRS、affine、切片索引到全局像元及经纬度的完整映射规则。
- 共同域并集范围为120.170061—120.997948°E、21.958688—24.890789°N。

## 最终记录与复现脚本

最终分析记录位于 `analysis/final/`，包括：

- `buffer_fit_records.csv`：450次非零缓冲拟合及所有起点摘要；
- `buffer_results.csv`：675条模型—诊断记录；
- `buffer_vectors.csv`：8,775条诊断向量；
- `buffer_split_diagnostics.csv`：逐重复的切片、距离和覆盖记录；
- `buffer_run_summary.json`：完成状态、行数、原结果未覆盖和留出响应一致性；
- `analysis_design.md`：运行前冻结的缓冲、种子和比较规则；
- `run_buffer.py`、`analyze_static.py`、`analyze_buffer.py`、`plot_final.py`、`reproduce.py`：运行、分析、绘图与一键复现脚本；
- `reference_verification.json`：29条文献双向引用核查及已核出版方页面/未逐条重检边界；
- `source_geotiff_metadata.json`：13波段源GeoTIFF的CRS、affine、边界、波段名称和数据类型；
- `spatial_reference_mapping.json`：切片索引、全局像元坐标和经纬度之间的机器可读映射。

## 数据缺口与边界

common_domain.npz本身不保存CRS和affine，但来源13波段GeoTIFF已核验为WGS 84（EPSG:4326），并保留完整六参数affine；表S19已实现全部切片的经纬度边界映射。表S11已补入逐通道源产品、时相支持、传感器、原生分辨率和关键公式；其中地质矢量的具体版本日期、部分静态产品的发布日期仍未在共同域阵列中保存。若需米制距离，仍需另行投影或大地测量转换。公共仓库、release、许可证和本项目DOI仍须作者提供。
