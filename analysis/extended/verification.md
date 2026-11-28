# 修订新增结果独立复核

状态：**passed**；通过 26/26 项。由保存的11,700条原始诊断向量独立重算900组余弦和直接RMSE，不由生成函数自校验。

最大绝对误差：正部归一化 0；正部余弦 0；带符号余弦 0；中心化余弦 0；直接RMSE 0。

600次拟合、900条诊断、600条解释算法重复、500个oracle优化起点均已核对。

|检查|结果|
|---|---|
|run_status|通过|
|fit_count|通过|
|fit_key_unique|通过|
|five_repeats|通过|
|120_fits_per_repeat|通过|
|diagnostic_count|通过|
|diagnostic_key_unique|通过|
|vector_rows|通过|
|explanation_rows|通过|
|explanation_repeat_zero_only|通过|
|five_explanation_repeats|通过|
|r2_fit_result_consistency|通过|
|rmse_fit_result_consistency|通过|
|vector_groups_recomputed|通过|
|positive_normalization|通过|
|positive_cosine_recomputed|通过|
|signed_cosine_recomputed|通过|
|centered_cosine_recomputed|通过|
|direct_rmse_recomputed|通过|
|500_oracle_starts|通过|
|five_starts_each|通过|
|start_loss_finite|通过|
|optimizer_success_flag_consistent|通过|
|discrete_rows|通过|
|discrete_start_records|通过|
|threshold_sensitivity_rows|通过|
