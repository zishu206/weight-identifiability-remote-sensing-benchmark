# 双语论文数值回查

- 检查项：58
- 结果：全部通过
- 数据来源：`baseline_core_results.csv`、`baseline_perturbation_results.csv` 和双语当前稿。

|检查|实际值|期望/稿件值|结果|
|---|---:|---:|---|
|Linear/random Ridge direct RMSE|0.0017367000457214283|0.001737|通过|
|Linear/random constrained direct RMSE|0.0012643402748320227|0.001264|通过|
|Linear/spatial Ridge direct RMSE|0.0015554916734743238|0.001555|通过|
|Linear/spatial constrained direct RMSE|0.0016007451070491749|0.001601|通过|
|Nonlinear-additive/random constrained direct RMSE|0.0007137438721428034|0.000714|通过|
|Nonlinear-additive/random Ridge cosine|0.971551952629009|0.9716|通过|
|Nonlinear-additive/random BP gradient cosine|0.9819747224167185|0.982|通过|
|Main-mechanism high-prediction/low-alignment rows|132.0|132|通过|
|High-prediction/low-alignment rows: linear|43.0|43|通过|
|High-prediction/low-alignment rows: monotonic_logistic|48.0|48|通过|
|High-prediction/low-alignment rows: nonlinear_additive|41.0|41|通过|
|Screening rows: input_connection_strength|6.0|6|通过|
|Screening rows: additive_component_sd|18.0|18|通过|
|Screening rows: impurity_decrease|36.0|36|通过|
|Screening rows: BP permutation|36.0|36|通过|
|Screening rows: RF permutation|36.0|36|通过|
|interaction: unconstrained R2 range|[0.9509152627461859, 0.9594885243801444]|[0.9509, 0.9595]|通过|
|interaction: primary-diagnostic mean cosine range|[0.4081721682785153, 0.7570932518217282]|[0.4082, 0.7571]|通过|
|interaction: constrained cosine|0.9825448043959758|0.9825|通过|
|interaction: constrained direct RMSE|0.017202125739056863|0.0172|通过|
|noncompensatory_min: unconstrained R2 range|[0.9553633494016986, 0.9583872644122029]|[0.9554, 0.9584]|通过|
|noncompensatory_min: primary-diagnostic mean cosine range|[0.5263590196612064, 0.7480095132468345]|[0.5264, 0.748]|通过|
|noncompensatory_min: constrained cosine|0.9984265158701962|0.9984|通过|
|noncompensatory_min: constrained direct RMSE|0.005003521371853587|0.005|通过|
|Spatial folds: number of unique partitions|5.0|5|通过|
|Spatial folds: BP linear gradient median|0.9974916584616732|0.9975|通过|
|Spatial folds: BP linear gradient range|0.0143802531705578|0.01438|通过|
|Noise 0.05: BP median cosine|0.9914920690793336|0.9915|通过|
|Noise 2.0: BP median cosine|0.8213889642055563|0.8214|通过|
|Noise 0.05: Ridge median cosine|0.9999856589524921|0.99999|通过|
|Noise 2.0: Ridge median cosine|0.9832016115137953|0.9832|通过|
|Noise 0.05: Constrained median cosine|0.9999885286281899|0.99999|通过|
|Noise 2.0: Constrained median cosine|0.9883587945012212|0.9884|通过|
|n=250 BP R2 median: random_pixel|-0.6979197120815881|-0.698|通过|
|n=250 BP cosine median: random_pixel|0.7873044947262782|0.787|通过|
|n=250 BP R2 median: spatial_block|-0.647321274222133|-0.647|通过|
|n=250 BP cosine median: spatial_block|0.7534216671549817|0.753|通过|
|Three-level response: BP cosine|0.9909535673291415|0.991|通过|
|Three-level response: Ridge cosine|0.9411300581951312|0.9411|通过|
|Three-level response: Constrained cosine|0.49248102085188605|0.4925|通过|
|Chinese manuscript contains 0.001 74|True|True|通过|
|Chinese manuscript contains 0.001 56|True|True|通过|
|Chinese manuscript contains 0.001 26|True|True|通过|
|Chinese manuscript contains 0.001 60|True|True|通过|
|Chinese manuscript contains 132|True|True|通过|
|Chinese manuscript contains 0.000 714|True|True|通过|
|Chinese manuscript contains 0.9825|True|True|通过|
|Chinese manuscript contains 0.9984|True|True|通过|
|Chinese manuscript contains 5 166|True|True|通过|
|English manuscript contains 0.00174|True|True|通过|
|English manuscript contains 0.00156|True|True|通过|
|English manuscript contains 0.00126|True|True|通过|
|English manuscript contains 0.00160|True|True|通过|
|English manuscript contains 132|True|True|通过|
|English manuscript contains 0.000714|True|True|通过|
|English manuscript contains 0.9825|True|True|通过|
|English manuscript contains 0.9984|True|True|通过|
|English manuscript contains 5,166|True|True|通过|
