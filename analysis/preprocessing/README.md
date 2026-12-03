# 预处理脚本来源与边界

`GEE_TaiXi_candidate_indicator_extraction.js` 从本机既有研究目录复制，保留原始内容。脚本明确包含：

- Landsat 8/9 Collection 2 Level 2，2022-01-01—2023-12-31，QA_PIXEL 云/卷云/阴影/雪掩膜与反射率、热红外比例换算；
- Sentinel-1 IW、降轨、VV 中位数合成；
- Dynamic World V1 众数标签及固定类别映射；
- SRTM 坡度、地形起伏度和曲率；OpenLandMap 土壤容重与黏粒；
- 全研究区 2%–98% 分位数截断归一化、30 m / EPSG:4326 输出及分块导出。

必须保留的限制：脚本头部说明其导出 15 个候选波段，NLI 为占位栅格；最终 NLI 本地栅格化、最终 13 波段选择、源产品实际导出任务记录与部分静态产品版本日期仍需作者根据原始生产记录核对。因此该文件提高了可审查性，但本身不构成“从所有原始产品到最终 common_domain.npz 的完整一键重建”。
