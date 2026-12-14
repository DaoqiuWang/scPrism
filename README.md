# scPrism · 0.1.0

Reproducible single-cell plots for Seurat objects and data frames, built with ggplot2.

面向单细胞数据的 R 绘图包。可以直接传入 Seurat 对象、每行一个细胞的宽表，或差异表达结果表。图形返回 ggplot，包含独立计数面板或图例的组合图返回 patchwork。可以继续修改标题、主题和尺寸。

![Marker effects, cell identities and expression in simulated data](man/figures/overview.png)

[下载首版安装包与离线图册](https://github.com/DaoqiuWang/scPrism/releases/tag/v0.1.0) · [查看 14 张示例的 R 代码](inst/examples/gallery.R) · [报告问题](https://github.com/DaoqiuWang/scPrism/issues)

## 从 GitHub 安装

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("DaoqiuWang/scPrism")
library(scPrism)
cell_map(sc_demo(), outline = "density")
marker_effect_plot(sc_demo("markers"), label_n = 1)
```

## 使用本地安装包

Windows、R 4.5.x 可用随附的 ZIP，保留压缩状态。在 R 里运行下列代码，选择 `scPrism_0.1.0.zip`。缺少依赖时需要访问 CRAN。

```r
pkgs <- c("dplyr", "ggplot2", "ggrepel",
          "patchwork", "rlang", "scales", "withr")
need <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(need)) install.packages(need)
install.packages(file.choose(), repos = NULL, type = "win.binary")
library(scPrism)
marker_effect_plot(sc_demo("markers"), label_n = 1)
```

其他平台或 R 版本请用源码包。R 至少为 4.1，ggplot2 至少为 3.5.0，patchwork 至少为 1.2.0。先准备上面的依赖，再用以下命令选择 `scPrism_0.1.0.tar.gz`。

```r
install.packages(file.choose(), repos = NULL, type = "source")
```

包内有 14 个离线示例。只需加载一次脚本，图形会放入名为 `figures` 的列表。脚本还会创建 `cells`、`markers`、`genes`、`panels` 和 `pal` 等示例变量，下例将它们隔离在独立环境中。

```r
library(scPrism)
demo_env <- new.env()
sys.source(system.file("examples", "gallery.R", package = "scPrism"), envir = demo_env)
names(demo_env$figures)
demo_env$figures$matrix
ggplot2::ggsave("matrix.pdf", demo_env$figures$matrix, width = 8.6, height = 5.1)
```

## 从自己的数据开始

### 多组 marker

`marker_effect_plot()` 延续 scMarkerViz 的列名识别、阈值判断、按组指定标签和横竖布局。默认识别 `gene`、`cluster`、`avg_log2FC` 和 `p_val_adj`，同一角色匹配到多列时请显式指定。每组按正负方向分别选取绝对效应最大且满足条件的两个基因。默认阈值为绝对效应 ≥ 0.25 且校正 P ≤ 0.05。灰点表示没有同时满足条件，包含缺失 P 值的记录。

```r
library(scPrism)
m <- sc_demo("markers")  # 换成自己的 FindAllMarkers 结果
marker_effect_plot(m, label_n = 2, layout = "horizontal")
marker_effect_plot(m, label = "custom",
                   label_genes = list(NK = c("GNLY", "NKG7"), B = "MS4A1"))
marker_contrast(m, ncol = 3, significance_by = "p_adjust")
```

- 新版默认 `point_layout = "density"`，点只沿分组方向展开。色带默认放在数据区外。要近似早期布局可用 `point_layout = "spread", band_position = "center", label_n = 5`。居中色带会覆盖部分小效应。
- 指定 `effect_limits` 时使用坐标缩放并切换为轴标签。组名较长时优先用横版。环形布局以中心色环表示分组，适合概览，精确读值请用直角坐标。
- 只有原始 P 值时设 `significance_by = "p_value"`。只有效应值时设 `"none"`，此时颜色只代表效应阈值。缺失基因名、分组名或非有限效应会警告并移除该行。
- `marker_contrast()` 横轴为 `(pct.1 - pct.2) × 100` 个百分点，输入为 0 到 1 的比例。纵轴为效应值，默认仅用效应阈值区分方向。

### Seurat 与宽表

读取 Seurat 对象需要 SeuratObject。示例假设已有对象 `obj`，含 UMAP、分组列 `celltype` 和样本列 `orig.ident`。把这些名称换成你的实际字段。缺少 celltype 时可用 `group_by = "ident"` 读取当前 Idents。

```r
genes <- c("CD3D", "MS4A1", "LYZ", "NKG7")
cell_map(obj, group_by = "celltype", outline = "density")
feature_map(obj, genes, assay = "RNA", layer = "data", ncol = 2)
dot_matrix(obj, genes, group_by = "celltype", cluster_groups = TRUE)
expression_heatmap(obj, genes, group_by = "celltype", split_by = "orig.ident")
cell_composition(obj, sample_by = "orig.ident", group_by = "celltype")
expression_tracks(obj, genes, group_by = "celltype", bins = 80)
```

对 Seurat，按细胞名对齐表达、元数据和降维结果，只把所选基因转成稠密矩阵。默认使用当前 assay 中的 `data` 层。仅有 counts 时请明确写 `layer = "counts"`。v5 存在多个拆分层时需要先在对象副本上按分析目的合并层或提取目标细胞，包不会擅自挑选一个样本。数值型元数据与基因重名时优先使用元数据，建议先改名消除歧义。

宽表用一列表示一个基因，一行表示一个细胞。可用 `.cell` 存唯一条码。默认分组按 `ident`、`cluster`、`seurat_clusters`、`celltype`、`cell_type` 依次查找。降维列可写成 `UMAP_1` 和 `UMAP_2`，也可传 `reduction = c("x", "y")`。分类变量按因子水平排列，普通字符按首次出现排序。要跨子集固定颜色，先从全量数据构建命名颜色向量。

```r
cells <- sc_demo()
pal <- prism_palette(levels(cells$cluster))
cell_map(cells, palette = pal, split_by = "condition", axes = "first")
cell_map(cells, palette = pal, highlight = c("B", "NK"), outline = "density")
cell_scatter(cells, palette = pal, id_by = "seurat_clusters")
panel <- list(Lymphoid = c("CD3D", "MS4A1", "NKG7"), Myeloid = "LYZ")
dot_matrix(cells, panel, input_scale = "log1p", group_palette = pal)
expression_summary(cells, panel, input_scale = "log1p", transform = "mean")
```

## 图上的量怎么读

- 气泡面积表示检出比例。默认检出定义是原始输入值大于 0。零比例不绘点。分组摘要表保留 `n`、`mean`、`pct` 和着色值 `value`，可用 `expression_summary()` 核对。
- `input_scale = "auto"` 仅在 Seurat 的 data 层对基因表达先做 expm1 再求均值。宽表默认直接求均值。示例宽表为 log1p 表达，所以汇总时显式设置 `input_scale = "log1p"`。如果 data 层采用其他变换，请按实际情况指定。
- 均值热图和气泡图默认对每个基因的组均值做 z 标准化，不按组大小加权。拆分样本后使用全部已观测组合计算，缺失组合不补成零。聚类作用于截色前的统计量，采用欧氏距离和完全连接。常数特征的标准化值为 0。
- `feature_map()` 默认共用色标，`scale_by = "feature"` 适合观察每个基因在不同细胞中的相对分布，跨基因颜色不能直接比较。`quantile` 只截颜色，不丢细胞。
- `cell_map(outline = TRUE)` 绘制凸包。`outline = "density"` 使用平滑密度边界，默认包含约 94% 的估计概率质量。极小群体会回退到凸包。轮廓仅供观察，不能解释为置信区间。
- `cell_composition()` 按样本内总细胞数计算比例。跨样本色带连接相同类别，不表示细胞迁移或谱系。可设 `flow = FALSE`，或用 `measure = "count"` 展示绝对数量。
- `expression_tracks()` 默认按组保留输入行顺序。指定 `order_by` 可按数值列重排，`bins` 是每组最多显示的分箱数。单细胞热图在全部细胞间按基因标准化，再按箱取均值。大对象请先选定所需基因和细胞，分箱减少绘制量，取数仍需内存。

## 函数索引

| 任务 | 函数 |
|---|---|
| 比较各组 marker 的效应量、检出率差异 | `marker_effect_plot()`、`marker_contrast()` |
| 查看细胞群、表达分布和簇编号 | `cell_map()`、`feature_map()`、`cluster_key()` |
| 统计细胞数和样本组成 | `cell_scatter()`、`cell_composition()` |
| 核对均值与检出率，用气泡或色块展示 | `expression_summary()`、`dot_matrix()`、`expression_heatmap()` |
| 按细胞顺序绘制表达轨迹和热图 | `expression_tracks()` |
| 生成示例数据，设置颜色和主题 | `sc_demo()`、`prism_palette()`、`theme_prism()` |

## 来源与维护

从 [scMarkerViz 0.1.1](https://github.com/DaoqiuWang/scMarkerViz) 延续 marker 数据校验、排布、标签和测试。选题参考了 [scRNAtoolVis](https://github.com/junjunlab/scRNAtoolVis) 的绘图场景。scPrism 使用独立的函数接口和绘图实现。许可信息在 `LICENSE` 和 `inst/NOTICE` 中。示例数据为模拟数据，包内不含上游对象。

开发时进入源码目录，执行 `roxygen2::roxygenise()` 更新帮助，`testthat::test_local()` 运行测试。建议在上级目录用 `R CMD build scPrism` 和 `R CMD check --no-manual scPrism_0.1.0.tar.gz` 复核。
