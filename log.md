# Monocle 开发记录（log.md）

> 本文件记录 Monocle 项目的开发过程与关键信息。**只需读取本文件即可复现项目功能**。后续开发若有调整，请及时更新本文件（追加到「更新记录」区）。

---

## 1. 项目目标

- **项目**：`monocle` —— R 单细胞 RNA-Seq 分析包（Bioconductor 发布仓库 `monocle-release`）。
- **版本**：2.9.0（`DESCRIPTION`），日期 2017-04-13，作者 Cole Trapnell。
- **目标**：对单细胞表达数据进行**细胞聚类、差异表达分析、以及按生物学进程（如细胞分化）对细胞排序（pseudo-time 轨迹分析）**。核心创新是「pseudotime 排序」——直接从数据学习细胞沿生物学进程的轨迹，无需预先知道哪些基因定义该进程。

## 2. 功能架构与流水线（各功能之间的逻辑联系）

核心数据容器是 `CellDataSet` 类（继承自 Bioconductor `ExpressionSet`），承载：`exprs`（基因×细胞）、`phenoData`（细胞属性）、`featureData`（基因属性，须含 `gene_short_name` 列）。

**标准分析流水线（按顺序执行，前后依赖）：**

1. **构建容器** `newCellDataSet` → 传入表达矩阵 + phenoData + featureData，指定 `expressionFamily`（分布模型：`negbinomial.size` 默认、`tobit`、`uninormal`）。
2. **QC 预处理** `detectGenes`（过滤低表达基因）→ `estimateSizeFactors`（归一化 mRNA 回收量）→ `estimateDispersions`（为后续差异表达提供离散度估计）。可选：`relative2abs` 把 FPKM/TPM 转为绝对转录计数（Census 算法）。
3. **细胞分类** `classifyCells` + `CellTypeHierarchy`（用 marker 基因的分类函数给细胞打标，存入 `pData` 的 `CellType` 列）。
4. **细胞聚类** `clusterCells`（无监督/半监督，方法：`densityPeak` / `louvain` / `DDRTree`；可配合 `CellTypeHierarchy` 做 cluster 级 impute）。
5. **排序基因选择** `setOrderingFilter`（标记用于 ordering 的基因）。
6. **降维** `reduceDimension`（PCA / ICA / tSNE / DDRTree；可指定 `residualModelFormulaStr` 去除不想要的变异来源）。
7. **细胞排序** `orderCells`（在降维空间构建最小生成树 MST，按 pseudotime 排列细胞；支持 `reverse`、`root_state`、多分支 `num_paths`）。
8. **差异表达** `differentialGeneTest`（按 `fullModelFormulaStr` 做模型拟合与似然比检验）；分支分析用 `BEAM`；marker 特异度用 `markerDiffTable` + `calculateMarkerSpecificity` + `selectTopMarkers`。
9. **可视化** `plotting.R` 中的一组函数（`plot_cell_trajectory`、`plot_genes_in_pseudotime`、`plot_pseudotime_heatmap`、`plot_complex_cell_trajectory`、`plot_multiple_branches_*` 等）。

**逻辑联系要点：**
- `setOrderingFilter` 选出的基因 → 供 `reduceDimension`/`orderCells`/`clusterCells` 使用。
- `orderCells` 产出 `Pseudotime`/`State`/`Branch` → 供 `BEAM`、`plot_genes_in_pseudotime`、`plot_pseudotime_heatmap`、`plot_genes_branched_*` 使用。
- `estimateDispersions` 的离散度 → 供 `differentialGeneTest`/`markerDiffTable` 的负二项模型拟合使用。
- `relative2abs` 产出绝对计数 → 须配合 `negbinomial.size` 的 `expressionFamily` 才能正确下游分析。

## 3. 关键实现路径 / 文件

| 文件 | 职责 |
|---|---|
| `R/CellDataSet.R` | `CellDataSet` 类定义（含 `minSpanningTree`、`reducedDim*`、`expressionFamily`、`auxOrderingData` 等 slot） |
| `R/utils.R` | `newCellDataSet`、`detectGenes`、`estimateSizeFactors*`、`load_lung`、`load_HSMM`、`load_cellranger_data` |
| `R/normalization.R` | `relative2abs`（Census 算法，把相对丰度转为绝对转录计数） |
| `R/clustering.R` | `clusterCells`（densityPeak/louvain/DDRTree）、`clusterGenes` |
| `R/order_cells.R` | `setOrderingFilter`、`orderCells`、`reduceDimension`、`scale_pseudotime` |
| `R/expr_models.R` | VGAM 模型拟合（`fit_model_helper`）、`estimateDispersionsForCellDataSet` |
| `R/differential_expression.R` | `differentialGeneTest` |
| `R/methods-CellTypeHierarchy.R` | `classifyCells`、`markerDiffTable` |
| `R/CellType.R` / `R/CellTypeHierarchy.R` | 细胞类型与层级数据结构 |
| `R/BEAM.R` | 分支表达分析建模（`BEAM`） |
| `R/plotting.R` | 所有可视化函数 |
| `R/cds_conversion.R` | `importCDS`/`exportCDS`（与 Seurat/Scater 互转换） |
| `R/data_io.R` | `load_cellranger_data`（10x Cell Ranger 数据加载） |
| `src/clustering.cpp` + `src/RcppExports.cpp` | C++ 加速：`jaccard_coeff`（Louvain 聚类权重计算） |

**数据与示例：**
- `data/spike_df.rda`、`inst/extdata/`（lung 数据）、`examples/HSMM_analysis.R`（肌母细胞分化分析示例）。
- `vignettes/monocle-vignette.Rnw`（当前简化版，约 60 行）；`actual_vignette_holder/monocle-vignette-original.Rnw`（原始完整版，694 行）。
- `tests/testthat/`（testthat 测试套件）+ `tests/testdata/`（cr2.0/cr3.0 测试数据）。

## 4. 更新记录

> 每次功能/一组操作完善后，在此追加一条简明记录。**记录原则：简明易读、不堆砌文字、可附关键代码路径。**

### 基线（初始记录）
- 状态：`monocle-release` 仓库检出，版本 2.9.0，尚无 git commit（全部文件 untracked）。
- 已记录：项目目标、功能架构、流水线逻辑联系、关键实现路径（见上文 §1–§3）。

### 修复记录（2026-12-23）
- **问题**：R 4.5.3 源码安装失败，`lazy loading failed for package 'monocle'`，原因是 `'namespace:BiocGenerics' has not exported 'clusterApply'`。
- **根因**：`clusterApply`/`clusterCall`/`parCapply`/`parRapply` 已从 BiocGenerics（0.56.0）移出，现仅由 base R `parallel`（4.5.3）导出。monocle NAMESPACE 原 `importFrom(BiocGenerics,...)` 4 行在 lazy loading 时失败。
- **修复**：
  - `NAMESPACE`：将 `importFrom(BiocGenerics,clusterApply)`、`importFrom(BiocGenerics,clusterCall)`、`importFrom(BiocGenerics,parCapply)`、`importFrom(BiocGenerics,parRapply)` 改为 `importFrom(parallel,...)` 等价导入。
  - `R/utils.R`：将 `sparseParRApply`/`sparseParCApply` 的 `@importFrom BiocGenerics clusterApply` roxygen 标签改为 `@importFrom parallel clusterApply`；`mcesApply` 的 `@importFrom BiocGenerics clusterCall parRapply parCapply` 改为 `@importFrom parallel clusterCall parRapply parCapply`。
- **验证**：`R CMD INSTALL` 成功（`DONE (monocle)`），`library(monocle)` 加载成功，`clusterApply`/`clusterCall`/`parCapply`/`parRapply` 均存在（`parallel` 导出确认）。
- **注意**：编译器 PATH 需包含 `/mnt/data/miniforge3/envs/rpy/bin/`（conda 编译器 `x86_64-conda-linux-gnu-c++` 在此目录），否则编译失败。安装时需 `export PATH=/mnt/data/miniforge3/envs/rpy/bin:$PATH`。

### 安装到 rpy_v6 环境 + R 4.5 运行时兼容修复（2026-12-23）
- **目标**：将 monocle 安装到 conda 环境 `rpy_v6`（`/mnt/data/miniforge3/envs/rpy_v6`，R 4.5.3）。
- **缺失依赖处理**：无网络、无源码包缓存，从 `rpy` 库复制 monocle 依赖闭包中 `rpy_v6` 缺失的 13 个包（均 R 4.5.3 编译、版本一致）：
  `VGAM`、`DDRTree`、`HSMMSingleCell`、`fastICA`、`densityClust`、`qlcMatrix`、`proxy`、`slam`、`biocViews`、`RBGL`、`RUnit`、`sparsesvd`、`docopt`（`rpy`/`rpy_v6` 均 R 4.5.3，Biobase 2.70.0、Matrix 1.7.6、Rcpp 1.1.2）。
- **安装**：`export PATH=/mnt/data/miniforge3/envs/rpy_v6/bin:$PATH; R CMD INSTALL --preclean <repo>`（首次误复用 `src/*.o` 导致链接 rpy 路径，用 `--preclean` 在 rpy_v6 编译器下重编）→ `DONE (monocle)`。
- **R 4.5 兼容修复（源码 `R/utils.R`，两环境共有问题）**：
  - `newCellDataSet`：`if (class(cellData) != "matrix" && ...)` → `if (!is.matrix(cellData) && ...)`（R 4.5 `class(matrix)` 返回 `c("matrix","array")`，长度 2 无法用于 `&&`）。
  - `isSparseMatrix`：`class(x) %in% c("dgCMatrix","dgTMatrix")` → `inherits(x, c("dgCMatrix","dgTMatrix"))`（返回单一逻辑值，避免 `if` 条件长度 > 1）。
- **验证**：`rpy_v6` 中 `library(monocle)` 加载成功（2.9.0），`parallel` 导入（`clusterApply`/`clusterCall`/`parCapply`/`parRapply`）就位，`newCellDataSet`+`estimateSizeFactors` 通过。

### 后续兼容修复：dplyr / igraph / R 4.5（2026-12-23）
- **背景**：用户脚本在 rpy_v6 运行时依次触发 `estimateDispersions`、`orderCells`、`BEAM` 等报错；均为 monocle 相对新版依赖（dplyr 1.2.1、igraph 2.3.3、R 4.5）的既有兼容问题。
- **dplyr underscore 动词迁移**（`group_by_`/`select_`/`do` 在 dplyr 1.2.1 中 defunct）：
  - `R/expr_models.R` 的 `estimateDispersionsForCellDataSet`：`group_by_`/`select_`/`do` → base R `split`+`lapply`（按 `model_terms` 分组求 dispersion）。
  - `R/methods-CellTypeHierarchy.R`：`classifyCellsHelperCell`（`vapply`）、`classifyCells` 分组分支、`calculateMarkerSpecificity`（`split`/`lapply`）、`selectTopMarkers`（`dplyr::group_by`）。
  - `R/plotting.R`：4 处 `select_` → `dplyr::select`。
  - `NAMESPACE`：移除 `importFrom(dplyr,do/group_by_/select_)`。
- **igraph 2.3.3 兼容**：
  - `nei()` 已移除 → 全部改为 `V(g)[ .nei(...) ]`（`R/BEAM.R`、`R/methods-CellTypeHierarchy.R`、`R/order_cells.R`，共 19 处）；`NAMESPACE` 增加 `importFrom(igraph,.nei)`。
  - `R/order_cells.R` 的 `extract_ddrtree_ordering`：`graph.dfs(..., neimode=, father=)` → `dfs(..., mode=, parent=)`，`mst_traversal$father` → `$parent`；`NAMESPACE` 增加 `importFrom(igraph,dfs)`。
- **R 4.5 条件长度修复**：
  - `R/order_cells.R` 的 `project2MST`：`if (class(projection) != 'matrix')` → `if (!is.matrix(projection))`。
  - `R/BEAM.R` 的 `buildBranchCellDataSet`：入口加 `progenitor_method <- match.arg(progenitor_method)`（默认 `c('sequential_split','duplicate')` 导致 `if (progenitor_method == ...)` 条件长度 > 1）。
- **验证（rpy_v6，200 基因 × 60 细胞 `dgCMatrix` 模拟数据）**：`newCellDataSet` → `estimateSizeFactors` → `estimateDispersions` → `dispersionTable` → `setOrderingFilter` → `reduceDimension` → `orderCells` → `plot_cell_trajectory` / `plot_complex_cell_trajectory` / `plot_genes_in_pseudotime` / `plot_genes_jitter` / `plot_ordering_genes` / `differentialGeneTest`（cores=1,2）/ `plot_pseudotime_heatmap` / `BEAM` / `plot_genes_branched_pseudotime` / `plot_genes_branched_heatmap` 全部通过（仅余 ggplot2/igraph 弃用警告）。

### 绘图 ggplot2 弃用警告清理（2026-12-24）
- 修改 `R/plotting.R`：
  - `monocle_theme_opts`：`element_line(size=0.25)` → `linewidth=0.25`。
  - `plot_ordering_genes` / `plot_rho_delta` / `plot_pc_variance_explained`：`qplot()` → `ggplot() + geom_point()`；`plot_ordering_genes` 对 `dispersion_empirical <= 0` 取「最小正值 / 10」作为下限，避免 `scale_*_log10()` 产生 `-Inf` 警告。
  - 全部 `aes_string(...)` → `aes(...)`（动态列名用 `.data[[col]]`；`plot_complex_cell_trajectory` 对数值型 `color_by` 预计算 `.monocle_color_by = log10(x + 0.1)`）。
  - 线型 geom 的 `size=` → `linewidth=`（`geom_segment`、`geom_line`、`stat_summary(geom="line"/"smooth")`）。
- 重新安装到 `rpy_v6` 与 `rpy`（`R CMD INSTALL --preclean`）；验证 `plot_ordering_genes` / `plot_cell_trajectory` / `plot_complex_cell_trajectory` / `plot_genes_*` 不再出现 qplot、element_line size、aes_string、line size、scale_y_log10 infinite 警告。
- 注意：已打开的 R 会话需重启或 `detach("package:monocle", unload=TRUE); library(monocle)` 才会加载新版本。

### 大规模数据 orderCells 溢出/内存修复（2026-12-24）
- **问题**：90,346 cells 时 `orderCells` 在 `project2MST` 的 `as.matrix(dist(t(P)))` 报 `In size * size : 整数上溢产生了NA` / `seq.int(): 'to' must be a finite number`；R 4.5 的 `as.matrix.dist` 用 `Size * Size` 整数乘法（n > 46340 溢出），且原实现会构造 n×n 距离矩阵与完全图 MST，90k 细胞内存不可行。
- **新增 `build_2d_mst(coords, add_min_dist)`**（`R/order_cells.R`）：对 2D 投影点去重后用 `geometry::delaunayn(U, options="QJ")`（joggle 处理共线/近重复点，缺失时回退 `Qt Qc Qz Qbb`、`deldir`、kNN）构建 Delaunay 边并求 igraph MST；重复点用「最小正值距离」连到代表点；共线/全同/两点均有专门处理；不构造 n×n 矩阵。退化/近重复点数据与暴力 MST 权重误差 <1e-12，且不再出现 `points missing from triangulation` 警告。
- 备注：`reduceDimension(method="DDRTree")` 内部 kmeans 可能输出 `Quick-TRANSfer stage steps exceeded maximum` 警告（DDRTree 内部，无害）。
  - `DESCRIPTION` Suggests 增加 `geometry`、`deldir`；`rpy_v6` 增补复制 `geometry`、`magic`、`lpSolve`、`linprog`。
- **`project2MST`**：`nrow(P)==2 && ncol(P) > getOption("monocle.large_mst_threshold", 10000)` 时走 `build_2d_mst` 快路径（不写 n×n `cellPairwiseDistances`）；小数据保持原路径。
- **`extract_ddrtree_ordering`**：优先用 MST 边权重（`E(dp_mst)$weight`）替代 `cellPairwiseDistances` 矩阵查表；节点数取顶点数；循环按顶点 id 索引，避免大数据按名字索引过慢。
- **`select_root_cell`**：`root_state` 分支对 >阈值 的 2D 细胞坐标同样用 `build_2d_mst`，避免再触发 `dist` 溢出。
- **验证**：`build_2d_mst` 与暴力 MST 在随机/Y 形+重复/共线/全同/两点数据上总权重一致；60 细胞数据强制快路径与原始路径的 MST 边集、权重、`Pseudotime`、`State` 完全一致（含 `root_state`）；90k 点构树约 2.3s。