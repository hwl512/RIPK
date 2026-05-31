

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(Seurat)
library(ggplot2)
library(cowplot)
library(dplyr)
library(ggunchull)
library(tidydr)
library(ggsci)
library(Cairo)
library(Seurat)
library(tidyverse)
library(scCustomize) # 需要Seurat版本4.3.0
library(viridis)
library(RColorBrewer)
library(gridExtra)

test.seu <- readRDS("D:/代/RIPK2/GSE253903/降维后.rds")
Idents(test.seu) <- "RNA_snn_res.0.3"


# 创建图片对象
p3 <- DimPlot(test.seu, reduction = "umap", pt.size=0.5, raster=FALSE,label = T)
p3
DimPlot(test.seu, reduction = "umap", pt.size=0.5, label = TRUE,repel = TRUE)
p5 <- DimPlot(test.seu, reduction = "tsne", pt.size=0.5, label = TRUE,repel = TRUE)

saveRDS(test.seu, "降维后.rds")


DotPlot(test.seu,features = c("CD68","CD14",
                              "CD3D", "CD3E", "CD3G",
                              "NKG7","CD247","KLRB1",
                              "MS4A1", "CD79A",
                              "FCGR3B", "G0S2",
                              "MS4A2", "TPSB2", "TPSAB1",
                              "PECAM1","CD34",
                              "ACTA2","MYH11","CNN1",
                              "COL1A1","COL1A2","LUM"
))

Idents(test.seu) <- "RNA_snn_res.0.3"
new.cluster.ids<-c('0'='T&NK', 
                   '1'='Macrophage', 
                   '2'='Fibroblast', 
                   '3'='SMC', 
                   '4'='Macrophage', 
                   '5'='Macrophage',
                   '6'='EC',
                   '7'='Macrophage',
                   '8'='EC',
                   '9'='B',
                   '10'='Mast',
                   '11'='Neutrophil',
                   '12'='Fibroblast',
                   '13'='B',
                   '14'='Macrophage')
test.seu <- RenameIdents(test.seu, new.cluster.ids)
test.seu@meta.data$celltype<-Idents(test.seu)

library(scop)

p11 <- CellDimPlot(
  test.seu,
  group.by = "celltype",
  reduction = "UMAP",
  theme_use = "theme_blank",
  label = T
)
p11
ggsave("降维分群umap.pdf", plot = p11, width = 5, height = 4)


MD <- subset(test.seu, idents = "Macrophage")

library(Rcpp)
library(harmony)

MD <- MD %>%
  Seurat::NormalizeData() %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% 
  ScaleData()   
MD <- RunPCA(MD, npcs = 50, verbose = FALSE)


ElbowPlot(MD, ndims = 30)
MD = MD %>% RunHarmony("orig.ident", plot_convergence = TRUE)

MD <- MD %>% 
  RunUMAP(reduction = "harmony", dims = 1:22) %>% 
  RunTSNE(reduction = "harmony", dims = 1:22) %>%
  FindNeighbors(reduction = "harmony", dims = 1:22) %>% 
  FindClusters(resolution = seq(0.1, 0.5, by = 0.1)) %>% 
  identity()

Idents(MD) <- "RNA_snn_res.0.1"
DimPlot(MD, reduction = "umap", pt.size=0.5, label = TRUE,repel = TRUE)

DotPlot(MD,features = c("CD68",
                              "CD86","CD80",
                              "MRC1","CD163",
                              "CD36"
))

Idents(MD) <- "RNA_snn_res.0.1"
new.cluster.ids<-c('0'='M1 Macrophage', 
                   '1'='M2 Macrophage', 
                   '2'='Foam cells', 
                   '3'='M2 Macrophage', 
                   '4'='Macrophage', 
                   '5'='M2 Macrophage',
                   '6'='M2 Macrophage')
MD <- RenameIdents(MD, new.cluster.ids)
MD@meta.data$celltype<-Idents(MD)

MD <- subset(MD, idents = c('M1 Macrophage','M2 Macrophage','Foam Cells'))
DimPlot(MD, reduction = "umap", pt.size=0.5, label = TRUE,repel = TRUE)

# 1. 提取当前对象中的 UMAP 坐标信息
umap_coords <- as.data.frame(Embeddings(MD, reduction = "umap"))

# 2. 筛选出 UMAP_1 大于 -10 的细胞条码 (Cell Barcodes)
cells_to_keep <- rownames(umap_coords)[umap_coords$UMAP_1 > -10]

# 3. 对 Seurat 对象进行取子集操作，仅保留这些细胞
MD <- subset(MD, cells = cells_to_keep)

# 4. 重新绘制 UMAP 图以确认离群点已被去除
# 这里的 group.by 请替换为你实际存储细胞类型的 metadata 列名，例如 "celltype" 或 "seurat_clusters"
DimPlot(MD, reduction = "umap")
MD$celltype <- as.character(MD$celltype)

# 2. 精确找到 "Foam Cells" 并将其替换为 "Foam cells"
MD$celltype[MD$celltype == "Foam Cells"] <- "Foam cells"
Idents(MD) <- "celltype"


p11 <- CellDimPlot(
  MD,
  group.by = "celltype",
  reduction = "UMAP",
  theme_use = "theme_blank",
  label = T
)
p11
ggsave("MD降维分群umap.pdf", plot = p11, width = 5, height = 4)


MD$celltype <- factor(MD$celltype, levels = c('M1 Macrophage','M2 Macrophage','Foam cells'))
Idents(MD) <- "celltype"
DotPlot(MD,features = c("CD68",
                        "CD86","CD80",
                        "MRC1","CD163",
                        "CD36"))

FeatureStatPlot(
  srt = MD,
  split.by = "group",
  group.by = "celltype",
  stat.by = c("RIPK2"),
  add_box = TRUE,
  comparisons = T,
  palcolor = c("#4DBBD5FF","#fcc3a4"),
  sig_labelsize = 8,
  add_point = T
)



# ====================================================================
# 1. 加载必要的 R 包
# ====================================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggpubr) # 用于在小提琴图上加P值

message(">>> 步骤 1：按照 RIPK2 表达中位数进行高低分组...")

# ====================================================================
# 2. 提取 RIPK2 表达量并进行高低分组
# ====================================================================
# 检查 RIPK2 是否在数据中
if (!"RIPK2" %in% rownames(MD)) {
  stop("在单细胞对象 MD 中未找到 RIPK2 基因！")
}

# 提取所有细胞的 RIPK2 表达数据
ripk2_expr <- FetchData(MD, vars = "RIPK2")

# 计算中位数（通常单细胞中会有很多0，你可以选择大于0的中位数，或者全部细胞的中位数。这里采用全部细胞中位数）
# 如果你的数据中 RIPK2 表达极低（中位数为0），建议换成 mean 或者按表达比例强制平分：
median_val <- median(ripk2_expr$RIPK2)
if(median_val == 0) {
  message("注意：RIPK2 全局中位数为 0，系统将自动改用均值(Mean)进行分组。")
  median_val <- mean(ripk2_expr$RIPK2)
}

# 添加分组信息到 metadata
MD$RIPK2_group <- ifelse(ripk2_expr$RIPK2 >= median_val, "High", "Low")

# 将分组设置为当前激活的 identity
Idents(MD) <- "RIPK2_group"

message(">>> 分组完成。High 组和 Low 组的细胞数量如下：")
print(table(MD$RIPK2_group))


# ====================================================================
# 3. 差异基因分析 (FindMarkers)
# ====================================================================
message(">>> 步骤 2：运行 FindMarkers (可能需要几分钟)...")

# 寻找 High vs Low 的差异基因
deg_res <- FindMarkers(MD, ident.1 = "High", ident.2 = "Low", 
                       logfc.threshold = 0.25, min.pct = 0.1)

# 清洗结果，添加基因名和显著性标签
deg_res$SYMBOL <- rownames(deg_res)
deg_res <- deg_res %>%
  mutate(change = ifelse(p_val_adj < 0.05 & avg_log2FC > 0.25, "Up",
                         ifelse(p_val_adj < 0.05 & avg_log2FC < -0.25, "Down", "Not_Significant")))

write.csv(deg_res, "sc_RIPK2_High_vs_Low_DEGs.csv", row.names = FALSE)


# ====================================================================
# 4. 绘制差异基因火山图 (标注 TNF/IL1B/MMP9)
# ====================================================================
message(">>> 步骤 3：绘制火山图...")

# 定义你需要重点标注的基因名
target_genes <- c("TNF", "IL1B", "MMP9", "CXCL8", "CCL2", "NFKB1", "IL6")

# 从差异结果中提取这些目标基因（如果它们在结果中）
label_data <- deg_res %>% dplyr::filter(SYMBOL %in% target_genes)

p_volcano <- ggplot(deg_res, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(aes(color = change), alpha = 0.6, size = 1) +
  scale_color_manual(values = c("Up" = "#e31a1c", "Down" = "#1f78b4", "Not_Significant" = "grey80")) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  # 添加专属标签
  geom_text_repel(data = label_data, 
                  aes(label = SYMBOL), 
                  color = "black", 
                  size = 5, fontface = "bold.italic",
                  box.padding = 0.5, point.padding = 0.3,
                  min.segment.length = 0) +
  # 高亮这些目标点
  geom_point(data = label_data, color = "black", size = 3, shape = 21, fill = "yellow") +
  theme_minimal() +
  labs(title = "scRNA-seq: RIPK2 High vs Low",
       x = "Average log2(Fold Change)", y = "-log10(Adjusted P-value)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.title = element_blank())

ggsave("Output_1_scVolcano_RIPK2.pdf", plot = p_volcano, width = 6, height = 5)
print("已生成 Output 1: 差异基因火山图")


# ====================================================================
# 5. GO 富集分析气泡图 (Top 15)
# ====================================================================
message(">>> 步骤 4：运行 GO 富集分析...")

# 我们只提取 High 组中显著上调的基因做功能富集
up_genes <- deg_res %>% dplyr::filter(change == "Up") %>% pull(SYMBOL)

ego <- enrichGO(gene          = up_genes,
                OrgDb         = org.Hs.eg.db,
                keyType       = 'SYMBOL',
                ont           = "BP", # 也可以选 "ALL" 包含 CC, MF
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05)

if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
  p_go <- dotplot(ego, showCategory = 15, title = "GO Enrichment (Upregulated in RIPK2 High)")
  ggsave("Output_2_scGO_Dotplot.pdf", plot = p_go, width = 8, height = 7)
  print("已生成 Output 2: GO 富集气泡图")
} else {
  message("⚠️ 上调基因未能富集到显著的 GO 通路。")
}


# ====================================================================
# 6. 炎症模块评分计算与小提琴图
# ====================================================================
message(">>> 步骤 5：计算炎症模块评分并绘制小提琴图...")

# 定义一个经典的炎症相关基因集（你可以根据需要增删）
inflam_genes <- list(c("TNF", "IL1B", "IL6", "CXCL8", "CCL2", "MMP9", 
                       "NFKB1", "RELA", "NLRP3", "IL18", "PTGS2"))

# 使用 AddModuleScore 给每个细胞打分
MD <- AddModuleScore(MD, 
                     features = inflam_genes, 
                     name = "Inflammation_Score")

# 注意：AddModuleScore 会在列名后自动加数字1，所以新列名为 "Inflammation_Score1"
score_col <- "Inflammation_Score1"

# 整理画图数据
vln_data <- FetchData(MD, vars = c("RIPK2_group", score_col))
# 确保 High 在前，Low 在后
vln_data$RIPK2_group <- factor(vln_data$RIPK2_group, levels = c("High", "Low"))

# 绘制小提琴图 + 箱线图 + P值
p_vln <- ggplot(vln_data, aes(x = RIPK2_group, y = .data[[score_col]], fill = RIPK2_group)) +
  geom_violin(trim = FALSE, alpha = 0.8) +
  geom_boxplot(width = 0.2, fill = "white", color = "black", outlier.shape = NA) +
  scale_fill_manual(values = c("High" = "#e31a1c", "Low" = "#1f78b4")) +
  theme_classic() +
  labs(title = "Inflammation Module Score",
       x = "RIPK2 Expression Group", 
       y = "Module Score") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "none",
        axis.text = element_text(size = 12)) +
  # 添加显著性检验 (Wilcoxon 检验)
  stat_compare_means(comparisons = list(c("High", "Low")), method = "wilcox.test", label = "p.signif")

ggsave("Output_3_Inflammation_Violin.pdf", plot = p_vln, width = 4, height = 4)
print("已生成 Output 3: 炎症模块评分小提琴图。全部分析完成！")










# ====================================================================
# 1. 加载必要包
# ====================================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(tidyr)

# ====================================================================
# 2. 两组细胞组成比较 (Stacked Bar Plot)
# ====================================================================
message(">>> 正在计算细胞组成比例...")

# 计算每个 group 中各 celltype 的比例
prop_df <- MD@meta.data %>%
  group_by(group, celltype) %>%
  summarise(count = n()) %>%
  mutate(relative_freq = count / sum(count))

p1 <- ggplot(prop_df, aes(x = group, y = relative_freq, fill = celltype)) +
  geom_bar(stat = "identity", width = 0.5, color = "white") +
  theme_classic() +
  labs(title = "Cell Composition Comparison", x = "", y = "Proportion of Cells") +
  scale_fill_manual(values = c("M1 Macrophage" = "#E64B35FF", 
                               "M2 Macrophage" = "#4DBBD5FF", 
                               "Foam cells" = "#00A087FF")) + # CNS 常用配色
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
p1
ggsave("Output_1_Cell_Composition_StackedBar.pdf", p1, width = 6, height = 6)


# ====================================================================
# 3. RIPK2+ 巨噬细胞比例比较 (Bar Plot + Jitter)
# ====================================================================
message(">>> 正在统计 RIPK2+ 巨噬细胞比例...")

# 提取 RIPK2 表达并标记阳性细胞
MD$RIPK2_pos <- ifelse(FetchData(MD, vars = "RIPK2") > 0, "Positive", "Negative")

# 按样本 (orig.ident) 计算比例
ripk2_prop <- MD@meta.data %>%
  group_by(orig.ident, group) %>%
  summarise(
    total_cells = n(),
    ripk2_pos_cells = sum(RIPK2_pos == "Positive"),
    prop = (ripk2_pos_cells / total_cells) * 100
  ) %>%
  ungroup()

p2 <- ggbarplot(ripk2_prop, x = "group", y = "prop", 
                fill = "group", palette = "npg",
                add = c("mean_sd", "jitter"), # 添加均值标准差和原始数据点
                title = "Proportion of RIPK2+ Macrophages",
                ylab = "Percentage (%)", xlab = "") +
  stat_compare_means(method = "t.test", label = "p.signif") + # 进行 T 检验
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5))
p2
ggsave("Output_2_RIPK2_Positive_Proportion.pdf", p2, width = 4, height = 5)


# ====================================================================
# 4. M1 样巨噬细胞比例比较 (Bar Plot)
# ====================================================================
message(">>> 正在统计 M1 Macrophage 比例...")

m1_prop <- MD@meta.data %>%
  group_by(orig.ident, group) %>%
  summarise(
    m1_count = sum(celltype == "M1 Macrophage"),
    total_count = n(),
    prop = (m1_count / total_count) * 100
  ) %>%
  ungroup()

p3 <- ggbarplot(m1_prop, x = "group", y = "prop", 
                fill = "group", palette = "jco",
                add = c("mean_se", "jitter"),
                title = "M1 Macrophage Proportion",
                ylab = "Percentage (%)", xlab = "") +
  stat_compare_means(method = "t.test", label = "p.format")
p3
ggsave("Output_3_M1_Proportion.pdf", p3, width = 4, height = 5)


# ====================================================================
# 5. 巨噬细胞炎症模块评分 (Violin Plot)
# ====================================================================
message(">>> 正在计算炎症模块评分 (AddModuleScore)...")

# 定义炎症相关基因集 (基于前序分析关注点)
inflam_genes <- list(c("TNF", "IL1B", "IL6", "CXCL8", "CCL2", "MMP9", "RIPK2", "NFKB1"))

# 计算评分
MD <- AddModuleScore(MD, features = inflam_genes, name = "Inflammation_Score")

# 提取评分数据绘图
score_data <- FetchData(MD, vars = c("group", "Inflammation_Score1"))

p4 <- ggplot(score_data, aes(x = group, y = Inflammation_Score1, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = c("Symptomatic" = "#DC0000FF", "Asymptomatic" = "#3C5488FF")) +
  theme_pubr() +
  labs(title = "Inflammation Module Score", y = "Module Score", x = "") +
  stat_compare_means(method = "wilcox.test", label = "p.signif") + # 细胞层面建议用 Wilcoxon
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5))
p4
ggsave("Output_4_Inflammation_Score_Violin.pdf", p4, width = 5, height = 5)

message("🎉 分析已完成！生成的 Output 1-4 图片已保存至工作目录。")






library(Seurat)
library(dplyr)
library(SeuratWrappers)
library(monocle3)
library(SingleCellExperiment)
library(slingshot)
library(ggplot2)
#script_path <- dirname(rstudioapi::getActiveDocumentContext()$path)
#setwd(script_path)

seu.sub <- MD
#提取数据
counts <- GetAssayData(seu.sub, assay = "RNA", slot = "counts")
cell_metadata <- seu.sub@meta.data
feature_metadata <- data.frame(
  gene_id = rownames(counts),
  gene_short_name = rownames(counts),
  stringsAsFactors = FALSE
)
rownames(feature_metadata) <- feature_metadata$gene_id

#创建CDS
cds <- new_cell_data_set(
  counts,
  cell_metadata = cell_metadata,
  gene_metadata = feature_metadata
)

#导入Seurat的UMAP和cluster
reducedDims(cds)$UMAP <- Embeddings(seu.sub, "umap")
cds@clusters$UMAP$clusters <- as.character(seu.sub$orig.ident)

#指定所有细胞同属于一个 partition
partitions <- rep(1, ncol(cds))
names(partitions) <- colnames(cds)
cds@clusters$UMAP$partitions <- partitions

# 学轨迹
#cds <- learn_graph(cds, use_partition = TRUE, close_loop = FALSE)
#cds <- learn_graph(cds, use_partition = FALSE, close_loop = FALSE)
cds <- learn_graph(cds, use_partition = FALSE, close_loop = FALSE, learn_graph_control = list(ncenter = 210))

# 设置根（假设cluster 4是起始亚群）
root_cluster <- "tLung"
root_cells <- colnames(cds)[cds@clusters$UMAP$clusters == root_cluster]
cds <- order_cells(cds, root_cells = root_cells)

# 8. 画图 —— 干净版（无数字）
p <- plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  graph_label_size = 0,
  trajectory_graph_color = "red"
)
p
ggsave("monocle_210.png", plot = p, width = 7, height = 5, dpi = 300)

####手动选点
mycds1 <- cds
mycds1 <- order_cells(mycds1)#在交互界面中选择
#可视化拟时图
plot_cells(mycds1, label_cell_groups = F, 
           color_cells_by = "pseudotime", 
           label_leaves = F, 
           label_branch_points = F, 
           graph_label_size = 4, 
           cell_size=0.5, 
           trajectory_graph_segment_size = 2)


plot_genes_in_pseudotime(
  mycds1[c("RIPK2","TNF","MMP9"), ],
  color_cells_by = "pseudotime"
)
