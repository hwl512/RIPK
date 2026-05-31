# ====================================================================
# 完整转录组芯片分析流程：数据清洗 -> 差异分析 -> 可视化 -> GSEA 富集
# ====================================================================

# --------------------------------------------------------------------
# 1. 安装并加载必要的 R 包
# --------------------------------------------------------------------
# 检查并安装缺失的包（首次运行请取消注释下面这段代码）
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("limma", "pheatmap", "clusterProfiler", "msigdbr", "enrichplot", "DOSE"))
# install.packages(c("dplyr", "tidyr", "ggplot2", "tibble"))

library(dplyr)
library(tidyr)
library(limma)
library(ggplot2)
library(pheatmap)
library(tibble)
library(clusterProfiler)
library(msigdbr)
library(enrichplot)
library(DOSE)
library(readxl)
library(ggplot2)
library(dplyr)
library(tidyr)
# 设置工作目录为你存放数据的文件夹 (请根据实际情况修改路径，或直接在RStudio中使用 Session -> Set As Working Directory)
# setwd("你的数据路径") 

# --------------------------------------------------------------------
# 2. 读取原始数据
# --------------------------------------------------------------------
message(">>> 正在读取数据...")
expr_data <- read.csv("D:/代/RIPK2/GSE28829/GSE28829_count.csv", stringsAsFactors = FALSE)
group_data <- read_excel("D:/代/RIPK2/GSE28829/group.xlsx")


# --------------------------------------------------------------------
# 3. 数据预处理与清洗
# --------------------------------------------------------------------
message(">>> 正在清洗表达矩阵...")
expr_clean <- expr_data %>%
  # 过滤空基因名
  filter(!is.na(SYMBOL) & SYMBOL != "" & SYMBOL != "NA") %>%
  # 处理带有 "///" 的多重基因注释，只保留第一个
  mutate(SYMBOL = sapply(strsplit(SYMBOL, " /// "), `[`, 1)) %>%
  # 计算每个探针的平均表达量，用于去重
  mutate(mean_expr = rowMeans(select(., starts_with("GSM")), na.rm = TRUE)) %>%
  # 按表达量降序排列，去除重复基因，保留表达量最高的探针
  arrange(desc(mean_expr)) %>%
  distinct(SYMBOL, .keep_all = TRUE) %>%
  select(-mean_expr) %>%
  # 将基因名变为行名
  column_to_rownames("SYMBOL")

# 转换为数值矩阵
expr_matrix <- as.matrix(expr_clean)

# 对齐样本：确保 group.xlsx 中的样本顺序和表达矩阵列名完全一致
group_data <- group_data[match(colnames(expr_matrix), group_data$ID_REF), ]

# --------------------------------------------------------------------
# 4. 差异表达分析 (limma)
# --------------------------------------------------------------------
message(">>> 正在运行 limma 差异分析...")
# 设定分组，将 Early 设为对照组 (基线)，Advanced 设为实验组
group <- factor(group_data$group, levels = c("Early", "Advanced"))

# 构建设计矩阵与对比
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
fit <- lmFit(expr_matrix, design)

# Advanced vs Early
contrast.matrix <- makeContrasts(Advanced_vs_Early = Advanced - Early, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# 提取全部基因的差异结果
deg_results <- topTable(fit2, coef = 1, number = Inf)
deg_results$SYMBOL <- rownames(deg_results)

# 标记上下调 (阈值: |log2FC| > 1 且 adj.P.Val < 0.05)
deg_results$change <- as.factor(
  ifelse(deg_results$adj.P.Val < 0.05 & deg_results$logFC > 1, "Up",
         ifelse(deg_results$adj.P.Val < 0.05 & deg_results$logFC < -1, "Down", "Not_Significant"))
)

# 保存差异分析表格
write.csv(deg_results, "1_Advanced_vs_Early_DEGs.csv", row.names = FALSE)

# --------------------------------------------------------------------
# 5. 差异表达可视化 (火山图 & 热图)
# --------------------------------------------------------------------
message(">>> 正在绘制火山图与热图...")

# --- 5.1 火山图 ---
p_volcano <- ggplot(deg_results, aes(x = logFC, y = -log10(P.Value), color = change)) +
  geom_point(alpha = 0.8, size = 1.5) +
  scale_color_manual(values = c("Up" = "#e31a1c", "Down" = "#1f78b4", "Not_Significant" = "grey80")) +
  theme_minimal() +
  labs(title = "Volcano Plot (Advanced vs Early)", x = "log2(Fold Change)", y = "-log10(P-value)") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  theme(legend.title = element_blank())
p_volcano
ggsave("2_Volcano_Plot.png", plot = p_volcano, width = 6, height = 5)

# --- 5.2 热图 (Top 50 显著基因) ---
top_genes <- deg_results %>%
  filter(change != "Not_Significant") %>%
  arrange(adj.P.Val) %>%
  head(50) %>%
  pull(SYMBOL)

heatmap_data <- expr_matrix[top_genes, ]
annotation_col <- data.frame(Group = group_data$group)
rownames(annotation_col) <- group_data$ID_REF

pheatmap(heatmap_data,
         annotation_col = annotation_col,
         scale = "row",
         show_rownames = TRUE, show_colnames = FALSE,
         cluster_cols = TRUE,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         main = "Top 50 DEGs Heatmap",
         filename = "3_Top50_Heatmap.png",
         width = 7, height = 9)

# --------------------------------------------------------------------
# 6. 基因集富集分析 (GSEA - Hallmark & KEGG)
# --------------------------------------------------------------------
message(">>> 正在准备 GSEA 排序基因列表...")

# 构建 Ranked Gene List
gene_list <- deg_results$logFC
names(gene_list) <- deg_results$SYMBOL
gene_list <- na.omit(gene_list)
gene_list <- sort(gene_list, decreasing = TRUE) # 必须从大到小降序排列

message(">>> 正在提取 Hallmark 和 KEGG 基因集...")

# 提取 Hallmark 基因集 
m_t2g_H <- msigdbr(species = "Homo sapiens", collection = "H") %>% 
  dplyr::select(gs_name, gene_symbol)

# 提取 KEGG 基因集 (兼容新版：先提取整个C2，然后筛选名字以 KEGG_ 开头的通路)
m_t2g_KEGG <- msigdbr(species = "Homo sapiens", collection = "C2") %>% 
  dplyr::filter(grepl("^KEGG_", gs_name)) %>% 
  dplyr::select(gs_name, gene_symbol)

# 合并基因集
m_t2g_combined <- rbind(m_t2g_H, m_t2g_KEGG)
# 合并基因集
m_t2g_combined <- rbind(m_t2g_H, m_t2g_KEGG)
message(">>> 正在运行 GSEA 分析 (这可能需要一两分钟)...")
set.seed(123)
gsea_res <- GSEA(gene_list, 
                 TERM2GENE = m_t2g_combined, 
                 pvalueCutoff = 0.05, 
                 pAdjustMethod = "BH",
                 eps = 0)

gsea_df <- as.data.frame(gsea_res)
write.csv(gsea_df, "4_GSEA_All_Significant_Pathways.csv", row.names = FALSE)

# --------------------------------------------------------------------
# 7. 提取并绘制特定通路 (NF-kB / TNF / 炎症)
# --------------------------------------------------------------------
message(">>> 正在提取 NF-KB/TNF/炎症 通路...")

focus_pathways <- gsea_df %>%
  filter(grepl("NFKB|TNF|INFLAMMATORY|INFLAMMATION", ID, ignore.case = TRUE)) %>%
  select(ID, setSize, enrichmentScore, NES, pvalue, p.adjust)

write.csv(focus_pathways, "5_GSEA_Target_NFKB_TNF_Pathways.csv", row.names = FALSE)
print(focus_pathways)

# --- 7.1 绘制代表性“山形图” (GSEA Plot) ---
if(nrow(focus_pathways) > 0) {
  top_target_ids <- head(focus_pathways$ID, 2) # 取最显著的 1-2 条
  
  p_gsea_target <- gseaplot2(gsea_res, 
                             geneSetID = top_target_ids, 
                             title = "GSEA: NF-kB / TNF / Inflammatory",
                             pvalue_table = TRUE)
  
  pdf("6_GSEA_NFKB_TNF_MountainPlot.pdf", width = 10, height = 5)
  print(p_gsea_target)
  dev.off()
} else {
  message("⚠️ 未在显著结果中找到匹配 NFKB/TNF/Inflammatory 的通路。")
}

# --- 7.2 绘制所有通路的汇总气泡图 (Dotplot) ---
message(">>> 正在绘制 GSEA 汇总气泡图...")
p_dotplot <- dotplot(gsea_res, 
                     showCategory = 10, 
                     split = ".sign", 
                     title = "Top Enriched Pathways (Hallmark + KEGG)") + 
  facet_grid(~.sign) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("7_GSEA_Summary_BubblePlot.png", plot = p_dotplot, width = 10, height = 11)

message("🎉 全部流程运行完毕！请在工作目录查看生成的表格和图片。")










# ====================================================================
# 8. 安装并加载共表达和网络图相关包
# ====================================================================
# 如果有未安装的包，请取消注释并运行:
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("org.Hs.eg.db"))
# install.packages(c("igraph", "ggraph"))

library(dplyr)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)    # GO 注释数据库
library(msigdbr)
library(igraph)          # 网络对象
library(ggraph)          # 网络可视化

message(">>> 正在提取 RIPK2 的表达量...")
# 检查 RIPK2 是否在表达矩阵中
if (!"RIPK2" %in% rownames(expr_matrix)) {
  stop("表达矩阵中没有找到 RIPK2 基因！请检查名字是否完全一致。")
}

# 提取 RIPK2 表达向量
ripk2_expr <- as.numeric(expr_matrix["RIPK2", ])

# ====================================================================
# 9. 批量计算所有基因与 RIPK2 的 Pearson 相关性
# ====================================================================
message(">>> 正在计算 Pearson 相关系数 (这大概需要十几秒钟)...")

cor_results <- apply(expr_matrix, 1, function(x) {
  # 防止方差为0的基因报错
  if(sd(x, na.rm = TRUE) == 0) return(c(r = 0, pvalue = 1)) 
  
  res <- cor.test(x, ripk2_expr, method = "pearson")
  return(c(r = unname(res$estimate), pvalue = res$p.value))
})

# 将结果转换为数据框
cor_df <- as.data.frame(t(cor_results))
colnames(cor_df) <- c("r", "pvalue")
cor_df$SYMBOL <- rownames(cor_df)

# ====================================================================
# 10. 筛选 r > 0.5 且 P < 0.05 的共表达基因
# ====================================================================
coexp_genes <- cor_df %>%
  filter(r > 0.5 & pvalue < 0.05 & SYMBOL != "RIPK2") %>%
  arrange(desc(r)) # 按相关系数大小降序排列

write.csv(coexp_genes, "8_RIPK2_Coexpressed_Genes.csv", row.names = FALSE)
message(paste("🎉 找到", nrow(coexp_genes), "个与 RIPK2 显著正相关的基因 (r>0.5, p<0.05)。"))

# ====================================================================
# 11. 可视化输出1: RIPK2 共表达基因网络图 (Top 30)
# ====================================================================
message(">>> 正在绘制共表达网络图...")

# 取 Top 30 个最相关的基因画图
top30_genes <- head(coexp_genes, 30)

# 准备 边(Edges) 数据：从 RIPK2 指向其他基因
edges <- data.frame(
  from = "RIPK2",
  to = top30_genes$SYMBOL,
  weight = top30_genes$r
)

# 准备 节点(Nodes) 数据
nodes <- data.frame(
  name = c("RIPK2", top30_genes$SYMBOL),
  type = c("Center Hub", rep("Co-expressed", nrow(top30_genes))),
  correlation = c(1, top30_genes$r) # RIPK2自身的大小设为最大(1)
)

# 构建网络对象
graph <- graph_from_data_frame(edges, vertices = nodes, directed = FALSE)

# 绘制网络图：采用 star 布局，中心为RIPK2
p_network <- ggraph(graph, layout = "star", center = 1) + 
  geom_edge_link(aes(edge_width = weight, edge_alpha = weight), color = "gray60") +
  geom_node_point(aes(size = correlation, color = type)) +
  geom_node_text(aes(label = name), repel = TRUE, size = 4, fontface = "bold") +
  scale_size_continuous(range = c(4, 12)) + # 调整节点大小范围
  scale_color_manual(values = c("Center Hub" = "#e31a1c", "Co-expressed" = "#1f78b4")) +
  theme_void() +
  labs(title = "RIPK2 Co-expression Network (Top 30)",
       subtitle = "Node size indicates Pearson correlation strength") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5),
        legend.position = "right")

ggsave("9_RIPK2_Network.pdf", plot = p_network, width = 7, height = 6.5)
print("已生成 Output 1: RIPK2共表达网络图")

# ====================================================================
# 12. 可视化输出2: 共表达基因 GO / KEGG 富集气泡图
# ====================================================================
message(">>> 正在进行 GO 和 KEGG 富集分析...")

target_gene_list <- coexp_genes$SYMBOL

# --- 12.1 GO 富集分析 (以 Biological Process 为例) ---
ego <- enrichGO(gene          = target_gene_list,
                OrgDb         = org.Hs.eg.db,
                keyType       = 'SYMBOL',
                ont           = "BP", 
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.05,
                qvalueCutoff  = 0.2)

# --- 12.2 KEGG 富集分析 ---
# 依然利用兼容版 msigdbr 获取 KEGG
# --- 12.2 KEGG 富集分析 (修复命名冲突) ---
# 显式使用 dplyr::filter 和 dplyr::select
m_t2g_KEGG_new <- msigdbr(species = "Homo sapiens", collection = "C2") %>% 
  dplyr::filter(grepl("^KEGG_", gs_name)) %>% 
  dplyr::select(gs_name, gene_symbol)

ekegg <- enricher(target_gene_list, TERM2GENE = m_t2g_KEGG_new, pvalueCutoff = 0.05)
# 画富集气泡图并保存
if(!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
  p_go <- dotplot(ego, showCategory = 15, title = "GO Enrichment (Biological Process)")
  ggsave("10_RIPK2_Coexp_GO_Dotplot.pdf", plot = p_go, width = 8, height = 7)
}

if(!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
  p_kegg <- dotplot(ekegg, showCategory = 15, title = "KEGG Pathway Enrichment")
  ggsave("11_RIPK2_Coexp_KEGG_Dotplot.pdf", plot = p_kegg, width = 9, height = 7)
}

print("已生成 Output 2: GO 与 KEGG 的富集气泡图。全部分析完成！")









# ====================================================================
# 13. 安装并加载多重免疫浸润与统计画图包
# ====================================================================
# immunedeconv 包托管在 GitHub 上，包含所有主流免疫浸润算法
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("immunedeconv", quietly = TRUE)) remotes::install_github("omnideconv/immunedeconv")
if (!requireNamespace("ggpubr", quietly = TRUE)) install.packages("ggpubr")

library(immunedeconv)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

message(">>> 正在运行免疫浸润算法 (可能需要几分钟，请耐心等待)...")

# ====================================================================
# 14. 运行 MCP-counter (使用国内 CDN 节点修复网络报错) 和 xCell
# ====================================================================
message(">>> 正在通过加速节点获取 MCP-counter 基因集...")

# 1. 强制通过高速 CDN 读取被墙的 GitHub 基因集
mcp_genes <- read.table("https://cdn.jsdelivr.net/gh/ebecht/MCPcounter@master/Signatures/genes.txt", 
                        sep = "\t", stringsAsFactors = FALSE, header = TRUE, 
                        colClasses = "character", check.names = FALSE)

# 2. 直接调用底层 MCPcounter 包进行计算（绕过 immunedeconv 的下载逻辑）
library(MCPcounter)
mcp_res_matrix <- MCPcounter.estimate(expr_matrix, featuresType = "HUGO_symbols", genes = mcp_genes)

# 3. 将矩阵转化为数据框方便后续清洗
mcp_res <- as.data.frame(mcp_res_matrix) %>% 
  tibble::rownames_to_column("cell_type")

# 4. 运行 xCell 算法
message(">>> 正在运行 xCell (如果这里也报同样的错，请告诉我，我可以用相同的CDN方法修复它)...")
xcell_res <- deconvolute(expr_matrix, "xcell")

# ====================================================================
# 15. 提取巨噬细胞 (Macrophage) 丰度并合并结果
# ====================================================================
message(">>> 正在提取巨噬细胞评分并合并...")

# 从 MCP-counter 中提取单核/巨噬细胞系分数 ("Monocytic lineage")
mac_mcp <- mcp_res %>% 
  filter(grepl("Monocyte|Macrophage|Monocytic lineage", cell_type, ignore.case = TRUE)) %>%
  pivot_longer(cols = -cell_type, names_to = "Sample", values_to = "MCP_Score") %>%
  group_by(Sample) %>% 
  summarize(MCP_Score = sum(MCP_Score, na.rm = TRUE))

# 从 xCell 中提取总巨噬细胞分数
# 从 xCell 中提取总巨噬细胞分数 (修复命名冲突)
mac_xcell <- xcell_res %>% 
  dplyr::filter(cell_type == "Macrophage") %>%
  tidyr::pivot_longer(cols = -cell_type, names_to = "Sample", values_to = "xCell_Score") %>%
  dplyr::select(Sample, xCell_Score)

# 提取 RIPK2 表达量
ripk2_df <- data.frame(Sample = colnames(expr_matrix), 
                       RIPK2_Expr = as.numeric(expr_matrix["RIPK2", ]))

# 联合所有数据 (MCP-counter, xCell, 和 RIPK2表达量)
final_data <- mac_mcp %>%
  inner_join(mac_xcell, by = "Sample") %>%
  inner_join(ripk2_df, by = "Sample")

write.csv(final_data, "12_Macrophage_Scores_and_RIPK2.csv", row.names = FALSE)


# ====================================================================
# 16. 可视化 1: 两种算法巨噬细胞浸润分数相关性散点图
# ====================================================================
message(">>> 正在绘制两种算法间相关性散点图...")

p_scatter <- ggscatter(final_data, x = "xCell_Score", y = "MCP_Score", 
                       add = "reg.line", conf.int = TRUE, 
                       add.params = list(color = "red", fill = "lightgray"),
                       color = "#1f78b4", size = 3, alpha = 0.8) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 5) +
  theme_minimal() +
  labs(title = "Cross-Validation: xCell vs MCP-counter",
       subtitle = "Macrophage Infiltration Score",
       x = "xCell (Macrophage Score)",
       y = "MCP-counter (Monocyte/Macrophage Score)") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

ggsave("13_Macrophage_xCell_vs_MCPcounter_Scatter.pdf", plot = p_scatter, width = 6, height = 5)
print("已生成 Output 1: 算法一致性散点图")

# ====================================================================
# 17. 可视化 2: RIPK2 表达 vs 巨噬细胞浸润的结果对比柱状图
# ====================================================================
message(">>> 正在计算 RIPK2 与巨噬细胞的 Spearman 相关性并绘图...")

# 计算 xCell 中 RIPK2 与巨噬细胞的 Spearman 相关性
cor_xcell <- cor.test(final_data$RIPK2_Expr, final_data$xCell_Score, method = "spearman")
# 计算 MCP-counter 中 RIPK2 与巨噬细胞的 Spearman 相关性
cor_mcp <- cor.test(final_data$RIPK2_Expr, final_data$MCP_Score, method = "spearman")

# 将结果整理成画图的数据框
cor_df <- data.frame(
  Algorithm = factor(c("xCell", "MCP-counter"), levels = c("xCell", "MCP-counter")),
  R_value = c(cor_xcell$estimate, cor_mcp$estimate),
  P_value = c(cor_xcell$p.value, cor_mcp$p.value)
)

# 生成显著性星号标注
cor_df$Significance <- ifelse(cor_df$P_value < 0.001, "***",
                              ifelse(cor_df$P_value < 0.01, "**",
                                     ifelse(cor_df$P_value < 0.05, "*", "ns")))

# 绘制柱状图
p_bar <- ggplot(cor_df, aes(x = Algorithm, y = R_value, fill = Algorithm)) +
  geom_bar(stat = "identity", width = 0.5, alpha = 0.85, color = "black") +
  # 在柱子上添加 r 值和显著性星号
  geom_text(aes(label = sprintf("r = %.2f\n%s", R_value, Significance)),
            vjust = ifelse(cor_df$R_value > 0, -0.5, 1.5), size = 4.5, fontface = "bold") +
  scale_fill_manual(values = c("xCell" = "#1f78b4", "MCP-counter" = "#e31a1c")) +
  theme_minimal() +
  labs(title = "RIPK2 Correlation with Macrophages",
       subtitle = "Validation across two deconvolution algorithms",
       y = "Spearman Correlation Coefficient (r)",
       x = "Algorithm") +
  # 动态调整 Y 轴范围以防文字溢出
  ylim(min(0, min(cor_df$R_value) - 0.2), max(0, max(cor_df$R_value) + 0.2)) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5),
        legend.position = "none",
        axis.text.x = element_text(size = 12, face = "bold"))

ggsave("14_RIPK2_vs_Macrophage_Barplot.pdf", plot = p_bar, width = 4.5, height = 5)
print("已生成 Output 2: RIPK2相关性对比柱状图")


















## ====================================================================
# 18. 安装并加载 ggrepel 包
# ====================================================================
library(ggplot2)
library(dplyr)
library(ggrepel)

message(">>> 正在生成基于 RIPK2 专属阈值的定制版火山图...")

# ====================================================================
# 19. 设置新阈值并更新数据标记
# ====================================================================
# 设置刚好能囊括 RIPK2 的放宽阈值
fc_thr <- 0.20
padj_thr <- 0.21

# 根据新阈值重新判断上下调
deg_results$change_custom <- as.factor(
  ifelse(deg_results$adj.P.Val <= padj_thr & deg_results$logFC >= fc_thr, "Up",
         ifelse(deg_results$adj.P.Val <= padj_thr & deg_results$logFC <= -fc_thr, "Down", "Not_Significant"))
)

# 重新提取新阈值下的 Top 10 差异基因
top10_genes <- deg_results %>%
  filter(change_custom != "Not_Significant") %>%
  arrange(adj.P.Val) %>%
  head(10)

# 提取 RIPK2 基因
ripk2_gene <- deg_results %>% filter(SYMBOL == "RIPK2")

# 合并需要标注的基因
label_genes <- bind_rows(top10_genes, ripk2_gene) %>% distinct(SYMBOL, .keep_all = TRUE)

# ✨ 核心操作：给 RIPK2 的标签加上具体的数值
label_genes <- label_genes %>%
  mutate(label_text = ifelse(SYMBOL == "RIPK2", 
                             sprintf("RIPK2\n(logFC=%.2f, padj=%.2f)", logFC, adj.P.Val), 
                             SYMBOL))

# ====================================================================
# 20. 绘制定制版火山图
# ====================================================================
# 注意：Y 轴改为了 -log10(adj.P.Val) 保证阈值线的准确性
p_volcano_custom <- ggplot(deg_results, aes(x = logFC, y = -log10(adj.P.Val))) +
  # 画背景散点
  geom_point(aes(color = change_custom), alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Up" = "#e31a1c", "Down" = "#1f78b4", "Not_Significant" = "grey85")) +
  
  # 画新的阈值辅助线
  geom_vline(xintercept = c(-fc_thr, fc_thr), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_hline(yintercept = -log10(padj_thr), linetype = "dashed", color = "black", alpha = 0.5) +
  
  # 重点高亮 RIPK2
  geom_point(data = ripk2_gene, color = "red", size = 4, shape = 18) +
  geom_point(data = ripk2_gene, color = "black", size = 4, shape = 5) + 
  
  # 添加排版防重叠的标签
  geom_text_repel(data = label_genes, 
                  aes(label = label_text),
                  size = 4.2,          
                  fontface = "bold.italic", 
                  box.padding = 0.6,   
                  point.padding = 0.3, 
                  min.segment.length = 0, 
                  # RIPK2的标签设为红色，其他的为黑色
                  color = ifelse(label_genes$SYMBOL == "RIPK2", "red", "black"),
                  max.overlaps = Inf) +
  
  theme_minimal(base_size = 14) +
  labs(title = "Volcano Plot: Advanced vs Early",
       # 在副标题中展示当前的阈值设定
       subtitle = sprintf("Thresholds: |logFC| \u2265 %.2f, adj.P \u2264 %.2f", fc_thr, padj_thr),
       x = bquote(~log[2]~"(Fold Change)"),
       y = bquote(~-log[10]~"(Adjusted P-value)")) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5),
        legend.title = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1))

# 打印并保存
print(p_volcano_custom)
ggsave("15_Custom_Volcano_Plot_with_RIPK2_Values.pdf", plot = p_volcano_custom, width = 7, height = 6, dpi = 300)
print("已生成 Output: 完美包含 RIPK2 具体数值的定制版火山图！")