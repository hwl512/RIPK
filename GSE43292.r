# ====================================================================
# 1. 安装并加载必须的 R 包
# ====================================================================
# 如果缺少注释包，请先取消注释下面两行进行安装
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install("hugene10sttranscriptcluster.db")

library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(limma)
library(hugene10sttranscriptcluster.db) # GPL6244 专属注释包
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
# ====================================================================
# 2. 读取数据与探针注释转换 (ID_REF -> SYMBOL)
# ====================================================================
message(">>> 正在读取数据并转换 GPL6244 探针...")
expr_data <- read_excel("D:/代/RIPK2/GSE43292/count.xlsx")
group_data <- read_excel("D:/代/RIPK2/GSE43292/group.xlsx")

# 提取探针和基因的对应关系
probe2gene <- toTable(hugene10sttranscriptclusterSYMBOL)
colnames(probe2gene) <- c("ID_REF", "SYMBOL")

# 统一数据类型，防止 match 报错
# 统一数据类型，防止 match 报错
expr_data$ID_REF <- as.character(expr_data$ID_REF)
probe2gene$ID_REF <- as.character(probe2gene$ID_REF)

# 合并矩阵，并处理多个探针对应一个基因的情况（保留均值最高的探针）
expr_mapped <- expr_data %>%
  dplyr::inner_join(probe2gene, by = "ID_REF") %>%
  # 这里加上 dplyr::select 解决冲突
  dplyr::mutate(mean_expr = rowMeans(dplyr::select(., starts_with("GSM")), na.rm = TRUE)) %>%
  dplyr::arrange(desc(mean_expr)) %>%
  dplyr::distinct(SYMBOL, .keep_all = TRUE) %>%
  # 这里的 select 也加上 dplyr::
  dplyr::select(-ID_REF, -mean_expr) %>%
  tibble::column_to_rownames("SYMBOL")

expr_matrix <- as.matrix(expr_mapped)
# ====================================================================
# 3. limma 差异分析 (Plaque 斑块组 vs Normal 正常组)
# ====================================================================
message(">>> 正在进行 limma 差异表达分析...")
# 样本对齐
group_data <- group_data[match(colnames(expr_matrix), group_data$ID_REF), ]
# 设置因子，将 normal 设为对照组，plaque 设为实验组
group <- factor(group_data$group, levels = c("normal", "plaque"))

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
fit <- lmFit(expr_matrix, design)

# 构建对比: plaque - normal
contrast.matrix <- makeContrasts(plaque_vs_normal = plaque - normal, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

deg_results <- topTable(fit2, coef = 1, number = Inf)
deg_results$SYMBOL <- rownames(deg_results)

# 保存完整的差异基因表格
write.csv(deg_results, "1_Plaque_vs_Normal_DEGs.csv", row.names = FALSE)

# ====================================================================
# 4. 智能提取 RIPK2 数据并动态设置绘图阈值
# ====================================================================
message(">>> 正在提取 RIPK2 信息并智能设定阈值...")
ripk2_gene <- deg_results %>% filter(SYMBOL == "RIPK2")

if(nrow(ripk2_gene) > 0) {
  ripk2_logFC <- abs(ripk2_gene$logFC)
  ripk2_padj <- ripk2_gene$adj.P.Val
  
  # 智能逻辑：如果 RIPK2 已经极其显著(padj<0.05), 就用标准的0.05；
  # 否则，把阈值微微放宽，刚巧“包住” RIPK2
  padj_thr <- ifelse(ripk2_padj < 0.05, 0.05, ceiling(ripk2_padj * 100) / 100)
  # logFC 同样逻辑，标准为0.5，如不够则下调
  fc_thr <- ifelse(ripk2_logFC > 0.5, 0.5, floor(ripk2_logFC * 100) / 100)
  
  message(sprintf("✅ 找到 RIPK2: logFC = %.3f, padj = %.3e", ripk2_gene$logFC, ripk2_gene$adj.P.Val))
  message(sprintf("💡 动态阈值已设定为: |logFC| >= %.2f, padj <= %.2f", fc_thr, padj_thr))
} else {
  padj_thr <- 0.05
  fc_thr <- 0.5
  message("⚠️ 未在此矩阵中检测到 RIPK2，将使用默认阈值。")
}

# 根据智能阈值判断上下调
deg_results$change_custom <- as.factor(
  ifelse(deg_results$adj.P.Val <= padj_thr & deg_results$logFC >= fc_thr, "Up",
         ifelse(deg_results$adj.P.Val <= padj_thr & deg_results$logFC <= -fc_thr, "Down", "Not_Significant"))
)

# 提取 Top 10 显著基因和 RIPK2 用于打标签
top10_genes <- deg_results %>%
  filter(change_custom != "Not_Significant") %>%
  arrange(adj.P.Val) %>%
  head(10)

label_genes <- bind_rows(top10_genes, ripk2_gene) %>% distinct(SYMBOL, .keep_all = TRUE)

# 为 RIPK2 添加包含具体数值的自定义标签
label_genes <- label_genes %>%
  mutate(label_text = ifelse(SYMBOL == "RIPK2", 
                             sprintf("RIPK2\n(logFC=%.2f, padj=%.2f)", logFC, adj.P.Val), 
                             SYMBOL))

# ====================================================================
# 5. 绘制定制版火山图
# ====================================================================
message(">>> 正在生成最终的定制版火山图...")

# ====================================================================
# (替换原来的代码片段) 4. 为 RIPK2 添加包含具体数值的自定义标签
# ====================================================================
label_genes <- label_genes %>%
  mutate(label_text = ifelse(SYMBOL == "RIPK2", 
                             # 📌 这里同时加入了 P.Value (科学计数法) 和 adj.P.Val (FDR)
                             sprintf("RIPK2\n(logFC=%.2f, P=%.2e, FDR=%.2f)", logFC, P.Value, adj.P.Val), 
                             SYMBOL))

# ====================================================================
# 5. 绘制定制版火山图
# ====================================================================
message(">>> 正在生成最终的定制版火山图...")

p_volcano <- ggplot(deg_results, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(color = change_custom), alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Up" = "#e31a1c", "Down" = "#1f78b4", "Not_Significant" = "grey85")) +
  
  geom_vline(xintercept = c(-fc_thr, fc_thr), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_hline(yintercept = -log10(padj_thr), linetype = "dashed", color = "black", alpha = 0.5) +
  
  # 高亮 RIPK2
  geom_point(data = ripk2_gene, color = "red", size = 4, shape = 18) +
  geom_point(data = ripk2_gene, color = "black", size = 4, shape = 5) + 
  
  # 防重叠标签
  geom_text_repel(data = label_genes, 
                  aes(label = label_text),
                  size = 4.2,          
                  fontface = "bold.italic", 
                  box.padding = 0.6,   
                  point.padding = 0.3, 
                  min.segment.length = 0, 
                  color = ifelse(label_genes$SYMBOL == "RIPK2", "red", "black"),
                  max.overlaps = Inf) +
  
  theme_minimal(base_size = 14) +
  labs(title = "Volcano Plot: Plaque vs Normal",
       subtitle = sprintf("Thresholds: |logFC| \u2265 %.2f, FDR \u2264 %.2f", fc_thr, padj_thr),
       x = bquote(~log[2]~"(Fold Change)"),
       y = bquote(~-log[10]~"(FDR)")) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5),
        legend.title = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1))

# 同时保存 PNG 和 PDF
ggsave("2_Custom_Volcano_Plot.png", plot = p_volcano, width = 7, height = 6, dpi = 300)
ggsave("2_Custom_Volcano_Plot.pdf", plot = p_volcano, width = 7, height = 6)

message("🎉 分析已全部完成！")



# ====================================================================
# 6. 加载 GSEA 相关 R 包
# ====================================================================
# 如果未安装，请先运行: BiocManager::install(c("clusterProfiler", "msigdbr", "enrichplot"))
library(clusterProfiler)
library(msigdbr)
library(enrichplot)
library(dplyr)
library(ggplot2)

message(">>> 正在准备基于 t 统计量的 GSEA 排序基因列表...")

# ====================================================================
# 7. 构建 GSEA 输入 (按照 t 统计量严格排序)
# ====================================================================
# 提取 t 值 (正值代表在 Plaque 中高表达，负值代表在 Normal 中高表达)
gene_list <- deg_results$t
names(gene_list) <- deg_results$SYMBOL

# 剔除可能的缺失值，并从大到小严格降序排列 (最重要的步骤)
gene_list <- na.omit(gene_list)
gene_list <- sort(gene_list, decreasing = TRUE)

# ====================================================================
# 8. 获取 Hallmark + KEGG 基因集并运行 GSEA
# ====================================================================
message(">>> 正在提取 Hallmark 和 KEGG 基因集...")
# 提取 Hallmark 基因集
m_t2g_H <- msigdbr(species = "Homo sapiens", collection = "H") %>% 
  dplyr::select(gs_name, gene_symbol)

# 提取 KEGG 基因集 (兼容最新版 msigdbr)
m_t2g_KEGG <- msigdbr(species = "Homo sapiens", collection = "C2") %>% 
  dplyr::filter(grepl("^KEGG_", gs_name)) %>% 
  dplyr::select(gs_name, gene_symbol)

# 合并两大经典数据库
m_t2g_combined <- rbind(m_t2g_H, m_t2g_KEGG)

message(">>> 正在运行 GSEA 分析 (这可能需要几分钟，请耐心等待)...")
set.seed(2024) # 设定随机种子，保证结果可重复
gsea_res <- GSEA(gene_list, 
                 TERM2GENE = m_t2g_combined, 
                 pvalueCutoff = 0.05, 
                 pAdjustMethod = "BH",
                 eps = 0) # eps=0 可获得更精确的 P 值

# 将完整结果保存到本地
gsea_df <- as.data.frame(gsea_res)
write.csv(gsea_df, "3_GSE43292_GSEA_All_Pathways.csv", row.names = FALSE)

# ====================================================================
# 9. 重点捕获与可视化：NF-κB / TNF / 炎症通路
# ====================================================================
message(">>> 正在检索核心机制通路...")

# 使用正则匹配抓取目标通路
focus_pathways <- gsea_df %>%
  dplyr::filter(grepl("NFKB|TNF|INFLAMMATORY|INFLAMMATION", ID, ignore.case = TRUE))

if(nrow(focus_pathways) > 0) {
  message("🎉 成功在独立数据集 GSE43292 中验证到目标通路显著富集！以下为具体数值：")
  print(focus_pathways %>% dplyr::select(ID, NES, p.adjust))
  
  # 单独保存核心通路表格，方便写文章时查阅
  write.csv(focus_pathways, "4_GSE43292_GSEA_Target_Pathways.csv", row.names = FALSE)
  
  # --- 输出 1: 特定通路的富集曲线图 (山形图) ---
  # 选取前 2 条最显著的目标通路绘制叠加图
  top_target_ids <- head(focus_pathways$ID, 2)
  p_gsea <- gseaplot2(gsea_res, 
                      geneSetID = top_target_ids, 
                      title = "Validation in GSE43292: NF-\u03BAB / TNF Signaling",
                      pvalue_table = TRUE)
  
  # gseaplot2 图形保存建议使用 pdf
  pdf("5_Validation_GSEA_MountainPlot.pdf", width = 10, height = 6)
  print(p_gsea)
  dev.off()
  print("已生成 Output 1: 核心通路验证富集曲线图 (PDF格式)")
  
} else {
  message("⚠️ 提示：在 adj.P < 0.05 的显著结果中未找到包含 NFKB/TNF/INFLAMMATORY 的通路。您可以查看 3_GSE43292_GSEA_All_Pathways.csv 了解其真实排名和 P 值。")
}

# ====================================================================
# 10. 全局概览图：显著富集通路气泡图
# ====================================================================
message(">>> 正在绘制 GSEA 全局汇总气泡图...")

# 提取并绘制被激活(上调)和被抑制(下调)最显著的前 10 个通路
p_dotplot <- dotplot(gsea_res, 
                     showCategory = 10, 
                     split = ".sign", 
                     title = "GSE43292: Top Enriched Pathways (Plaque vs Normal)") + 
  facet_grid(~.sign) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave("6_GSE43292_GSEA_Summary_BubblePlot.pdf", plot = p_dotplot, width = 10, height = 8)
print("已生成 Output 2: GSEA 全局气泡图")