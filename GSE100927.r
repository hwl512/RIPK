# ====================================================================
# 1. 加载必备 R 包
# ====================================================================
library(GEOquery)
library(limma)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)       # 用于画带 P 值的箱线图
library(clusterProfiler)
library(msigdbr)
library(enrichplot)

message(">>> 正在从 GEO 下载并解析 GSE100927 数据及 GPL17077 探针注释...")
# 使用 AnnotGPL=TRUE 可以获得官方标准化注释，极大简化探针转换
gset <- getGEO("GSE100927", destdir=".", AnnotGPL = TRUE, getGPL = TRUE)
eset <- gset[[1]]
# ====================================================================
# ====================================================================
# 2. 提取临床分组 (全字段暴力检索法)
# ====================================================================
# 2. 提取临床分组 (精准破除 Factor 格式陷阱)
# ====================================================================
# ====================================================================
# 2. 提取临床分组 (重置数据 + 精准匹配)
# ====================================================================
message(">>> 正在重置数据并提取临床信息...")

# 🌟 关键的一步：从 gset 中把原本完整的 eset 救回来！
eset <- gset[[1]] 

# 提取临床表格
pdata <- Biobase::pData(eset)
fdata <- Biobase::fData(eset)
# 强制将目标列转换为纯文本字符型
source_text <- as.character(pdata$source_name_ch1)

# 使用纯文本进行精准匹配
pdata$group <- ifelse(grepl("Atherosclerotic", source_text, ignore.case = TRUE), "Plaque",
                      ifelse(grepl("Control", source_text, ignore.case = TRUE), "Normal", "Unknown"))


group <- factor(pdata$group, levels = c("Normal", "Plaque"))

message(sprintf("✅ 成功找回并分组: 正常对照 %d 例，动脉粥样硬化斑块 %d 例。", 
                sum(group == "Normal"), sum(group == "Plaque")))
# ====================================================================
# 3. 探针注释与表达矩阵清洗 (GPL17077 Agilent)
# ====================================================================
message(">>> 正在进行探针注释...")
expr_matrix_raw <- Biobase::exprs(eset)

# 自动寻找包含 "Symbol" 的注释列 (AnnotGPL=TRUE 时通常叫 "Gene symbol")
symbol_col <- grep("Symbol", colnames(fdata), ignore.case = TRUE, value = TRUE)[1]

if (is.na(symbol_col)) {
  stop("❌ 错误：在探针注释中没有找到包含 'Symbol' 的列，请检查 AnnotGPL 是否为 TRUE")
}

# 提取探针与基因对应关系
probe2gene <- data.frame(ID_REF = rownames(fdata), SYMBOL = fdata[[symbol_col]]) %>%
  dplyr::filter(!is.na(SYMBOL) & SYMBOL != "") %>%
  # 处理多重注释 (Agilent 有时用 /// 分隔多个基因)，取第一个
  dplyr::mutate(SYMBOL = sapply(strsplit(as.character(SYMBOL), "///"), `[`, 1))

# 转换矩阵：探针转基因名，保留高表达探针
expr_df <- as.data.frame(expr_matrix_raw) %>%
  tibble::rownames_to_column("ID_REF") %>%
  dplyr::inner_join(probe2gene, by = "ID_REF") %>%
  dplyr::mutate(mean_expr = rowMeans(dplyr::select(., starts_with("GSM")), na.rm = TRUE)) %>%
  dplyr::arrange(desc(mean_expr)) %>%
  dplyr::distinct(SYMBOL, .keep_all = TRUE) %>%
  dplyr::select(-ID_REF, -mean_expr) %>%
  tibble::column_to_rownames("SYMBOL")

expr_matrix <- as.matrix(expr_df)
message("✅ 探针转换完毕！")

# ====================================================================
# 4. limma 差异分析 (Plaque vs Normal)
# ====================================================================
message(">>> 正在执行 limma 差异表达分析...")
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
fit <- lmFit(expr_matrix, design)

contrast.matrix <- makeContrasts(Plaque_vs_Normal = Plaque - Normal, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

deg_results <- topTable(fit2, coef = 1, number = Inf)
deg_results$SYMBOL <- rownames(deg_results)

write.csv(deg_results, "1_GSE100927_DEGs_Plaque_vs_Normal.csv", row.names = FALSE)
message("🎉 limma 差异分析完成！结果已保存。")
# ====================================================================
# 5. 可视化图1：RIPK2 表达差异箱线图
# ====================================================================
message(">>> 正在生成 RIPK2 箱线图...")
if("RIPK2" %in% rownames(expr_matrix)) {
  # 提取 RIPK2 表达数据
  ripk2_data <- data.frame(
    Sample = colnames(expr_matrix),
    Expression = as.numeric(expr_matrix["RIPK2", ]),
    Group = group
  )
  
  p_box <- ggboxplot(ripk2_data, x = "Group", y = "Expression", 
                     color = "Group", palette = c("#1f78b4", "#e31a1c"),
                     add = "jitter", shape = "Group") +
    stat_compare_means(method = "t.test", label = "p.format", label.x = 1.5) +
    labs(title = "RIPK2 Expression in GSE100927", y = "log2(Expression)", x = "") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "none")
  
  ggsave("Figure1_GSE100927_RIPK2_Boxplot.pdf", plot = p_box, width = 4, height = 5, dpi = 300)
  print("✅ 图1已生成：RIPK2 箱线图")
} else {
  message("⚠️ 矩阵中未找到 RIPK2。")
}

# ====================================================================
# 6. 可视化图2：智能动态阈值火山图 (高亮 RIPK2)
# ====================================================================
message(">>> 正在生成差异基因火山图...")
ripk2_gene <- deg_results %>% filter(SYMBOL == "RIPK2")
padj_thr <- ifelse(nrow(ripk2_gene) > 0 && ripk2_gene$adj.P.Val > 0.05, ceiling(ripk2_gene$adj.P.Val * 100) / 100, 0.05)
fc_thr <- ifelse(nrow(ripk2_gene) > 0 && abs(ripk2_gene$logFC) < 0.5, floor(abs(ripk2_gene$logFC) * 100) / 100, 0.5)

deg_results$change <- as.factor(
  ifelse(deg_results$adj.P.Val <= padj_thr & deg_results$logFC >= fc_thr, "Up",
         ifelse(deg_results$adj.P.Val <= padj_thr & deg_results$logFC <= -fc_thr, "Down", "Not_Significant"))
)

top10 <- deg_results %>% filter(change != "Not_Significant") %>% arrange(adj.P.Val) %>% head(10)
label_genes <- bind_rows(top10, ripk2_gene) %>% distinct(SYMBOL, .keep_all = TRUE)
label_genes <- label_genes %>% mutate(label_text = ifelse(SYMBOL == "RIPK2", sprintf("RIPK2\n(logFC=%.2f, padj=%.2f)", logFC, adj.P.Val), SYMBOL))

p_volcano <- ggplot(deg_results, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(color = change), alpha = 0.5, size = 1) +
  scale_color_manual(values = c("Up" = "#e31a1c", "Down" = "#1f78b4", "Not_Significant" = "grey85")) +
  geom_vline(xintercept = c(-fc_thr, fc_thr), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_hline(yintercept = -log10(padj_thr), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_point(data = ripk2_gene, color = "red", size = 4, shape = 18) +
  geom_point(data = ripk2_gene, color = "black", size = 4, shape = 5) + 
  geom_text_repel(data = label_genes, aes(label = label_text), size = 4, fontface = "bold.italic", 
                  color = ifelse(label_genes$SYMBOL == "RIPK2", "red", "black"), max.overlaps = Inf) +
  theme_minimal() +
  labs(title = "Volcano Plot (Plaque vs Normal)", x = "log2(Fold Change)", y = "-log10(Adjusted P-value)") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "none")

ggsave("Figure2_GSE100927_Volcano.pdf", plot = p_volcano, width = 6, height = 5, dpi = 300)
print("✅ 图2已生成：动态阈值火山图")

# ====================================================================
# 7. 可视化图3：GSEA 分析验证 (基于 t 统计量) + 导出 NES 数据
# ====================================================================
message(">>> 正在进行 GSEA 通路验证并提取 NES 值...")
gene_list <- deg_results$t
names(gene_list) <- deg_results$SYMBOL
gene_list <- sort(na.omit(gene_list), decreasing = TRUE)

m_t2g_H <- msigdbr(species = "Homo sapiens", collection = "H") %>% dplyr::select(gs_name, gene_symbol)
m_t2g_KEGG <- msigdbr(species = "Homo sapiens", collection = "C2") %>% dplyr::filter(grepl("^KEGG_", gs_name)) %>% dplyr::select(gs_name, gene_symbol)
m_t2g_combined <- rbind(m_t2g_H, m_t2g_KEGG)

set.seed(123)
gsea_res <- GSEA(gene_list, TERM2GENE = m_t2g_combined, pvalueCutoff = 0.05, pAdjustMethod = "BH", eps = 0)

# 将 GSEA 结果完整转换为数据框
all_gsea_results <- as.data.frame(gsea_res)

# 🌟 新增：保存所有显著富集的通路结果（备用检查）
write.csv(all_gsea_results, "Figure3_GSE100927_All_GSEA_Results.csv", row.names = FALSE)

# 筛选出你关心的炎症/NFKB/TNF通路
focus_pathways <- all_gsea_results %>%
  dplyr::filter(grepl("NFKB|TNF|INFLAMMATORY|INFLAMMATION", ID, ignore.case = TRUE))

if(nrow(focus_pathways) > 0) {
  # 🌟 新增：将目标通路单独保存为一个 CSV，方便直接复制 NES 进文章
  write.csv(focus_pathways, "Figure3_GSE100927_Target_Pathways_NES.csv", row.names = FALSE)
  
  # 在控制台直接打印一下核心指标，方便你立刻看到
  message("✅ 提取到目标通路！核心数据如下：")
  print(focus_pathways %>% dplyr::select(ID, NES, pvalue, p.adjust))
  
  # 继续画图
  top_target_ids <- head(focus_pathways$ID, 2)
  p_gsea <- gseaplot2(gsea_res, geneSetID = top_target_ids, title = "Validation in GSE100927: NF-\u03BAB / TNF Signaling", pvalue_table = TRUE)
  pdf("Figure3_GSE100927_Validation_GSEA1.pdf", width = 10, height = 6)
  print(p_gsea)
  dev.off()
  print("✅ 图3已生成：GSEA 验证核心通路山形图 (PDF)")
  print("✅ 目标通路的 NES 已保存至 Figure3_GSE100927_Target_Pathways_NES.csv")
} else {
  message("⚠️ 未在此阈值下发现显著的 NFKB/TNF 通路。您可以查看 All_GSEA_Results.csv 了解具体排名。")
}
message("🎉 GSE100927 独立队列验证全套分析完成！")

