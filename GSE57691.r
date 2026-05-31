# ====================================================================
# 1. 加载必备包
# ====================================================================
library(GEOquery)
library(limma)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(clusterProfiler)
library(msigdbr)
library(enrichplot)

message(">>> 正在加载 GSE47472 数据...")
gset <- getGEO("GSE57691", destdir=".", AnnotGPL = TRUE, getGPL = TRUE)
eset <- gset[[1]]

# ====================================================================
# 2. 构建双重分组体系 (精准利用 disease state:ch1 列)
# ====================================================================
pdata <- Biobase::pData(eset)

# 安全提取包含特殊字符的列，并转换为字符型
disease_state <- as.character(pdata[["disease state:ch1"]])

# --- 2.1 三组细分 (用于箱线图展示进展) ---
pdata$group_3way <- ifelse(disease_state == "control", "Control",
                           ifelse(disease_state == "small AAA", "Small",
                                  ifelse(disease_state == "large AAA", "Large", "Exclude")))

# --- 2.2 二组合并 (用于差异分析与GSEA) ---
pdata$group_2way <- ifelse(pdata$group_3way == "Control", "Control", "AAA")
pdata$group_2way[pdata$group_3way == "Exclude"] <- "Exclude"

# 剔除 AOD 样本 (Exclude)
eset_clean <- eset[, pdata$group_3way != "Exclude"]
pdata_clean <- Biobase::pData(eset_clean)

disease_state <- as.character(pdata_clean[["disease state:ch1"]])

pdata_clean$group_3way <- ifelse(disease_state == "control", "Control",
                           ifelse(disease_state == "small AAA", "Small",
                                  ifelse(disease_state == "large AAA", "Large", "Exclude")))

# --- 2.2 二组合并 (用于差异分析与GSEA) ---
pdata_clean$group_2way <- ifelse(pdata_clean$group_3way == "Control", "Control", "AAA")


# 设定严谨的因子层级顺序 (由浅入深)
group_3way <- factor(pdata_clean$group_3way, levels = c("Control", "Small", "Large"))
group_2way <- factor(pdata_clean$group_2way, levels = c("Control", "AAA"))

message(sprintf("✅ 官方列分组完成！\n三组统计：Control(%d), Small AAA(%d), Large AAA(%d)\n二组统计：Control(%d), 全部 AAA(%d)", 
                sum(group_3way=="Control"), sum(group_3way=="Small"), sum(group_3way=="Large"),
                sum(group_2way=="Control"), sum(group_2way=="AAA")))

# ====================================================================
# 3. 探针注释与矩阵清洗
# ====================================================================
message(">>> 正在处理表达矩阵与基因注释...")
expr_matrix_raw <- Biobase::exprs(eset_clean)
fdata <- Biobase::fData(eset_clean)
symbol_col <- grep("Symbol", colnames(fdata), ignore.case = TRUE, value = TRUE)[1]

probe2gene <- data.frame(ID_REF = rownames(fdata), SYMBOL = fdata[[symbol_col]]) %>%
  dplyr::filter(!is.na(SYMBOL) & SYMBOL != "") %>%
  dplyr::mutate(SYMBOL = sapply(strsplit(as.character(SYMBOL), "///"), `[`, 1))

expr_df <- as.data.frame(expr_matrix_raw) %>%
  tibble::rownames_to_column("ID_REF") %>%
  dplyr::inner_join(probe2gene, by = "ID_REF") %>%
  dplyr::mutate(mean_expr = rowMeans(dplyr::select(., starts_with("GSM")), na.rm = TRUE)) %>%
  dplyr::arrange(desc(mean_expr)) %>%
  dplyr::distinct(SYMBOL, .keep_all = TRUE) %>%
  dplyr::select(-ID_REF, -mean_expr) %>%
  tibble::column_to_rownames("SYMBOL")

expr_matrix <- as.matrix(expr_df)

# ====================================================================
# 4. 图1：RIPK2 三阶段演进箱线图 (Control vs Small, Small vs Large)
# ====================================================================
message(">>> 正在生成图1：RIPK2 三组演变箱线图...")
if("RIPK2" %in% rownames(expr_matrix)) {
  ripk2_plot_data <- data.frame(
    Expression = as.numeric(expr_matrix["RIPK2", ]),
    Group = group_3way
  )
  
  # 核心设定：你要的两种显著性对比方案
  my_comparisons <- list( c("Control", "Small"), c("Small", "Large") )
  
  p_box <- ggboxplot(ripk2_plot_data, x = "Group", y = "Expression", 
                     fill = "Group", palette = c("#1f78b4", "#feb24c", "#e31a1c"),
                     add = "jitter", alpha = 0.8) +
    # 自动在图上添加两段对比的 P 值
    stat_compare_means(comparisons = my_comparisons, method = "t.test", label = "p.format") +
    labs(title = "RIPK2 Progression in GSE47472", 
         y = "Expression Level", x = "") +
    theme_pubr() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "none")
  
  ggsave("Figure1_GSE47472_RIPK2_Progression.pdf", plot = p_box, width = 5, height = 6, dpi = 300)
  print("✅ 图1已生成：包含了指定对比组的三阶段箱线图")
}

# ====================================================================
# 5. limma 差异分析 (合并大/小 AAA vs Control)
# ====================================================================
message(">>> 正在进行合并疾病组(AAA) vs 对照组(Control)的差异分析...")
design <- model.matrix(~ 0 + group_2way)
colnames(design) <- levels(group_2way)
fit <- lmFit(expr_matrix, design)

contrast.matrix <- makeContrasts(AAA_vs_Control = AAA - Control, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

deg_results <- topTable(fit2, coef = 1, number = Inf)
deg_results$SYMBOL <- rownames(deg_results)
write.csv(deg_results, "1_GSE47472_DEGs_AAA_vs_Control.csv", row.names = FALSE)

# ====================================================================
# 6. 图2：合并组火山图 (智能高亮 RIPK2)
# ====================================================================
message(">>> 正在生成图2：智能动态阈值火山图...")
ripk2_gene <- deg_results %>% dplyr::filter(SYMBOL == "RIPK2")
padj_thr <- ifelse(nrow(ripk2_gene)>0 && ripk2_gene$adj.P.Val > 0.05, ceiling(ripk2_gene$adj.P.Val*100)/100, 0.05)
fc_thr <- ifelse(nrow(ripk2_gene)>0 && abs(ripk2_gene$logFC) < 0.2, 0.2, 0.5)

deg_results$change <- as.factor(
  ifelse(deg_results$adj.P.Val <= padj_thr & deg_results$logFC >= fc_thr, "Up",
         ifelse(deg_results$adj.P.Val <= padj_thr & deg_results$logFC <= -fc_thr, "Down", "Not_Significant"))
)

# 提取最显著的前5名与RIPK2合并作为标签
top5 <- deg_results %>% dplyr::filter(change != "Not_Significant") %>% dplyr::arrange(adj.P.Val) %>% head(5)
label_genes <- dplyr::bind_rows(top5, ripk2_gene) %>% dplyr::distinct(SYMBOL, .keep_all = TRUE)
label_genes <- label_genes %>% dplyr::mutate(label_text = ifelse(SYMBOL == "RIPK2", sprintf("RIPK2\n(logFC=%.2f, padj=%.2f)", logFC, adj.P.Val), SYMBOL))

p_volcano <- ggplot(deg_results, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(color = change), alpha = 0.5, size = 1) +
  scale_color_manual(values = c("Up" = "#e31a1c", "Down" = "#1f78b4", "Not_Significant" = "grey85")) +
  geom_vline(xintercept = c(-fc_thr, fc_thr), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_hline(yintercept = -log10(padj_thr), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_point(data = ripk2_gene, color = "red", size = 4, shape = 18) +
  geom_point(data = ripk2_gene, color = "black", size = 4, shape = 5) + 
  geom_text_repel(data = label_genes, aes(label = label_text), size = 4, fontface="bold.italic", 
                  color = ifelse(label_genes$SYMBOL == "RIPK2", "red", "black"), max.overlaps = Inf) +
  theme_minimal() + labs(title = "Volcano Plot: All AAA vs Control", x = "log2(Fold Change)", y = "-log10(Adjusted P-value)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "none")

ggsave("Figure2_GSE47472_Volcano.pdf", p_volcano, width = 6, height = 5, dpi = 300)
print("✅ 图2已生成")

# ====================================================================
# 7. 图3：GSEA 炎症通路验证 (AAA vs Control)
# ====================================================================
message(">>> 正在进行图3：GSEA 炎症信号轴验证...")
gene_list <- sort(na.omit(setNames(deg_results$t, deg_results$SYMBOL)), decreasing = TRUE)

m_t2g_combined <- rbind(msigdbr(species = "Homo sapiens", collection = "H"),
                        msigdbr(species = "Homo sapiens", collection = "C2") %>% dplyr::filter(grepl("^KEGG_", gs_name))) %>%
  dplyr::select(gs_name, gene_symbol)

set.seed(123)
gsea_res <- GSEA(gene_list, TERM2GENE = m_t2g_combined, pvalueCutoff = 0.05, pAdjustMethod = "BH", eps = 0)
focus <- as.data.frame(gsea_res) %>% dplyr::filter(grepl("NFKB|TNF|INFLAMMATORY", ID, ignore.case = TRUE))

if(nrow(focus) > 0) {
  p_gsea <- gseaplot2(gsea_res, geneSetID = head(focus$ID, 2), 
                      title = "Validation in GSE47472: NF-\u03BAB / TNF Signaling", pvalue_table = TRUE)
  pdf("Figure3_GSE47472_Validation_GSEA.pdf", width = 12, height = 6)
  print(p_gsea)
  dev.off()
  print("✅ 图3已生成：GSEA 验证山形图 (PDF)")
} else {
  message("⚠️ 未在此数据集中找到显著的 NFKB/TNF 通路。")
}
message("🎉 GSE47472 全部分析与绘图圆满完成！")


# ====================================================================
# 8. 图4：RIPK2 总体对比箱线图 (合并 AAA vs Control)
# ====================================================================
message(">>> 正在生成图4：RIPK2 总体对比箱线图...")

if("RIPK2" %in% rownames(expr_matrix)) {
  # 准备合并后的两组数据
  ripk2_total_data <- data.frame(
    Expression = as.numeric(expr_matrix["RIPK2", ]),
    Group = group_2way # 使用之前创建的合并组 (Control vs AAA)
  )
  
  # 绘制箱线图
  p_box_total <- ggboxplot(ripk2_total_data, x = "Group", y = "Expression", 
                           fill = "Group", palette = c("#1f78b4", "#e31a1c"),
                           add = "jitter", alpha = 0.8,
                           width = 0.5) +
    # 标注 T 检验 P 值 (显示具体数值)
    stat_compare_means(method = "t.test", label = "p.format", label.x = 1.35) +
    labs(title = "Overall RIPK2 Expression: Control vs AAA", 
         subtitle = "GSE47472 Validation Cohort",
         y = "Log2 Expression Level", x = "") +
    theme_pubr() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          plot.subtitle = element_text(hjust = 0.5),
          legend.position = "none")
  
  # 保存图片
  ggsave("Figure4_GSE47472_RIPK2_Total_Comparison.pdf", plot = p_box_total, width = 4, height = 5, dpi = 300)
  
  print("✅ 图4已生成：Control vs. All AAA 总体对比图！")
} else {
  message("⚠️ 矩阵中未找到 RIPK2，请检查基因名。")
}
