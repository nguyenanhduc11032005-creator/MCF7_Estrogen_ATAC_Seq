
suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(dplyr); library(pheatmap); library(tibble)
})

# TỐI ƯU 1: Đảm bảo thư mục lưu trữ tồn tại trước khi vẽ biểu đồ
dir.create("/home/sinhhoc44/atac_data/results/consensus", recursive = TRUE, showWarnings = FALSE)

# 1. ĐỌC DỮ LIỆU & THIẾT LẬP DESeq2
counts <- read.table("/home/sinhhoc44/atac_data/results/consensus/count_matrix_peaks_only.txt", header=TRUE, row.names=1, sep="\t", check.names=FALSE)

# TỐI ƯU 2: Tự động nhận diện nhóm thay vì gán cứng (Hardcode)
sample_names <- colnames(counts)
# Tự động gán "CTRL" nếu tên cột chứa chữ "CTRL", ngược lại là "E2"
conditions <- ifelse(grepl("CTRL", sample_names, ignore.case=TRUE), "CTRL", "E2")

col_data <- data.frame(
  sample = sample_names,
  condition = factor(conditions, levels=c("CTRL","E2")),
  row.names = sample_names
)

# Lọc các peak có tổng số read qua các mẫu >= 10
counts_filtered <- counts[rowSums(counts) >= 10, ]
dds <- DESeqDataSetFromMatrix(countData=counts_filtered, colData=col_data, design= ~condition)
dds <- DESeq(dds)

# 2. CHUẨN HÓA VÀ VẼ PCA PLOT
vsd <- vst(dds, blind=FALSE)
p_pca <- plotPCA(vsd, intgroup="condition") +
  theme_bw() +
  labs(title="PCA of ATAC-seq Data: E2 vs Control") +
  theme(plot.title = element_text(hjust = 0.5, face="bold"))

ggsave(file.path("/home/sinhhoc44/atac_data/results/consensus", "PCA_plot_E2_vs_CTRL.pdf"), p_pca, width=6, height=5)

# 3. LẤY KẾT QUẢ DIFFERENTIAL ACCESSIBILITY
res <- results(dds, contrast=c("condition","E2","CTRL"), alpha=0.05)
res_shrunk <- lfcShrink(dds, contrast=c("condition","E2","CTRL"), type="ashr")

sig <- as.data.frame(res_shrunk) |>
  rownames_to_column("peak_id") |>
  filter(!is.na(padj))

write.table(sig, file.path("/home/sinhhoc44/atac_data/results/consensus", "DA_results_E2_vs_CTRL.txt"), sep="\t", quote=FALSE, row.names=FALSE)

# 4. VẼ VOLCANO PLOT
volcano_df <- sig |> mutate(
  significance = case_when(
    padj < 0.05 & log2FoldChange > 0 ~ "More open in E2",
    padj < 0.05 & log2FoldChange < 0 ~ "More open in CTRL",
    TRUE ~ "Not significant"
  )
)

p_volcano <- ggplot(volcano_df, aes(x=log2FoldChange, y=-log10(padj), color=significance)) +
  geom_point(size=1.2, alpha=0.7) +
  scale_color_manual(values=c("More open in E2"="#E41A1C", "More open in CTRL"="#377EB8", "Not significant"="grey70")) +
  theme_bw() +
  labs(title="ATAC-seq DA: Estrogen (E2) vs Control") +
  theme(plot.title = element_text(hjust = 0.5, face="bold"))

ggsave(file.path("/home/sinhhoc44/atac_data/results/consensus", "volcano_E2_vs_CTRL.pdf"), p_volcano, width=7, height=6)

# 5. VẼ HEATMAP (Top 50 peaks thay đổi mạnh nhất)
top_peaks <- sig |> arrange(padj) |> head(50) |> pull(peak_id)

if(length(top_peaks) > 0) {
  mat <- assay(vsd)[top_peaks, ]

  anno_col <- data.frame(Condition = colData(dds)$condition)
  rownames(anno_col) <- colnames(dds)
  anno_colors <- list(Condition = c(CTRL = "#377EB8", E2 = "#E41A1C"))

  pdf(file.path("/home/sinhhoc44/atac_data/results/consensus", "heatmap_top50_E2_vs_CTRL.pdf"), width=6, height=7)
  pheatmap(mat,
           annotation_col = anno_col,
           annotation_colors = anno_colors,
           scale = "row",         
           show_rownames = FALSE, 
           treeheight_row = 0,    
           main = "Heatmap of Top 50 DA Peaks")
  dev.off()
}

cat("\n✅ DESeq2 hoàn tất. Các biểu đồ PCA, Volcano và Heatmap đã được lưu.\n")
