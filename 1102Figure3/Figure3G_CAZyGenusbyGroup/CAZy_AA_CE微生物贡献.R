# ============================================================
# CAZy 一级分类 AA / CE / GT 的微生物属贡献分析
# 每个 CAZy 类别绘制 WM / NM / BM 三组 100% 堆叠柱状图
# 版本说明：
# 1) 三组顺序保持 WM -> NM -> BM
# 2) 将微生物属的堆叠顺序颠倒（相对于原始版本）
# 3) 额外输出一套去掉 Others 和 Unassigned 的 clean 图
# 4) 新增 full + clean 的 2x3 总拼图（AA、CE、GT）
# 5) 恢复最初计算法：组内全部样本各属 TPM 求和 / 该组样本数 -> Mean_TPM
#    然后各属 Mean_TPM / 该类别所有属 Mean_TPM 总和 -> 相对贡献
#    不做样本内百分比归一化；因此样本以类别 TPM 加权参与组成比例
# 6) 保留最初 ORF 分类表的记录连接方式（此版不做去重或冲突处理）
#    注意：分类表若有同一 ORF 的多条记录，丰度可能被重复计算。
# 7) 图例 Top 10 属按组平均 TPM 总和降序；Others/Unassigned 置底。
# ============================================================

library(tidyverse)
library(data.table)
library(ggplot2)
library(scales)
library(RColorBrewer)
library(patchwork)

# -------------------- 参数 --------------------
target_cazy <- c("AA", "CE", "GT")
desired_order <- c("WM", "NM", "BM")
top_n <- 10
out_dir <- "CAZy_AA_CE_GT_原始TPM计算_全部及精简"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 读取 metadata
# ============================================================
group_info <- read.delim("metadata.txt", header = TRUE,
                         stringsAsFactors = FALSE, check.names = FALSE) %>%
  transmute(
    Samples = trimws(as.character(Samples)),
    Group = trimws(as.character(Group))
  ) %>%
  filter(Group %in% desired_order)

if (anyDuplicated(group_info$Samples)) {
  stop("metadata.txt 中 Samples 有重复记录，请先检查样本分组")
}
if (nrow(group_info) == 0) {
  stop("metadata.txt 未找到 WM、NM 或 BM 样本")
}
group_info$Group <- factor(group_info$Group, levels = desired_order)

# ============================================================
# 2. ORF -> CAZy (AA/CE/GT)
# ============================================================
orf_cazy <- fread("all_gene.list", header = TRUE, sep = "\t",
                  fill = TRUE, na.strings = "")
setnames(orf_cazy, 1L, "ORF")
if (!("CAZy" %in% names(orf_cazy))) {
  stop("all_gene.list 缺少 CAZy 列")
}

orf_cazy_long <- orf_cazy %>%
  as_tibble() %>%
  select(ORF, CAZy) %>%
  filter(!is.na(CAZy), CAZy != "", CAZy != "-") %>%
  mutate(ORF = trimws(as.character(ORF)),
         CAZy = as.character(CAZy)) %>%
  separate_rows(CAZy, sep = ",") %>%
  mutate(CAZy = trimws(CAZy)) %>%
  filter(grepl("^(AA|CE|GT)[0-9]+", CAZy)) %>%
  mutate(CAZy = sub("[0-9]+.*$", "", CAZy)) %>%
  filter(CAZy %in% target_cazy) %>%
  distinct(ORF, CAZy)

cat("AA/CE/GT 的 ORF-CAZy 映射条数：", nrow(orf_cazy_long), "\n")
print(table(orf_cazy_long$CAZy))
if (nrow(orf_cazy_long) == 0) {
  stop("all_gene.list 中未找到 AA、CE 或 GT 编号的注释")
}
rm(orf_cazy)
gc()

# ============================================================
# 3. ORF -> taxonomy（完全沿用最初脚本的“保留所有注释记录”做法）
#    不使用 distinct(ORF, .keep_all = TRUE)
#    不对同一 ORF 的重复分类记录进行去重
# ============================================================
orf_tax <- fread("all_nucleotide.tax", header = TRUE,
                 sep = "\t", fill = TRUE, na.strings = "")
setnames(orf_tax, "Name", "ORF")

orf_tax_clean <- orf_tax %>%
  as_tibble() %>%
  filter(!is.na(taxid), taxid != "", taxid != "Unassigned", taxid != "-") %>%
  filter(!Genus %in% c("Homo", "Chordata", "Babesia", "Mus", "Rattus")) %>%
  select(ORF, taxid, Genus, Phylum, Class, Order, Family)

# 与最初脚本一致：仅按 ORF 关联，无去重。
# 一条 ORF 如对应多条 taxonomy 记录，均会参与原始汇总计算。
orf_map <- orf_cazy_long %>%
  inner_join(orf_tax_clean, by = "ORF") %>%
  select(ORF, CAZy, Genus)

cat("保留全部分类注释记录后的 ORF-CAZy-Genus 映射行数：", nrow(orf_map), "\n")
if (nrow(orf_map) == 0) {
  stop("CAZy ORF 与有效分类注释没有交集，请核对 ORF ID")
}
rm(orf_tax, orf_tax_clean, orf_cazy_long)
gc()

# ============================================================
# 4. 读取 TPM
# ============================================================
ORF_ab <- fread("all_gene.TPM", check.names = FALSE)
if (!("Name" %in% names(ORF_ab))) {
  stop("all_gene.TPM 缺少 Name 列")
}

sample_cols <- intersect(group_info$Samples, setdiff(names(ORF_ab), "Name"))
if (length(sample_cols) == 0) {
  stop("all_gene.TPM 样本列与 metadata.txt 的 Samples 无交集")
}

group_info <- group_info %>% filter(Samples %in% sample_cols)
n_group <- group_info %>% count(Group, name = "n_total", .drop = FALSE)
cat("实际纳入的各组样本数：\n")
print(n_group)

cols_to_keep <- c("Name", sample_cols)
ORF_ab <- ORF_ab[Name %in% orf_map$ORF, ..cols_to_keep]
if (nrow(ORF_ab) == 0) {
  stop("TPM 中没有匹配 AA/CE/GT 的有效 ORF")
}

ORF_ab_long <- melt(
  ORF_ab,
  id.vars = "Name",
  measure.vars = sample_cols,
  variable.name = "Samples",
  value.name = "TPM",
  variable.factor = FALSE
)
setnames(ORF_ab_long, "Name", "ORF")
ORF_ab_long[, TPM := suppressWarnings(as.numeric(TPM))]
ORF_ab_long <- ORF_ab_long[!is.na(TPM) & is.finite(TPM) & TPM > 0]
rm(ORF_ab)
gc()

# ============================================================
# 5. 合并
# ============================================================
df <- ORF_ab_long %>%
  as_tibble() %>%
  mutate(ORF = trimws(as.character(ORF)),
         Samples = as.character(Samples)) %>%
  inner_join(orf_map, by = "ORF") %>%
  inner_join(group_info, by = "Samples") %>%
  filter(CAZy %in% target_cazy)

cat("最终合并行数：", nrow(df), "\n")
if (nrow(df) == 0) {
  stop("没有可用于 AA/CE/GT 属贡献分析的数据，请核对样本和 ORF ID")
}
rm(ORF_ab_long, orf_map)
gc()

# ============================================================
# 6. 每个【样本 × CAZy × 属】的 TPM 汇总（不做样本内百分比归一化）
# ============================================================
sample_contrib <- df %>%
  mutate(
    Genus = case_when(
      is.na(Genus) | trimws(as.character(Genus)) %in%
        c("", "-", "Unassigned", "Unclassified") ~ "Unassigned",
      TRUE ~ as.character(Genus)
    )
  ) %>%
  group_by(CAZy, Samples, Group, Genus) %>%
  summarise(TPM = sum(TPM, na.rm = TRUE), .groups = "drop")

fwrite(as.data.table(sample_contrib),
       file.path(out_dir, "CAZy_AA_CE_GT_sample_TPM_full.tsv"),
       sep = "\t", quote = FALSE)

# ============================================================
# 7. 【原始计算方式】同组所有样本 TPM 先求和 -> 除以样本数
#   -> 按该组该功能类别的总 Mean_TPM 归一化为 100%
#   若组内某样本未检出对应属，相当于其 TPM = 0，仍计入组样本数。
# ============================================================
detection <- sample_contrib %>%
  distinct(CAZy, Samples, Group) %>%
  count(CAZy, Group, name = "n_detected") %>%
  right_join(
    tidyr::expand_grid(CAZy = target_cazy,
                       Group = factor(desired_order, levels = desired_order)),
    by = c("CAZy", "Group")
  ) %>%
  mutate(n_detected = replace_na(n_detected, 0L)) %>%
  left_join(n_group, by = "Group") %>%
  arrange(match(CAZy, target_cazy), Group)

fwrite(as.data.table(detection),
       file.path(out_dir, "CAZy_AA_CE_GT_detection_summary.tsv"),
       sep = "\t", quote = FALSE)

group_contrib <- sample_contrib %>%
  group_by(CAZy, Group, Genus) %>%
  summarise(
    Total_TPM = sum(TPM, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(n_group, by = "Group") %>%
  mutate(Mean_TPM = Total_TPM / n_total) %>%
  group_by(CAZy, Group) %>%
  mutate(
    # 和最初的 Group × CAZy 属贡献算法完全相同
    Mean_Prop = if (sum(Mean_TPM, na.rm = TRUE) > 0) {
      Mean_TPM / sum(Mean_TPM, na.rm = TRUE)
    } else {
      rep(0, dplyr::n())
    }
  ) %>%
  ungroup() %>%
  arrange(match(CAZy, target_cazy), Group, desc(Mean_TPM))

fwrite(as.data.table(group_contrib),
       file.path(out_dir, "CAZy_AA_CE_GT_group_TPM_and_contribution.tsv"),
       sep = "\t", quote = FALSE)

cat("\n三组各类总 Mean_TPM：\n")
print(group_contrib %>%
        group_by(CAZy, Group) %>%
        summarise(Total_Mean_TPM = sum(Mean_TPM), .groups = "drop"))

# ============================================================
# 8. 用 AA / CE / GT 的总 TPM 统一筛选 Top 10 属；其余并入 Others
#    由于本次只绘制 AA/CE/GT，Top 10 仅从这三类中筛选。
# ============================================================
top10_genera <- group_contrib %>%
  filter(!Genus %in% c("Unassigned", "Others")) %>%
  group_by(Genus) %>%
  summarise(Score = sum(Total_TPM), .groups = "drop") %>%
  arrange(desc(Score), Genus) %>%
  slice_head(n = top_n) %>%
  pull(Genus)

cat("AA、CE、GT 统一的 Top 10 属：\n")
print(top10_genera)

plot_dat_full <- group_contrib %>%
  mutate(Genus_plot = case_when(
    Genus == "Unassigned" ~ "Unassigned",
    Genus %in% top10_genera ~ Genus,
    TRUE ~ "Others"
  )) %>%
  group_by(CAZy, Group, Genus_plot) %>%
  summarise(Mean_Prop = sum(Mean_Prop),
            Mean_TPM = sum(Mean_TPM), .groups = "drop")

# 堆叠顺序颠倒：把原先 levels 完全 reverse
# 原先大致为 Corynebacterium, 其他top10, Others, Unassigned
# 现在颠倒为 Unassigned, Others, 其他top10逆序, Corynebacterium
old_genus_levels <- unique(c(
  intersect("Corynebacterium", top10_genera),
  setdiff(top10_genera, "Corynebacterium"),
  "Others", "Unassigned"
))
genus_levels_full <- rev(old_genus_levels)

plot_dat_full <- tidyr::expand_grid(
  CAZy = target_cazy,
  Group = factor(desired_order, levels = desired_order),
  Genus_plot = genus_levels_full
) %>%
  left_join(plot_dat_full, by = c("CAZy", "Group", "Genus_plot")) %>%
  mutate(
    Mean_Prop = replace_na(Mean_Prop, 0),
    Mean_TPM = replace_na(Mean_TPM, 0)
  ) %>%
  group_by(CAZy, Group) %>%
  mutate(Prop = if (sum(Mean_Prop) > 0) Mean_Prop / sum(Mean_Prop) else 0) %>%
  ungroup() %>%
  mutate(
    CAZy = factor(CAZy, levels = target_cazy),
    Group = factor(Group, levels = desired_order),
    Genus_plot = factor(Genus_plot, levels = genus_levels_full)
  )

fwrite(as.data.table(plot_dat_full),
       file.path(out_dir, "CAZy_AA_CE_GT_plot_100pct_full.tsv"),
       sep = "\t", quote = FALSE)

# clean 版：去掉 Others 和 Unassigned，再重新归一化
plot_dat_clean <- plot_dat_full %>%
  filter(!Genus_plot %in% c("Others", "Unassigned")) %>%
  group_by(CAZy, Group) %>%
  mutate(Prop = if (sum(Prop) > 0) Prop / sum(Prop) else 0) %>%
  ungroup()

genus_levels_clean <- genus_levels_full[!genus_levels_full %in% c("Others", "Unassigned")]
plot_dat_clean$Genus_plot <- factor(as.character(plot_dat_clean$Genus_plot), levels = genus_levels_clean)

fwrite(as.data.table(plot_dat_clean),
       file.path(out_dir, "CAZy_AA_CE_GT_plot_100pct_clean.tsv"),
       sep = "\t", quote = FALSE)

# ============================================================
# 9. 配色
# ============================================================
base_colors <- c(
  "Corynebacterium" = "#3188ba",
  "Pseudomonas_E"  = "#fbae61",
  "Bacteroides"    = "#f46d43",
  "Atopostipes"    = "#3D9F3C",
  "Mammaliicoccus" = "#9d0e43",
  "Burkholderia"   = "#d53e4f",
  "Dietzia"        = "#abd7a2",
  "Enterococcus"   = "#A1CDEC",
  "Alloiococcus"   = "#f1c8a8",
  "Nitriliruptor"  = "#e9792e",
  "Streptococcus"  = "#f5f8be",
  "Shewanella"     = "#c7b3d6",
  "Staphylococcus" = "#fddbc7",
  "Neisseria"      = "#c5d9e8",
  "Nostoc"         = "#b8e186",
  "Arthrobacter"   = "#f4a582",
  "Enterobacter"   = "#92c5de",
  "Providencia"    = "#d6604d",
  "Acinetobacter"  = "#4393c3",
  "Trueperella"    = "#66c2a5",
  "Pseudomonas"    = "#abdda4",
  "Others"         = "#bdbdbd",
  "Unassigned"     = "#636363"
)

make_colors <- function(lv, palette = base_colors) {
  out <- setNames(rep(NA_character_, length(lv)), lv)
  common <- intersect(lv, names(palette))
  out[common] <- palette[common]
  missing <- setdiff(lv, common)
  if (length(missing) > 0) {
    out[missing] <- colorRampPalette(brewer.pal(12, "Set3"))(length(missing))
  }
  stopifnot(!anyNA(out))
  out
}
my_colors_full  <- make_colors(genus_levels_full)
my_colors_clean <- make_colors(genus_levels_clean)

# ============================================================
# 9.1 图例按丰度从高到低排列：只改变图例，不改变柱内堆叠顺序
# 计算口径：AA、CE、GT × WM、NM、BM 中各属组均值 TPM 的总和。
# 只对已筛选出的 Top 10 属排序；Others 固定倒数第二，
# Unassigned 固定最后。full/clean/2x3 拼接图保持统一顺序。
# ============================================================
legend_ranking <- group_contrib %>%
  filter(Genus %in% top10_genera) %>%
  group_by(Genus) %>%
  summarise(Total_Mean_TPM = sum(Mean_TPM, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(desc(Total_Mean_TPM), Genus)

legend_top10 <- legend_ranking$Genus
legend_order_full <- c(legend_top10, "Others", "Unassigned")
legend_order_clean <- legend_top10

stopifnot(setequal(legend_order_full, genus_levels_full))
stopifnot(setequal(legend_order_clean, genus_levels_clean))

cat("\n图例顺序（从上到下）：\n")
print(legend_order_full)
fwrite(as.data.table(legend_ranking),
       file.path(out_dir, "CAZy_Top10_legend_abundance_order.tsv"),
       sep = "\t", quote = FALSE)

# ============================================================
# 10. 绘图函数
# ============================================================
plot_one_set <- function(dat, color_map, legend_order,
                         suffix = c("full", "clean"),
                         include_caption = TRUE) {
  suffix <- match.arg(suffix)
  plot_list <- list()

  for (cat_name in target_cazy) {
    d <- dat %>% filter(CAZy == cat_name)
    det <- detection %>% filter(CAZy == cat_name)
    n_label <- paste0(as.character(det$Group), ": ",
                      det$n_detected, "/", det$n_total, collapse = "    ")

    p <- ggplot(d, aes(x = Group, y = Prop, fill = Genus_plot)) +
      geom_col(
        width = 0.65,
        # 原脚本使用 reverse=TRUE；这里反转 factor 顺序并保持 reverse=TRUE，
        # 才会真正使柱内微生物的上下顺序与最初版本相反。
        position = position_stack(reverse = TRUE),
        color = "white", linewidth = 0.2
      ) +
      # breaks 只控制图例的从上到下顺序，不改变 geom_col 堆叠方向
      scale_fill_manual(values = color_map,
                        breaks = legend_order,
                        drop = FALSE) +
      scale_y_continuous(
        breaks = seq(0, 1, by = 0.2),
        labels = percent_format(accuracy = 1),
        limits = c(0, 1),
        expand = expansion(mult = c(0, 0))
      ) +
      labs(
        title = cat_name,
        subtitle = if (suffix == "full") "Contribution based on group-mean TPM" else
          "Group-mean TPM contribution (Top 10 renormalized)",
        caption = if (include_caption) paste0("Detected/total samples   ", n_label) else NULL,
        x = NULL,
        y = "Relative contribution (%)",
        fill = "Genus"
      ) +
      theme_classic(base_size = 12) +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        plot.caption = element_text(size = 8, hjust = 0),
        axis.text = element_text(size = 11, color = "black"),
        axis.title.y = element_text(size = 11),
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 9),
        legend.position = "right"
      )

    plot_list[[cat_name]] <- p
    print(p)

    prefix <- paste0("CAZy_", cat_name, "_Genus_100pct_", suffix)
    ggsave(file.path(out_dir, paste0(prefix, ".pdf")),
           plot = p, width = 7.5, height = 5.5)
    ggsave(file.path(out_dir, paste0(prefix, ".png")),
           plot = p, width = 7.5, height = 5.5, dpi = 300)
    fwrite(as.data.table(d),
           file.path(out_dir, paste0(prefix, "_data.tsv")),
           sep = "\t", quote = FALSE)
  }

  p_combined <- wrap_plots(plot_list[target_cazy], nrow = 1, guides = "collect") &
    theme(legend.position = "right")

  comb_name <- paste0("CAZy_AA_CE_GT_combined_", suffix)
  ggsave(file.path(out_dir, paste0(comb_name, ".pdf")),
         plot = p_combined, width = 17, height = 5.8)
  ggsave(file.path(out_dir, paste0(comb_name, ".png")),
         plot = p_combined, width = 17, height = 5.8, dpi = 300)

  invisible(plot_list)
}

# ============================================================
# 11. 两套图分别保存，同时取回 ggplot 对象用于拼接
# ============================================================
plots_full <- plot_one_set(plot_dat_full, my_colors_full,
                           legend_order_full, suffix = "full")
plots_clean <- plot_one_set(plot_dat_clean, my_colors_clean,
                            legend_order_clean, suffix = "clean")

# ============================================================
# 12. 新增总拼图：2行 × 3列
#    第一行：AA / CE / GT，完整属贡献（含 Others、Unassigned）
#    第二行：AA / CE / GT，仅 Top 10 属（重新归一化至100%）
#    三组仍是 WM / NM / BM；所有柱的微生物堆叠顺序已颠倒。
# ============================================================
full_panels <- lapply(target_cazy, function(cat_name) {
  plots_full[[cat_name]] +
    labs(subtitle = "Full: Top 10 + Others + Unassigned", caption = NULL) +
    theme(plot.subtitle = element_text(size = 9, hjust = 0.5))
})

clean_panels <- lapply(target_cazy, function(cat_name) {
  plots_clean[[cat_name]] +
    labs(subtitle = "Clean: Top 10 only (renormalized)", caption = NULL) +
    # 统一使用上排 full 版本图例，防止拼接后产生两个不同图例
    guides(fill = "none") +
    theme(plot.subtitle = element_text(size = 9, hjust = 0.5))
})

# 按照 [AA full, CE full, GT full, AA clean, CE clean, GT clean] 拼接
p_all_2x3 <- wrap_plots(
  c(full_panels, clean_panels),
  ncol = 3, nrow = 2, guides = "collect"
) +
  plot_annotation(
    title = "CAZy genus contributions across musk quality groups",
    subtitle = "AA / CE / GT | WM, NM, BM | Group-mean TPM contribution",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5)
    )
  )

print(p_all_2x3)

ggsave(file.path(out_dir, "CAZy_AA_CE_GT_full_clean_2x3.pdf"),
       plot = p_all_2x3, width = 17.5, height = 10.5)
ggsave(file.path(out_dir, "CAZy_AA_CE_GT_full_clean_2x3.png"),
       plot = p_all_2x3, width = 17.5, height = 10.5, dpi = 300)

cat("\n完成：\n")
cat("1) WM/NM/BM 顺序保持不变；\n")
cat("2) 微生物属堆叠上下顺序已颠倒；\n")
cat("3) 已输出 AA/CE/GT 单图及两套各自的横向拼接图；\n")
cat("4) 新增 full + clean 的 2x3 总拼图（PDF 和 PNG）。\n")
cat("5) 图例 Top 10 属按总组均值 TPM 降序，Others 和 Unassigned 置底。\n")
cat("6) 计算恢复为：各组属 TPM 总和 / 组样本数，然后按类别内的总均值计算相对比例。\n")
cat("7) 未处理重复 ORF 分类记录；原始方式可能重复计数，请在论文定稿前核查。\n")
cat("输出目录：", out_dir, "\n")
