require(knitr)
require(ggplot2)
require(RColorBrewer)
require(reshape2)
require(formattable)
require(BayesPrism)
require(rms)
require(viridis)
require(htmlTable)
require(tidyverse)
require(stImage)
require(SpatialPCA)
require(BayesSpace)
require(patchwork)
require(reticulate)
require(tensorflow)
require(rstatix)
require(ggpubr)
require(ggdist)
require(keras)
require(Seurat)
require(spacexr)
require(biomaRt)
require(Matrix)
require(stringr)
require(Matrix)
require(scales)
require(gridExtra)
require(svglite)
require(rsvg)
require(UpSetR)

rootdir <- "./"
wrkdir <- paste0(rootdir, "/Fig3_S2")
dir.create(wrkdir, showWarnings = FALSE, recursive = TRUE)
setwd(wrkdir)
source(file.path(rootdir, "fun.R"))
metaData.raw <- fread(file="EoE.metaData.raw_241111.tsv")
counttable.raw <- fread(file="EoE.counttable.raw_241111.tsv")



########################Fig. S2A, B, C, D#######################################
ref_rds <- readRDS("Rochman_2022_major.rds")
ref_rds$group <- as.character(ref_rds$group)
ref_rds$group <- ifelse(ref_rds$group == "Normal", "control", 
                        ifelse(ref_rds$group == "Remiss", "iEoE", "aEoE"))
ref_rds$group <- factor(ref_rds$group, levels = c("control", "iEoE", "aEoE"))

p1 <- DimPlot(ref_rds, pt.size = 0.2, cols = c("#b8c0ff", "#f6bd60", "#cb997e", "#f5cac3", "#84a59d", "#f28482"), label = T, label.size = 3) + NoLegend() +
  theme_bw() +
  theme(legend.position="none",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.border=element_blank(),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(family = "Arial", size = 8, colour = "black", angle = 0),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black"),
        axis.text.x = element_text(family = "Arial", size=8, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title.x = element_text(family = "Arial", size = 8, colour = "black"),
        axis.title.y = element_text(family = "Arial", size = 8, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.1),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))
p2 <- DimPlot(ref_rds, group.by = "group", pt.size = 0.2, cols = c("#70e00060", "#00bbf960", "#ff4d6d60"), label = F, label.size = 3, shuffle = T) + ggtitle("") +
  scale_alpha(range = c(0.5, 0.5)) + 
  guides(alpha = "none") +
  theme_bw() +
  theme(legend.position=c(0.15, 0.8),
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.border=element_blank(),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(family = "Arial", size = 8, colour = "black", angle = 0),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black"),
        axis.text.x = element_text(family = "Arial", size=8, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title.x = element_text(family = "Arial", size = 8, colour = "black"),
        axis.title.y = element_text(family = "Arial", size = 8, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.1),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave("ref_celltype_dimplot.svg", p1, width = 4, height = 3.5, device = svglite)
rsvg::rsvg_pdf("ref_celltype_dimplot.svg", "ref_celltype_dimplot.pdf")
ggsave("ref_group_dimplot.svg", p2, width = 4, height = 3.5, device = svglite)
rsvg::rsvg_pdf("ref_group_dimplot.svg", "ref_group_dimplot.pdf")

epi_rds <- readRDS("Rochman_2022_epi.rds")
epi_rds$group <- as.character(epi_rds$group)
epi_rds$group <- ifelse(epi_rds$group == "Normal", "control", 
                        ifelse(epi_rds$group == "Remiss", "iEoE", "aEoE"))
epi_rds$group <- factor(epi_rds$group, levels = c("control", "iEoE", "aEoE"))

p3 <- DimPlot(epi_rds, pt.size = 0.2, cols = c("#ff595e", "#ffca3a", "#8ac926", "#1982c4", "#6a4c93"), label = T, label.size = 3) + NoLegend() +
  theme_bw() +
  theme(legend.position="none",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.border=element_blank(),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(family = "Arial", size = 8, colour = "black", angle = 0),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black"),
        axis.text.x = element_text(family = "Arial", size=8, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title.x = element_text(family = "Arial", size = 8, colour = "black"),
        axis.title.y = element_text(family = "Arial", size = 8, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.1),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))
p4 <- DimPlot(epi_rds, group.by = "group", pt.size = 0.2, cols = c("#70e00060", "#00bbf960", "#ff4d6d60"), label = F, label.size = 3, shuffle = T) + ggtitle("") +
  scale_alpha(range = c(0.5, 0.5)) +
  guides(alpha = "none") +
  theme_bw() +
  theme(legend.position=c(0.15, 0.9),
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.border=element_blank(),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(family = "Arial", size = 8, colour = "black", angle = 0),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black"),
        axis.text.x = element_text(family = "Arial", size=8, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title.x = element_text(family = "Arial", size = 8, colour = "black"),
        axis.title.y = element_text(family = "Arial", size = 8, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.1),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))
ggsave("epi_celltype_dimplot.svg", p3, width = 4, height = 3.5, device = svglite)
rsvg::rsvg_pdf("epi_celltype_dimplot.svg", "epi_celltype_dimplot.pdf")
ggsave("epi_group_dimplot.svg", p4, width = 4, height = 3.5, device = svglite)
rsvg::rsvg_pdf("epi_group_dimplot.svg", "epi_group_dimplot.pdf")


########################Fig. S2E################################################
### Prepare as reference

epi_meta <- epi_rds@meta.data %>%
  rownames_to_column("barcode") %>%
  dplyr::select(barcode, epi_subtype, Pseudotime)
new.meta <- ref_rds@meta.data %>% 
  rownames_to_column("barcode") %>%
  left_join(., epi_meta, by = "barcode") %>%
  column_to_rownames("barcode")
ref_rds@meta.data <- new.meta
ref_rds$celltype <- as.character(ref_rds$celltype)
ref_rds$epi_subtype <- as.character(ref_rds$epi_subtype)
ref_rds$final_celltype <- ifelse(is.na(ref_rds$epi_subtype), ref_rds$celltype, ref_rds$epi_subtype)
ref_rds$final_celltype <- factor(ref_rds$final_celltype, levels = c("Quiescent", "Proliferating", "Trans1", "Trans2", "Differentiated", "Lymphocyte", "Monocyte", "Mast", "Endothelial", "Fibroblast"))
ref_counts <- ref_rds@assays$RNA@counts

ref_celltype <- str_replace_all(ref_rds$final_celltype, " ", "_")
names(ref_celltype) <- ref_rds$final_celltype

sc.ref.dat <- t(as.matrix(ref_counts))
cell.state.labels <- ref_celltype
cell.type.labels <- ref_celltype
save(sc.ref.dat, cell.state.labels, cell.type.labels, file = paste0(wrkdir, "/ref_BayesPrism_20250411.Rdata"))

ref_final_anno <- ref_rds@meta.data[,c("group", "orig.ident", "final_celltype")] %>%
  rownames_to_column("barcode") %>%
  group_by(group, orig.ident, final_celltype) %>%
  dplyr::summarise(n = n()) %>%
  ungroup() %>%
  group_by(orig.ident) %>%
  mutate(total_cells = sum(n),
         proportion = n / total_cells) %>%
  ungroup() %>%
  dplyr::rename(GROUP = group, 
                celltype = final_celltype, 
                Sample = orig.ident) %>%
  dplyr::select(Sample, celltype, proportion, GROUP) %>%
  mutate(GROUP = if_else(GROUP == "Normal", "control",
                         if_else(GROUP == "Remiss", "iEoE", "aEoE")),
         source = "single cell")


sc.stat <- plot.scRNA.outlier(
  input=sc.ref.dat,
  cell.type.labels=cell.type.labels,
  species="hs", 
  return.raw=TRUE, 
  pdf.prefix="GSE201153.raw.sc.stat" 
)
sc.ref.dat.filtered <- cleanup.genes(input=sc.ref.dat,
                                     input.type="count.matrix",
                                     species="hs",
                                     gene.group=c("Rb","Mrp","other_Rb","chrM") ,
                                     exp.cells=5)


counttable.t <- t(counttable.raw)

bulk.prism <- new.prism(
  reference=sc.ref.dat.filtered,
  mixture=counttable.t,
  input.type="count.matrix",
  cell.type.labels = cell.type.labels,
  cell.state.labels = cell.state.labels,
  key=NULL,
  outlier.cut=0.01,
  outlier.fraction=0.1,
)
saveRDS(bulk.prism, "250411_bulk_prism_input.rds")
#run BayesPrism
bulk.prism.res <- run.prism(prism = bulk.prism, n.cores=70)
saveRDS(bulk.prism.res, "250411_bulk.prism.res.rds")
# extract posterior mean of cell type fraction theta
bulk.theta <- get.fraction (bp=bulk.prism.res,
                            which.theta="final",
                            state.or.type="type")
write.csv(bulk.theta, file = "250411_bulk_deconvolution_celltype_proportion_with_BayesPrism.csv")

bulk.theta.cv <- bulk.prism.res@posterior.theta_f@theta.cv

bulk.Z.celltypes <- list()
for(i in 1:ncol(bulk.theta)){
  celltype <- colnames(bulk.theta)[i]
  bulk.Z.celltypes[[celltype]] <- get.exp(bp=bulk.prism.res,
                                          state.or.type="type",
                                          cell.name=celltype)
  print(celltype)
  counttable.celltype <- round(t(bulk.Z.celltypes[[celltype]]))
  celltype_corr <- str_replace_all(celltype, "/", "-")
  write.csv(counttable.celltype, paste0("per_celltype_250127/", "bulk_", celltype_corr, "_counttable.csv"))
}


celltypes <- colnames(bulk.theta)

cp_df_long <- data.frame(bulk.theta, check.names = F) %>%
  rownames_to_column("Sample") %>%
  gather("celltype","proportion", -Sample) %>%
  mutate(celltype = factor(celltype, levels = c("Quiescent", "Proliferating", "Trans1", "Trans2", "Differentiated", "Lymphocyte", "Mast", "Endothelial", "Monocyte", "Fibroblast"))) %>%
  left_join(., metaData.raw[,c("ID", "GROUP")], by = c("Sample" = "ID")) %>%
  mutate(GROUP = factor(GROUP, levels = c("control", "iEoE", "aEoE")))


cp_df_long$source <- "bulk"
cp_df_all <- bind_rows(cp_df_long, ref_final_anno)
cp_df_all$celltype <- factor(cp_df_all$celltype, levels = c("Quiescent", "Proliferating", "Trans1", "Trans2", "Differentiated", "Lymphocyte", "Mast", "Endothelial", "Monocyte", "Fibroblast"))
cp_df_all$GROUP <- factor(cp_df_all$GROUP, levels = c("control", "iEoE", "aEoE"))
stat.test.all <- cp_df_all %>%
  group_by(celltype, GROUP) %>%
  pairwise_wilcox_test(
    proportion ~ source,
    p.adjust.method = "BH",
    ref.group = "single cell"
  ) %>%
  add_y_position(step.increase = 0.1) %>%
  add_xy_position(x = "source") %>%
  mutate(y.position = y.position * 1.02)

cp_all_plt <- ggboxplot(
  cp_df_all, x = "celltype", y = "proportion", color = "GROUP", linetype = "source", outlier.size = 0.1, size = 0.1) +
  scale_color_manual(values = c("#2b9348", "#f9c74f", "#f94144")) +
  ylim(0,0.8) +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.1))) +
  theme_bw() +
  theme(legend.position=c(0.9, 0.7),
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.border=element_blank(),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(family = "Arial", size = 8, colour = "black", angle = 0),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black"),
        axis.text.x = element_text(family = "Arial", angle = 30, hjust = 1, vjust = 1, size=8, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title.x = element_text(family = "Arial", size = 8, colour = "black"),
        axis.title.y = element_text(family = "Arial", size = 8, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.1),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave("cell_proportion_all_bulk_sc.svg", cp_all_plt, width = 7.5, height = 3, device = svglite)
rsvg::rsvg_pdf("cell_proportion_all_bulk_sc.svg", "cell_proportion_all_bulk_sc.pdf")


########################Fig. 3A#################################################
spacing <- 0.02
stat.test <- cp_df_long %>%
  group_by(celltype) %>%
  wilcox_test(proportion ~ GROUP, p.adjust.method = "BH")

stat.test.new <- stat.test %>%
  rowwise() %>%
  mutate(
    max_y = max(cp_df_long$proportion[
      cp_df_long$GROUP %in% c(group1, group2) &
        cp_df_long$celltype == celltype
    ], na.rm = TRUE),
    comparison_order = case_when(
      setequal(c(group1, group2), c("control", "iEoE")) ~ 0,
      setequal(c(group1, group2), c("iEoE", "aEoE")) ~ 1,
      setequal(c(group1, group2), c("control", "aEoE")) ~ 2,
      TRUE ~ 3
    ),
    y.position = max_y + comparison_order * max_y / 8
  ) %>%
  ungroup() %>%
  mutate(xmin = group1,
         xmax = group2,
         GROUP = group1,
         Comparison = paste0(group2, " vs ", group1),
         p.adj = formatC(p.adj, format = "e", digits = 1))

cp_raincloud_plt <- ggplot(cp_df_long, aes(x = GROUP, y = proportion, fill = GROUP, color = GROUP)) +
  ggrain::geom_rain(
    alpha = 0.5,
    shape = 16,
    size = 0.1,
    rainside = "l",
    rain_alpha = 0.3,
    dots_size = 0.2,
    violin_scale = "width", 
    violin_width = 0.9, 
    boxplot_width = 0.5,
    boxplot_alpha = 0.5,
    boxplot_outlier_shape = NA,
    boxplot_color = "black",
    boxplot_fill = "transparent",
    show.legend = FALSE
  ) +
  facet_wrap(~celltype, ncol = 5, scales = "free_x") +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.1))) +
  coord_flip() +
  scale_fill_manual(values = c("#2b9348", "#f9c74f", "#f94144")) +
  scale_color_manual(values = c("#2b9348", "#f9c74f", "#f94144")) +
  stat_pvalue_manual(
    data = stat.test.new,
    mapping = aes(xmin = xmin, xmax = xmax, x = group1),
    y.position = "y.position", 
    label = "p.adj",
    tip.length = 0.01,
    coord.flip = TRUE,
    hide.ns = TRUE,
    bracket.size = 0.1,
    size = 2
  ) +
  theme_bw3() +
  labs(
    title = "",
    x = NULL,
    y = "Proportion",
    fill = "Group"
  ) +
  theme(
    legend.position = "top",
    plot.margin = unit(c(0, 0.1, 0, 0.1), "cm"),
    legend.margin = margin(0, 0, 0, 0, "cm"),
    legend.title = element_blank(),
    legend.spacing.x = unit(0.01, 'cm'),
    legend.spacing.y = unit(0.01, 'cm'),
    legend.key.height= unit(0.2, 'cm'),
    legend.key.width= unit(0.2, 'cm'),
    plot.title = element_text(family = "Arial", hjust = 0.5, size = 8),
    axis.text.x = element_text(family = "Arial", angle = 90, size = 8, hjust = 0.5, vjust = 0.5, colour = "black"),
    axis.text.y = element_text(family = "Arial", angle = 0, size = 8, hjust = 0.5, colour = "black"),
    axis.title.y = element_text(family = "Arial", size = 8, colour = "black"),
    axis.title.x = element_text(family = "Arial", size = 8, colour = "black"),
    legend.text = element_text(family = "Arial", size = 8),
    panel.border = element_blank(),
    strip.background = element_blank(),
    panel.grid.major = element_line(colour = "grey90", size = 0.1),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.ticks.x = element_line(colour = "black", size = 0.1),
    axis.ticks.y = element_line(colour = "black", size = 0.1),
    axis.line = element_line(colour = "black", size = 0.1)
  )
ggsave("cell_proportion_raincloud.svg", cp_raincloud_plt, width = 5, height = 3, device = svglite)
rsvg::rsvg_pdf("cell_proportion_raincloud.svg", "cell_proportion_raincloud.pdf")


########################Fig. 3B#################################################
cp_meta_df_long <- cp_df_long %>%
  left_join(., metaData.raw[,c("ID", "BATCH", "ETHNICITY", "GENDER", "AGE", "ISEESCORE", "EREFS", "EOSHPF", "EoEHSS")], by = c("Sample" = "ID")) %>%
  mutate(logISEESCORE = log(ISEESCORE + 1),
         logEREFS = log(EREFS + 1),
         logEOSHPF = log(EOSHPF + 1),
         logEoEHSS = log(EoEHSS + 1),
         percentage = proportion * 100) # log_prop = log(proportion + min(cp_df_long$proportion

cts <- levels(cp_meta_df_long$celltype)

isee_lst <- list()

for(i in 1:length(cts)){
  ct <- cts[i]
  print(ct)
  sub_df <- cp_meta_df_long %>%
    dplyr::select(Sample, BATCH, ETHNICITY, GENDER, AGE, GROUP, logISEESCORE, celltype, percentage) %>%
    dplyr::filter(celltype == ct) %>%
    dplyr::filter(GROUP %in% c("iEoE", "aEoE")) %>%
    dplyr::filter(is.finite(logISEESCORE))
  
  lrmod <- glm(logISEESCORE ~ ETHNICITY + GENDER + rcs(AGE, 3) + percentage, data = sub_df)
  prop_res <- round(summary_glm(lrmod), 3)
  isee_lst[[ct]] <- c(N = nrow(sub_df), prop_res)
}
isee_cts_df <- bind_rows(isee_lst)
isee_cts_df$celltype <- cts
isee_cts_df$padj <- p.adjust(isee_cts_df$`p value`, method = "BH")

isee_cts_df <- isee_cts_df %>%
  arrange(desc(padj)) %>%
  mutate(
    celltype = factor(celltype, levels = celltype),
    significance = if_else(padj < 0.05, "sign.", "not sign."),
    neg_log10_padj = if_else(padj == 0, 
                             -log10(min(isee_cts_df$padj[isee_cts_df$padj > 0], na.rm = TRUE)) + 2,
                             -log10(padj)),
    direction = ifelse(Effect > 1, "OR > 1", "OR < 1"),
    line_type = ifelse(celltype == "Differentiated", "dashed", "solid")
  )

max_val <- max(isee_cts_df$Upper.0.95, na.rm = TRUE)
x_limits <- c(1/max_val, max_val + 5)

isee_frt_plt <- ggplot(isee_cts_df, aes(x = neg_log10_padj, y = reorder(celltype, neg_log10_padj))) +
  geom_segment(aes(x = 0, xend = neg_log10_padj, yend = reorder(celltype, neg_log10_padj), linetype = line_type), 
               color = "grey70", linewidth = 0.7) +
  geom_point(aes(color = significance, fill = significance, shape = direction), 
             size = 3) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey40", alpha = 0.7) +
  scale_linetype_manual(
    name = NULL,
    values = c("dashed" = "dashed", "solid" = "solid"),
    labels = c("dashed" = "padj = 0", "solid" = "padj > 0"),
    guide = "none"
  ) +
  geom_text(data = filter(isee_cts_df, celltype == "Differentiated"),
            aes(x = neg_log10_padj, y = reorder(celltype, neg_log10_padj),
                label = "Padj = 0"),
            hjust = 0.6, vjust = 1.6, size = 2.5, color = "grey40") +
  annotate("text", x = -log10(0.05), y = 0.5, 
           label = "padj = 0.05", vjust = 1.5, hjust = -0.1, 
           size = 2.5, color = "grey40") +
  scale_color_manual(values = c("not sign." = "black", "sign." = "#e63946")) +
  scale_fill_manual(values = c("not sign." = "black", "sign." = "#e63946")) +
  scale_shape_manual(values = c("OR > 1" = 24, "OR < 1" = 25)) +
  labs(x = expression("-log"[10]*"(Padj)"), 
       y = "Cell Type",
       title = "I-SEE score Association",
       color = "",
       fill = "",
       shape = "") +
  theme_minimal(base_size = 8) +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    legend.box = "horizontal",
    legend.spacing.x = unit(0.2, "cm"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.x = element_blank(),
    plot.title = element_text(family = "Arial", color = "black", hjust = 0.5, 
                              face = "plain", size = 8),
    axis.title = element_text(family = "Arial", color = "black", 
                              face = "plain", size = 8),
    plot.margin = margin(0.05, 0.6, 0.05, 0.05, "cm")
  )

ggsave("ISEESCORE_cell_proportion_lollipop.svg", isee_frt_plt, height = 3, width = 3, device = svglite)
rsvg::rsvg_pdf("ISEESCORE_cell_proportion_lollipop.svg", "ISEESCORE_cell_proportion_lollipop.pdf")
