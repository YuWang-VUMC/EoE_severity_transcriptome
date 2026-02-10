require(DESeq2)
require(ComplexHeatmap)
require(circlize)
require(reshape2)
require(viridis)
require(RColorBrewer)
require(ReactomePA)
require(DOSE)
require(clusterProfiler)
require(org.Hs.eg.db)
require(fgsea)
require(data.table)
require(tidyverse)
require(readxl)
require(matrixStats)
require(lme4)
require(ggrepel)
require(biomaRt)
require(ggpubr)
require(rstatix)
require(patchwork)
require(pvclust)
require(annotate)
require(genefilter)
require(Biobase)
require(IHW)
require(ggvenn)
require(Cairo)

rootdir <- "./"
wrkdir <- paste0(rootdir, "/Fig1")
setwd(wrkdir)

source(file.path(rootdir, "fun.R"))

OrgDB = "org.Hs.eg.db"
saved_seeds <- readRDS("random_seeds.rds")
set.seed(saved_seeds)

#Read in inputs
metaData.raw <- fread(file="Girish_Saliva.metaData.raw_241111.tsv")
counttable.raw <- fread(file="Girish_Saliva.counttable.raw_241111.tsv")

load("msigdb.v2025.1.all.RData") #hallmark categories: Hallmark, C2, C3, C5, C6, C7, C8
msigdb_cat.df <- fread("msigdb_v2025.1.Hs_genesets_categories.tsv")
picked.df <- fread(file.path(rootdir, "EoE_Gene_Pathway_Map.tsv"))

#check sample similarity
read_cutoff <- 2
sample_count_cutoff <- 10

ddsHTseq.raw <- DESeqDataSetFromMatrix( countData = counttable.raw,
                                        colData = metaData.raw,
                                        design = ~ 1)
colData(ddsHTseq.raw)
ddsHTseq.raw <- ddsHTseq.raw[rowSums(DESeq2::counts(ddsHTseq.raw) > read_cutoff) > sample_count_cutoff, ]

dds.raw <- estimateSizeFactors(ddsHTseq.raw)
dds.raw <- DESeq(ddsHTseq.raw, parallel = F)
vsd.raw <- varianceStabilizingTransformation(dds.raw, blind=F)

pcaData1 <- plotPCA(vsd.raw, intgroup=c("BATCH", "ETHNICITY", "GENDER", "GROUP"), returnData=TRUE)


#######################Fig. S1A#################################################
grp_pca_plt <- ggplot(pcaData1, aes(PC1, PC2, color=GROUP)) +
  geom_point(size=1, alpha = 0.8, position=position_jitter(h=0.1,w=0.1)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed() +
  scale_color_manual(
    values = c(
      "control" = "#2b9348", "iEoE" = "#f9c74f", "aEoE" = "#f94144"
    )
  ) +
  guides(
    color = guide_legend(override.aes = list(size = 1)),
    fill  = guide_legend(override.aes = list(size = 1))
  ) +
  custom_theme()

ggsave(paste("EoE", "PCA", "GROUP", tstamp, "pdf", sep = "."), grp_pca_plt, width = 3.5, height = 3, device = cairo_pdf)


#######################Fig. 1B##################################################
lfcThreshold = 0.5
venn.all.lst <- list()
#gut of analysis
ddsHTseq.com <- ddsHTseq.raw
design(ddsHTseq.com) <- ~ BATCH + ETHNICITY + GENDER + AGE + EoEGROUP
# Calculate size factor
ddsHTseq.com <- estimateSizeFactors(ddsHTseq.com)

# Run the DEG analysis
dds.com <- DESeq(ddsHTseq.com, parallel = F, betaPrior=FALSE)
#rld.com <- rlogTransformation(dds.com, blind=F)
vsd.com <- varianceStabilizingTransformation(dds.com, blind=F)

resultsNames(dds.com)

#EoE vs CONTROL
Res.com.EoE_vs_cont.all <- results(dds.com, name="EoEGROUP_EoE_vs_control", lfcThreshold = lfcThreshold)
Res.com.EoE_vs_cont <- ResFiltered(Res.com.EoE_vs_cont.all, padj_cutoff = 0.05)
Res.com.EoE_vs_cont_df <- as.data.frame(Res.com.EoE_vs_cont) %>%
  rownames_to_column("GENE")

venn.all.lst[["EoE_vs_control"]] <- rownames(Res.com.EoE_vs_cont)

Res.com.EoE_vs_cont.rnk <- data.frame(Res.com.EoE_vs_cont.all)[,"stat", drop = F]
Res.com.EoE_vs_cont.rnk <- Res.com.EoE_vs_cont.rnk[order(-Res.com.EoE_vs_cont.rnk$stat),,drop = F]
Res.com.EoE_vs_cont.rnk <- as.data.frame(Res.com.EoE_vs_cont.rnk)

Res.com.EoE_vs_cont.all_df <- data.frame(Res.com.EoE_vs_cont.all) %>%
  rownames_to_column("GENE") %>%
  arrange(padj)


#gsea
com.EoE_vs_cont_gsea <- runfgsea(Res.com.EoE_vs_cont.rnk, hc235678)
com.EoE_vs_cont_gsea.df <- com.EoE_vs_cont_gsea %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, everything()) %>%
  mutate(category = factor(category, levels = c("Hallmark", "C2", "C3", "C5", "C6", "C7", "C8"))) %>%
  arrange(category, padj, abs(NES))

com.EoE_vs_cont_gsea.all <- runfgsea(Res.com.EoE_vs_cont.rnk, hc235678, p_adj = NULL)
com.EoE_vs_cont_gsea.all.df <- com.EoE_vs_cont_gsea.all %>%
  dplyr::arrange(pathway) %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, everything()) %>%
  mutate(category = factor(category, levels = c("Hallmark", "C2", "C3", "C5", "C6", "C7", "C8"))) %>%
  arrange(category, padj, abs(NES))


meta.raw <- data.frame(metaData.raw) %>%
  mutate_if(is.factor, as.character)
rownames(meta.raw) <- meta.raw$ID
com.genes <- Res.com.EoE_vs_cont_df$GENE
mat <- data.frame(assay(vsd.com))
tmp.mtx <- mat[which(rownames(mat) %in% com.genes),]
tmp.meta <- meta.raw[,c("ETHNICITY", "GENDER", "GROUP", "AGE", "ISEESCORE")]
tmp.meta$ISEESCORE <- ifelse(is.na(tmp.meta$ISEESCORE), 0, tmp.meta$ISEESCORE)
tmp.mtx <- tmp.mtx[,which(colnames(tmp.mtx) %in% rownames(tmp.meta))]
tmp.t.scale <- scale(t(tmp.mtx), center = T, scale = T)
tmp.RM <- as.data.frame(rowMeans(tmp.t.scale))
colnames(tmp.RM) <- "rowMeans"
tmp.all <- merge(tmp.meta, tmp.t.scale, by = "row.names")
tmp.all <- merge(tmp.RM,tmp.all,by.x= "row.names",by.y= "Row.names")
rownames(tmp.all) <- tmp.all$Row.names
tmp.all <- tmp.all[,-1]
tmp.all$GROUP <- factor(tmp.all$GROUP, levels = c("control", "iEoE", "aEoE"))
tmp.all <- tmp.all[order(tmp.all$GROUP, tmp.all$rowMeans),]
tmp.all <- tmp.all[ , colSums(is.na(tmp.all)) == 0]
# Alternative approach using pipes all the way through without intermediate objects:
tmp.all <- metaData.raw %>%
  as_tibble(rownames = "ID") %>%
  mutate(across(where(is.factor), as.character)) %>%
  select(ID, ETHNICITY, GENDER, GROUP, AGE, ISEESCORE) %>%
  mutate(ISEESCORE = coalesce(ISEESCORE, 0)) %>%
  # Filter to samples that are in the expression matrix
  filter(ID %in% colnames(assay(vsd.com))) %>%
  # Join with expression data
  left_join(
    assay(vsd.com) %>%
      as_tibble(rownames = "gene") %>%
      filter(gene %in% com.genes) %>%
      pivot_longer(-gene, names_to = "ID", values_to = "expression") %>%
      group_by(ID) %>%
      # Scale within each sample (this might need adjustment based on your goal)
      mutate(expression_scaled = scale(expression, center = TRUE, scale = TRUE)) %>%
      ungroup() %>%
      select(-expression) %>%
      pivot_wider(names_from = gene, values_from = expression_scaled),
    by = "ID"
  ) %>%
  # Calculate row means for scaled expression
  mutate(
    rowMeans = select(., matches("^ENSG|^gene_")) %>% rowMeans(na.rm = TRUE),
    .before = ETHNICITY
  ) %>%
  mutate(
    GROUP = factor(GROUP, levels = c("control", "iEoE", "aEoE"))
  ) %>%
  arrange(GROUP, rowMeans) %>%
  # Remove any columns that are all NA
  select(where(~ !all(is.na(.)))) %>%
  column_to_rownames("ID")

tmp.anno <- tmp.all[,c("ETHNICITY", "GENDER", "GROUP", "AGE", "ISEESCORE"), drop = F]
tmp.exp <- data.frame(t(tmp.all[,-c(1:6)]))
tmp.exp <- tmp.exp[order(match(rownames(tmp.exp), com.genes)), , drop = FALSE]

tmp.dend = hclust(as.dist(1 - cor(t(tmp.exp))))
tmp.dend2 = hclust(as.dist(1 - cor(tmp.exp)))

com.picked.genes <- intersect(com.genes, unique(picked.df$Gene))

anno1 <- HeatmapAnnotation(df = tmp.anno[,c("GROUP", "ETHNICITY", "GENDER"), drop = F],
                           show_legend = T,
                           na_col = "grey",
                           which = "column",
                           show_annotation_name = T,
                           annotation_name_gp = gpar(fontsize = 6),
                           annotation_name_side="right",
                           annotation_height = unit.c(unit(rep(0.2, 3), "cm")),
                           col = list(GROUP = c("control" = "#2b9348", "iEoE" = "#f9c74f", "aEoE" = "#f94144"),
                                      ETHNICITY = c("Black" = "#457b9d", "White" = "#a8dadc"),
                                      GENDER=c("F" = "#a3b18a", "M" = "#588157")
                           ),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6),
                             labels_gp = gpar(fontsize = 6)
                           )
)
anno2 <- HeatmapAnnotation(show_legend = c("AGE" = FALSE, "ISEESCORE" = FALSE),
                           annotation_name_gp = gpar(fontsize = 6),
                           annotation_height = unit.c(unit(rep(0.8, 2), "cm")),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6),
                             labels_gp = gpar(fontsize = 6)
                           ),
                           AGE = anno_lines(tmp.anno$AGE,
                                            ylim = c(2, 18),
                                            gp = gpar(lwd = 1, col = "gray50"),
                                            axis_param = list(
                                              side = "left",
                                              at = c(5, 10, 15),
                                              labels = c(5, 10, 15)
                                            )),
                           ISEESCORE = anno_lines(tmp.anno$ISEESCORE,
                                                  ylim = c(0, 25),
                                                  gp = gpar(col = "#540d6e", lwd = 1),
                                                  axis_param = list(
                                                    side = "left",
                                                    at = c(0, 10, 25),
                                                    labels = c(0, 10, 25)
                                                  ),
                                                  add_points = T,
                                                  pt_gp = gpar(col = "#540d6e", cex = 1)))

com.de.genes.anno.map <- c(anno1, anno2)
breaks <- seq(min(tmp.exp), max(tmp.exp), length.out = 100)
colors <- viridis(length(breaks), direction = -1)
col_fun <- colorRamp2(breaks, colors)

eoe_mean <- rowMeans(tmp.exp[com.picked.genes, colnames(tmp.exp) %in% rownames(tmp.anno)[tmp.anno$GROUP == "aEoE"], drop = FALSE])
ctrl_mean <- rowMeans(tmp.exp[com.picked.genes, colnames(tmp.exp) %in% rownames(tmp.anno)[tmp.anno$GROUP == "control"], drop = FALSE])

direction <- ifelse(eoe_mean > ctrl_mean, "#f94144", "#2b9348")
names(direction) <- com.picked.genes
all_labels <- tmp.dend$labels
names(all_labels) <- as.character(1:length(all_labels))

all_orders <- tmp.dend$order
order_labels <- all_labels[all_orders]

picked_gene_labels <- order_labels[order_labels %in% com.picked.genes]
label_colors <- direction[picked_gene_labels]

picked_gene_pos <- as.numeric(names(picked_gene_labels))

ha.map <- rowAnnotation(foo = anno_mark(at = picked_gene_pos,
                                        labels = picked_gene_labels,
                                        labels_gp = gpar(col = label_colors, fontface = "plain", fontsize = 6)))

com.de.genes.exp.map <- Heatmap(as.matrix(tmp.exp),
                                name = "z-score",
                                col =  colorRamp2(c(-3, 0, 3), c("#247ba0", "white", "#ff1654")),
                                show_column_names = F,
                                column_names_side = "bottom",
                                column_names_gp = gpar(fontsize = 6),
                                show_row_names = F,
                                row_names_side = "right",
                                cluster_rows = tmp.dend,
                                show_row_dend = F,
                                row_names_gp = gpar(fontsize = 6),
                                row_dend_side = "left",
                                cluster_columns = F,
                                show_column_dend = T,
                                column_dend_side="bottom",
                                right_annotation = ha.map,
                                top_annotation = com.de.genes.anno.map,
                                heatmap_legend_param = list(
                                  direction = "vertical",
                                  title_gp = gpar(fontsize = 6),
                                  labels_gp = gpar(fontsize = 6)
                                )
)

CairoPDF(file=paste("EoE", "DEgenes", "EoE_vs_ctrl", tstamp, "pdf", sep = "."), width = 3, height = 4.8, pointsize = 8, onefile=F)
draw(com.de.genes.exp.map, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()



#######################Fig. 1D##################################################
example.vsd.new <- data.frame(assay(vsd.com)) %>%
  rownames_to_column("symbol") %>%
  dplyr::filter(symbol %in% com.picked.genes) %>%
  dplyr::select(one_of(c("symbol",as.character(rownames(meta.raw))))) %>%
  gather("Sample","Reads",2:ncol(.)) %>%
  spread(symbol, Reads) %>%
  gather("symbol", "Expression", -Sample)


example.df.new <- meta.raw %>%
  rownames_to_column("Sample") %>%
  dplyr::select(Sample, GROUP, EoEGROUP) %>%
  left_join(., example.vsd.new, by = "Sample") %>%
  mutate(symbol = factor(symbol, levels = picked_gene_labels)) %>%
  mutate(GROUP = factor(GROUP, levels = c("control", "iEoE", "aEoE")))

group_comparisons <- list(
  c("control", "iEoE"),
  c("control", "aEoE"),
  c("iEoE", "aEoE")
)

stat.test <- example.df.new %>%
  group_by(symbol) %>%
  pairwise_wilcox_test(
    formula = Expression ~ GROUP,
    comparisons = group_comparisons,
    p.adjust.method = "BH"
  )

# Define vertical spacing between brackets
spacing <- 0.8

# Add stacked y-position: higher for second and third comparisons
stat.test <- stat.test %>%
  rowwise() %>%
  mutate(
    max_y = max(example.df.new$Expression[
      example.df.new$GROUP %in% c(group1, group2) &
        example.df.new$symbol == symbol
    ], na.rm = TRUE),
    comparison_order = case_when(
      setequal(c(group1, group2), c("control", "iEoE")) ~ 0,
      setequal(c(group1, group2), c("iEoE", "aEoE")) ~ 1,
      setequal(c(group1, group2), c("control", "aEoE")) ~ 2,
      TRUE ~ 3
    ),
    y.position = max_y + comparison_order * spacing
  ) %>%
  ungroup()

picked.DE.plt <- example.df.new %>%
  ggplot(aes(x = GROUP, y = Expression)) +
  geom_boxplot(aes(fill = GROUP), cex=0.5, lwd=0.1, outlier.shape = NA) +
  scale_fill_manual(values=c("#2b9348", "#f9c74f", "#f94144")) +
  facet_wrap( ~ symbol, ncol=6, scales='free') +
  xlab("") + ylab(NULL) +
  ggtitle("") +
  stat_pvalue_manual(
    stat.test,
    label = "p.adj.signif",
    tip.length = 0.01,
    bracket.size = 0.1,
    size = 2
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.08))) +
  theme_bw() +
  custom_theme(legend.position=c(0.85, 0.1))


ggsave(paste("EoE_vs_ctrl", "picked_genes", "boxplot", tstamp, "pdf", sep = "."), picked.DE.plt, height = 5, width = 4.2, device = cairo_pdf)


#######################Fig. 1A##################################################
sub.samples2 <- metaData.raw$ID[metaData.raw$GROUP %in% c("control", "aEoE")]
counttable.sub2 <- counttable.raw[,sub.samples2]
metaData.sub2 <- metaData.raw[rownames(metaData.raw) %in% sub.samples2,]
metaData.sub2$GROUP <- droplevels(metaData.sub2$GROUP)

ddsHTseq.sub2 <- DESeqDataSetFromMatrix( countData = counttable.sub2,
                                         colData = metaData.sub2,
                                         design = ~ 1)
colData(ddsHTseq.sub2)
ddsHTseq.sub2 <- ddsHTseq.sub2[rowSums(DESeq2::counts(ddsHTseq.sub2) > 2) > 8, ]

design(ddsHTseq.sub2) <- ~ BATCH + ETHNICITY + GENDER + AGE + GROUP
# Calculate size factor
ddsHTseq.sub2 <- estimateSizeFactors(ddsHTseq.sub2)

# Run the DEG analysis
dds.sub2 <- DESeq(ddsHTseq.sub2, parallel = F, betaPrior=FALSE)
#rld.sub2 <- rlogTransformation(dds.sub2, blind=F)
vsd.sub2 <- varianceStabilizingTransformation(dds.sub2, blind=F)

resultsNames(dds.sub2)


#iEoE vs CONTROL
Res.sub2.aEoE_vs_cont.all <- results(dds.sub2, name="GROUP_aEoE_vs_control", lfcThreshold = lfcThreshold)
Res.sub2.aEoE_vs_cont <- ResFiltered(Res.sub2.aEoE_vs_cont.all, padj_cutoff = 0.05)

Res.sub2.aEoE_vs_cont_df <- as.data.frame(Res.sub2.aEoE_vs_cont) %>%
  rownames_to_column("GENE")

Res.sub2.aEoE_vs_cont.rnk <- data.frame(Res.sub2.aEoE_vs_cont.all)[,"stat", drop = F]
Res.sub2.aEoE_vs_cont.rnk <- Res.sub2.aEoE_vs_cont.rnk[order(-Res.sub2.aEoE_vs_cont.rnk$stat),,drop = F]
Res.sub2.aEoE_vs_cont.rnk <- as.data.frame(Res.sub2.aEoE_vs_cont.rnk)

Res.sub2.aEoE_vs_cont.all_df <- data.frame(Res.sub2.aEoE_vs_cont.all) %>%
  rownames_to_column("GENE") %>%
  arrange(padj)

venn.all.lst[["aEoE_vs_control"]] <- rownames(Res.sub2.aEoE_vs_cont)

sub2.aEoE_vs_cont_gsea <- runfgsea(Res.sub2.aEoE_vs_cont.rnk, hc235678)
sub2.aEoE_vs_cont_gsea.df <- sub2.aEoE_vs_cont_gsea %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, everything()) %>%
  mutate(category = factor(category, levels = c("Hallmark", "C2", "C3", "C5", "C6", "C7", "C8"))) %>%
  arrange(category, padj, abs(NES))

sub2.aEoE_vs_cont_gsea.all <- runfgsea(Res.sub2.aEoE_vs_cont.rnk, hc235678, p_adj = NULL)
sub2.aEoE_vs_cont_gsea.all.df <- sub2.aEoE_vs_cont_gsea.all %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, everything()) %>%
  mutate(category = factor(category, levels = c("Hallmark", "C2", "C3", "C5", "C6", "C7", "C8"))) %>%
  arrange(category, padj, abs(NES))


meta.raw.sub <- data.frame(meta.raw) %>%
  mutate_if(is.factor, as.character) %>%
  dplyr::filter(GROUP %in% c("control", "aEoE"))
rownames(meta.raw.sub) <- meta.raw.sub$ID
com.genes <- Res.sub2.aEoE_vs_cont_df$GENE
mat <- data.frame(assay(vsd.com))
tmp.mtx <- mat[which(rownames(mat) %in% com.genes), which(colnames(mat) %in% rownames(meta.raw.sub))]
tmp.meta <- meta.raw.sub[,c("ETHNICITY", "GENDER", "GROUP", "AGE", "ISEESCORE")]
tmp.meta$ISEESCORE <- ifelse(is.na(tmp.meta$ISEESCORE), 0, tmp.meta$ISEESCORE)
tmp.mtx <- tmp.mtx[,which(colnames(tmp.mtx) %in% rownames(tmp.meta))]
tmp.t.scale <- scale(t(tmp.mtx), center = T, scale = T)
tmp.RM <- as.data.frame(rowMeans(tmp.t.scale))
colnames(tmp.RM) <- "rowMeans"
tmp.all <- merge(tmp.meta, tmp.t.scale, by = "row.names")
tmp.all <- merge(tmp.RM,tmp.all,by.x= "row.names",by.y= "Row.names")
rownames(tmp.all) <- tmp.all$Row.names
tmp.all <- tmp.all[,-1]
tmp.all$GROUP <- factor(tmp.all$GROUP, levels = c("control", "aEoE"))
tmp.all <- tmp.all[order(tmp.all$GROUP, tmp.all$rowMeans),]
tmp.all <- tmp.all[ , colSums(is.na(tmp.all)) == 0]

tmp.anno <- tmp.all[,c("ETHNICITY", "GENDER", "GROUP", "AGE", "ISEESCORE"), drop = F]
tmp.exp <- data.frame(t(tmp.all[,-c(1:6)]))
tmp.exp <- tmp.exp[order(match(rownames(tmp.exp), com.genes)), , drop = FALSE]

tmp.dend = hclust(as.dist(1 - cor(t(tmp.exp))))
tmp.dend2 = hclust(as.dist(1 - cor(tmp.exp)))

anno1 <- HeatmapAnnotation(df = tmp.anno[,c("GROUP", "ETHNICITY", "GENDER"), drop = F],
                           show_legend = T,
                           na_col = "grey",
                           which = "column",
                           #gap = unit(c(0.5,0.5),"mm"),
                           show_annotation_name = T,
                           annotation_name_gp = gpar(fontsize = 6),
                           annotation_name_side="right",
                           annotation_height = unit.c(unit(rep(0.2, 3), "cm")),
                           #anno_block(groups = brewer.pal(8, "Set2"))
                           #col = list(groups=brewer.pal(8, "Set2"))
                           col = list(GROUP = c("control" = "#2b9348", "aEoE" = "#f94144"),
                                      ETHNICITY = c("Black" = "#457b9d", "White" = "#a8dadc"),
                                      GENDER=c("F" = "#a3b18a", "M" = "#588157")
                           ),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6),
                             labels_gp = gpar(fontsize = 6)
                           )
)
anno2 <- HeatmapAnnotation(show_legend = c("AGE" = FALSE, "ISEESCORE" = FALSE),
                           annotation_name_gp = gpar(fontsize = 6),
                           annotation_height = unit.c(unit(rep(0.8, 2), "cm")),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6),
                             labels_gp = gpar(fontsize = 6)
                           ),
                           AGE = anno_lines(tmp.anno$AGE,
                                            ylim = c(2, 18),
                                            gp = gpar(lwd = 1, col = "gray50"),
                                            axis_param = list(
                                              side = "left",
                                              at = c(5, 10, 15),
                                              labels = c(5, 10, 15)
                                            )),
                           ISEESCORE = anno_lines(tmp.anno$ISEESCORE,
                                                  ylim = c(0, 25),
                                                  gp = gpar(col = "#540d6e", lwd = 1),
                                                  axis_param = list(
                                                    side = "left",
                                                    at = c(0, 10, 25),
                                                    labels = c(0, 10, 25)
                                                  ),
                                                  add_points = T,
                                                  pt_gp = gpar(col = "#540d6e", cex = 1)))

com.de.genes.anno.map <- c(anno1, anno2)
breaks <- seq(min(tmp.exp), max(tmp.exp), length.out = 100)
colors <- viridis(length(breaks), direction = -1)
col_fun <- colorRamp2(breaks, colors)

com.de.genes.exp.map <- Heatmap(as.matrix(tmp.exp),
                                name = "z-score",
                                col =  colorRamp2(c(-3, 0, 3), c("#247ba0", "white", "#ff1654")),
                                show_column_names = F,
                                column_names_side = "bottom",
                                column_names_gp = gpar(fontsize = 6),
                                show_row_names = F,
                                row_names_side = "right",
                                cluster_rows = tmp.dend,
                                show_row_dend = F,
                                row_names_gp = gpar(fontsize = 6),
                                row_dend_side = "left",
                                cluster_columns = F,
                                show_column_dend = T,
                                column_dend_side="bottom",
                                top_annotation = com.de.genes.anno.map,
                                heatmap_legend_param = list(
                                  direction = "vertical",
                                  title_gp = gpar(fontsize = 6),
                                  labels_gp = gpar(fontsize = 6)
                                )
)

CairoPDF(file=paste("Girish_EoE", "DEgenes", "aEoE_vs_ctrl", "20251010", "pdf", sep = "."), width = 2, height = 4.8, pointsize = 8, onefile=F)
draw(com.de.genes.exp.map, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

#######################Fig. S1E#################################################
metaData.eoe <- metaData.raw %>%
  dplyr::filter(EoEGROUP == "EoE") %>%
  mutate(GROUP = factor(GROUP, levels = c("iEoE", "aEoE")))
rownames(metaData.eoe) <- metaData.eoe$ID

counttable.eoe <- counttable.raw[,which(colnames(counttable.raw) %in% metaData.eoe$ID)]

ddsHTseq.eoe <- DESeqDataSetFromMatrix( countData = counttable.eoe,
                                        colData = metaData.eoe,
                                        design = ~ 1)
ddsHTseq.eoe <- ddsHTseq.eoe[rowSums(DESeq2::counts(ddsHTseq.eoe) > 2) > 7, ]

design(ddsHTseq.eoe) <- ~ BATCH + ETHNICITY + GENDER + AGE + GROUP

# Calculate size factor
ddsHTseq.eoe <- estimateSizeFactors(ddsHTseq.eoe)
dds.eoe <- DESeq(ddsHTseq.eoe, parallel = F)
vsd.eoe <- varianceStabilizingTransformation(dds.eoe, blind=F)


resultsNames(dds.eoe)

#aEoE vs iEoE
Res.eoe.aEoE_vs_iEoE.all <- results(dds.eoe, name="GROUP_aEoE_vs_iEoE", lfcThreshold = lfcThreshold)
Res.eoe.aEoE_vs_iEoE <- ResFiltered(Res.eoe.aEoE_vs_iEoE.all, padj_cutoff = 0.05)

Res.eoe.aEoE_vs_iEoE_df <- as.data.frame(Res.eoe.aEoE_vs_iEoE) %>%
  rownames_to_column("GENE")

Res.eoe.aEoE_vs_iEoE.rnk <- data.frame(Res.eoe.aEoE_vs_iEoE.all)[,"stat", drop = F]
Res.eoe.aEoE_vs_iEoE.rnk <- Res.eoe.aEoE_vs_iEoE.rnk[order(-Res.eoe.aEoE_vs_iEoE.rnk$stat),,drop = F]
Res.eoe.aEoE_vs_iEoE.rnk <- as.data.frame(Res.eoe.aEoE_vs_iEoE.rnk)

Res.eoe.aEoE_vs_iEoE.all_df <- data.frame(Res.eoe.aEoE_vs_iEoE.all) %>%
  rownames_to_column("GENE") %>%
  arrange(padj)

venn.all.lst[["aEoE_vs_iEoE"]] <- rownames(Res.eoe.aEoE_vs_iEoE)

eoe.aEoE_vs_iEoE_gsea <- runfgsea(Res.eoe.aEoE_vs_iEoE.rnk, hc235678)
eoe.aEoE_vs_iEoE_gsea.df <- eoe.aEoE_vs_iEoE_gsea %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, everything()) %>%
  arrange(category, padj, abs(NES))

eoe.aEoE_vs_iEoE_gsea.all <- runfgsea(Res.eoe.aEoE_vs_iEoE.rnk, hc235678, p_adj = NULL)
eoe.aEoE_vs_iEoE_gsea.all.df <- eoe.aEoE_vs_iEoE_gsea.all %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, everything()) %>%
  arrange(category, padj, abs(NES))

meta.eoe <- data.frame(metaData.eoe) %>%
  mutate_if(is.factor, as.character)
rownames(meta.eoe) <- meta.eoe$ID

meta.eoe <- data.frame(meta.eoe) %>%
  mutate_if(is.factor, as.character)
rownames(meta.eoe) <- meta.eoe$ID
eoe.genes <- Res.eoe.aEoE_vs_iEoE_df$GENE
eoe.mat <- data.frame(assay(vsd.eoe))
tmp.mtx <- eoe.mat[which(rownames(eoe.mat) %in% eoe.genes),]
tmp.meta <- meta.eoe[,c("ETHNICITY", "GENDER", "GROUP", "AGE", "ISEESCORE")]
tmp.meta$ISEESCORE <- ifelse(is.na(tmp.meta$ISEESCORE), 0, tmp.meta$ISEESCORE)
tmp.mtx <- tmp.mtx[,which(colnames(tmp.mtx) %in% rownames(tmp.meta))]
tmp.t.scale <- scale(t(tmp.mtx), center = T, scale = T)
tmp.RM <- as.data.frame(rowMeans(tmp.t.scale))
colnames(tmp.RM) <- "rowMeans"
tmp.all <- merge(tmp.meta, tmp.t.scale, by = "row.names")
tmp.all <- merge(tmp.RM,tmp.all,by.x= "row.names",by.y= "Row.names")
rownames(tmp.all) <- tmp.all$Row.names
tmp.all <- tmp.all[,-1]
tmp.all$GROUP <- factor(tmp.all$GROUP, levels = c("iEoE", "aEoE"))
tmp.all <- tmp.all[order(tmp.all$GROUP, tmp.all$rowMeans),]
tmp.all <- tmp.all[ , colSums(is.na(tmp.all)) == 0]

tmp.anno <- tmp.all[,c("ETHNICITY", "GENDER", "GROUP", "AGE", "ISEESCORE"), drop = F]
tmp.exp <- data.frame(t(tmp.all[,-c(1:6)]))
tmp.exp <- tmp.exp[order(match(rownames(tmp.exp), eoe.genes)), , drop = FALSE]

tmp.dend = hclust(as.dist(1 - cor(t(tmp.exp))))
tmp.dend2 = hclust(as.dist(1 - cor(tmp.exp)))

eoe.picked.df <- read.table(file.path(wrkdir, "EoE_Gene_Pathway_Map.tsv"), header = T, sep = "\t")
eoe.picked.genes <- intersect(eoe.genes, unique(eoe.picked.df$Gene))

anno1 <- HeatmapAnnotation(df = tmp.anno[,c("GROUP", "ETHNICITY", "GENDER"), drop = F],
                           show_legend = T,
                           na_col = "grey",
                           which = "column",
                           #gap = unit(c(0.5,0.5),"mm"),
                           show_annotation_name = T,
                           annotation_name_gp = gpar(fontsize = 6, family = "Arial"),
                           annotation_name_side="right",
                           annotation_height = unit.c(unit(rep(0.2, 3), "cm")),
                           #anno_block(groups = brewer.pal(8, "Set2"))
                           #col = list(groups=brewer.pal(8, "Set2"))
                           col = list(GROUP = c("iEoE" = "#f9c74f", "aEoE" = "#f94144"),
                                      ETHNICITY = c("Black" = "#457b9d", "White" = "#a8dadc"),
                                      GENDER=c("F" = "#a3b18a", "M" = "#588157")
                           ),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6, family = "Arial"),
                             labels_gp = gpar(fontsize = 6, family = "Arial")
                           )
)
anno2 <- HeatmapAnnotation(show_legend = c("AGE" = FALSE, "ISEESCORE" = FALSE),
                           annotation_name_gp = gpar(fontsize = 6, family = "Arial"),
                           annotation_height = unit.c(unit(rep(0.8, 2), "cm")),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6, family = "Arial", family = "Arial"),
                             labels_gp = gpar(fontsize = 6, family = "Arial", family = "Arial")
                           ),
                           AGE = anno_lines(tmp.anno$AGE,
                                            ylim = c(2, 18),
                                            gp = gpar(lwd = 1, col = "gray50"),
                                            axis_param = list(
                                              side = "left",
                                              at = c(5, 10, 15),
                                              labels = c(5, 10, 15)
                                            )),
                           `I-SEE score` = anno_lines(tmp.anno$ISEESCORE,
                                                      ylim = c(0, 35),
                                                      gp = gpar(col = "#540d6e", lwd = 1),
                                                      axis_param = list(
                                                        side = "left",
                                                        at = c(0, 15, 30),
                                                        labels = c(0, 15, 30)
                                                      ),
                                                      add_points = T,
                                                      pt_gp = gpar(col = "#540d6e", cex = 1)))

eoe.de.genes.anno.map <- c(anno1, anno2)
breaks <- seq(min(tmp.exp), max(tmp.exp), length.out = 100)
colors <- viridis(length(breaks), direction = -1)
col_fun <- colorRamp2(breaks, colors)

aeoe_mean <- rowMeans(tmp.exp[eoe.picked.genes, colnames(tmp.exp) %in% rownames(tmp.anno)[tmp.anno$GROUP == "aEoE"], drop = FALSE])
ieoe_mean <- rowMeans(tmp.exp[eoe.picked.genes, colnames(tmp.exp) %in% rownames(tmp.anno)[tmp.anno$GROUP == "iEoE"], drop = FALSE])

# Determine direction
direction <- ifelse(aeoe_mean > ieoe_mean, "#f94144", "#f9c74f")
names(direction) <- eoe.picked.genes

all_labels <- tmp.dend$labels
names(all_labels) <- as.character(1:length(all_labels))

all_orders <- tmp.dend$order
order_labels <- all_labels[all_orders]

picked_gene_labels <- order_labels[order_labels %in% eoe.picked.genes]
label_colors <- direction[picked_gene_labels]

picked_gene_pos <- as.numeric(names(picked_gene_labels))


ha.map <- rowAnnotation(foo = anno_mark(at = picked_gene_pos,
                                        labels = picked_gene_labels,
                                        labels_gp = gpar(col = label_colors, fontface = "plain", fontsize = 6, family = "Arial")))
#col_fun <- colorRamp2(c(min(tmp.exp), max(tmp.exp)), viridis(256))
eoe.de.genes.exp.map <- Heatmap(as.matrix(tmp.exp),
                                name = "z-score",
                                #col =  colorRamp2(c(-3, 0, 3), c("#35a7ff", "white", "#ff5964")),
                                col =  colorRamp2(c(-3, 0, 3), c("#247ba0", "white", "#ff1654")),
                                #col = col_fun,
                                #width = unit(8, "cm"),
                                show_column_names = F,
                                column_names_side = "bottom",
                                column_names_gp = gpar(fontsize = 6, family = "Arial"),
                                show_row_names = F,
                                row_names_side = "right",
                                cluster_rows = tmp.dend,
                                show_row_dend = F,
                                row_names_gp = gpar(fontsize = 6, family = "Arial"),
                                row_dend_side = "left",
                                cluster_columns = F,
                                show_column_dend = T,
                                column_dend_side="bottom",
                                right_annotation = ha.map,
                                #split =2,
                                top_annotation = eoe.de.genes.anno.map,
                                heatmap_legend_param = list(
                                  direction = "vertical",
                                  title_gp = gpar(fontsize = 6, family = "Arial"),
                                  labels_gp = gpar(fontsize = 6, family = "Arial")
                                )
)

draw(eoe.de.genes.exp.map, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")

CairoPDF(file=paste("Girish_EoE", "DEgenes", "aEoE_vs_iEoE", "pdf", sep = "."), width = 3, height = 4, pointsize = 8, onefile=T)
draw(eoe.de.genes.exp.map, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

#######################Fig. 2A##################################################
metaData.eoe <- metaData.raw %>%
  dplyr::filter(EoEGROUP == "EoE") %>%
  mutate(ETHNICITY = factor(ETHNICITY, levels = c("White", "Black")),
         GENDER = factor(GENDER, levels = c("F", "M")),
         DISEASE_TIME = factor(DISEASE_TIME, levels = c("Less than 6 months", "6 to 12 months", "13 to 24 months", "More than 24 months")),
         BATCH = factor(BATCH, levels = c("batch10914", "batch10956", "batch7191", "batch4996")),
         GROUP = factor(GROUP, levels = c("iEoE", "aEoE"))) %>%
  mutate(CLINICALACTIVITYINDEX3 = if_else(CLINICALACTIVITYINDEX %in% c("moderate", "severe"), "moderate_severe", CLINICALACTIVITYINDEX),
         EREFS_PEC = if_else(EOSHPF < 15 & EREFS < 1, "low_iEoE",
                             if_else(EOSHPF < 15 & EREFS >= 1, "high_iEoE",
                                     if_else(EOSHPF >= 15 & EREFS < 1, "low_aEoE", "high_aEoE")))) %>%
  mutate(CLINICALACTIVITYINDEX3 = factor(CLINICALACTIVITYINDEX3, levels = c("inactive", "mild", "moderate_severe")),
         EREFS_PEC = factor(EREFS_PEC, levels = c("low_iEoE", "high_iEoE", "low_aEoE", "high_aEoE")))
rownames(metaData.eoe) <- metaData.eoe$ID

counttable.eoe <- counttable.raw[,which(colnames(counttable.raw) %in% metaData.eoe$ID)]

#ISEEScore
metaData.isee <- metaData.eoe %>%
  dplyr::select(all_of(c("ID", "BATCH", "ETHNICITY", "GENDER", "AGE", "GROUP", "ISEESCORE")))
rownames(metaData.isee) <- metaData.isee$ID
metaData.isee <- na.omit(metaData.isee)
counttable.isee <- counttable.raw[,which(colnames(counttable.raw) %in% metaData.isee$ID)]

ddsHTseq.isee <- DESeqDataSetFromMatrix( countData = counttable.isee,
                                         colData = metaData.isee,
                                         design = ~ 1)
ddsHTseq.isee <- ddsHTseq.isee[rowSums(DESeq2::counts(ddsHTseq.isee) > 2) > 4, ]

design(ddsHTseq.isee) <- ~ BATCH + ETHNICITY + GENDER + AGE + ISEESCORE
# Calculate size factor
ddsHTseq.isee <- estimateSizeFactors(ddsHTseq.isee)

# Run the DEG analysis
dds.isee <- DESeq(ddsHTseq.isee, parallel = F, betaPrior=FALSE)
#rld.isee <- rlogTransformation(dds.isee, blind=F)
vsd.isee <- varianceStabilizingTransformation(dds.isee, blind=F)

resultsNames(dds.isee)

#PCA plot
pcaData1 <- plotPCA(vsd.isee, intgroup=c("GROUP", "ISEESCORE"), returnData=TRUE)

percentVar <- round(100 * attr(pcaData1, "percentVar"))
final_pca_plt <- ggplot(pcaData1, aes(PC1, PC2, color=ISEESCORE, shape = GROUP)) +
  geom_point(data = subset(pcaData1, ISEESCORE <= 14), size=3, position=position_jitter(h=0.5,w=0.5), alpha = 0.8) +
  geom_point(data = subset(pcaData1, ISEESCORE > 14), size=3, position=position_jitter(h=0.5,w=0.5), alpha = 0.8) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  scale_color_viridis(option = "D",
                      direction = 1) +
  theme_bw() +
  theme(legend.position="right",
        aspect.ratio = 1,
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_text(family = "Arial", size=8, colour = "black"),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        strip.text = element_text(family = "Arial", size = 8, colour = "black", margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        plot.title = element_text(family = "Arial", hjust = 0.5,size=8, colour = "black"),
        axis.text.x = element_text(family = "Arial", size=8, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_text(family = "Arial", size = 8, colour = "black"),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.1),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave("Girish_Saliva_EoE_PCA_samples_tissue_250820.svg", final_pca_plt, height = 3, width = 3.4, device = svglite)
rsvg::rsvg_pdf("Girish_Saliva_EoE_PCA_samples_tissue_250820.svg", "Girish_Saliva_EoE_PCA_samples_tissue_250820.pdf")


#ISEESCORE
Res.isee.all <- results(dds.isee, name="ISEESCORE", lfcThreshold = 0.02)

Res.isee <- ResFiltered(Res.isee.all, padj_cutoff = 0.05)

Res.isee_df <- as.data.frame(Res.isee) %>%
  rownames_to_column("GENE")

Res.isee.rnk <- data.frame(Res.isee.all)[,"stat", drop = F]
Res.isee.rnk <- Res.isee.rnk[order(-Res.isee.rnk$stat),,drop = F]
Res.isee.rnk <- as.data.frame(Res.isee.rnk)

Res.isee.all_df <- data.frame(Res.isee.all) %>%
  rownames_to_column("GENE") %>%
  arrange(padj)

venn.all.lst[["ISEESCORE"]] <- rownames(Res.isee)

#gsea
isee_gsea <- runfgsea(Res.isee.rnk, hc235678)
isee_gsea.df <- isee_gsea %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, everything()) %>%
  arrange(category, padj, abs(NES))

isee_gsea.all <- runfgsea(Res.isee.rnk, hc235678, p_val = NULL)
isee_gsea.all.df <- isee_gsea.all %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, everything()) %>%
  arrange(category, padj, abs(NES))


#######################Fig. 2B##################################################
meta.isee <- data.frame(metaData.isee) %>%
  mutate_if(is.factor, as.character)
rownames(meta.isee) <- meta.isee$ID
isee.genes <- Res.isee_df$GENE
mat <- data.frame(assay(vsd.isee))
tmp.mtx <- mat[which(rownames(mat) %in% isee.genes),]
tmp.meta <- meta.isee
tmp.mtx <- tmp.mtx[,which(colnames(tmp.mtx) %in% rownames(tmp.meta))]
tmp.t.scale <- scale(t(tmp.mtx), center = T, scale = T)
tmp.RM <- as.data.frame(rowMeans(tmp.t.scale))
colnames(tmp.RM) <- "rowMeans"
tmp.all <- merge(tmp.meta, tmp.t.scale, by = "row.names")
tmp.all <- merge(tmp.RM,tmp.all,by.x= "row.names",by.y= "Row.names")
rownames(tmp.all) <- tmp.all$Row.names
tmp.all <- tmp.all[,-1]
tmp.all <- tmp.all[order(tmp.all$ISEESCORE, tmp.all$rowMeans),]
tmp.all <- tmp.all[ , colSums(is.na(tmp.all)) == 0]

tmp.anno <- tmp.all[,c("GROUP", "ETHNICITY", "GENDER", "AGE", "ISEESCORE"), drop = F]
tmp.exp <- data.frame(t(tmp.all[,-c(1:7)]))
tmp.exp <- tmp.exp[order(match(rownames(tmp.exp), isee.genes)), , drop = FALSE]

tmp.dend = hclust(dist(tmp.exp))
tmp.dend2 = hclust(dist(t(tmp.exp)))

isee.picked.df <- read.table(file.path("/nobackup/h_vangard_1/wangy67/PI_Girish/20240814_MM_study/20241111_v5/EoE_Gene_Pathway_Map.tsv"), header = T, sep = "\t")
isee.picked.genes <- intersect(isee.genes, unique(isee.picked.df$Gene))
isee.picked.genes <- c(isee.picked.genes, "SUSD2", "TNFSF18", "DPP4")

anno1 <- HeatmapAnnotation(df = tmp.anno[,c("GROUP", "ETHNICITY", "GENDER"), drop = F],
                           show_legend = T,
                           na_col = "grey",
                           which = "column",
                           #gap = unit(c(0.5,0.5),"mm"),
                           show_annotation_name = T,
                           annotation_name_gp = gpar(fontsize = 6, family = "Arial"),
                           annotation_name_side="right",
                           annotation_height = unit.c(unit(rep(0.2, 3), "cm")),
                           #anno_block(groups = brewer.pal(8, "Set2"))
                           #col = list(groups=brewer.pal(8, "Set2"))
                           col = list(GROUP = c("iEoE" = "#f9c74f", "aEoE" = "#f94144"),
                                      ETHNICITY = c("Black" = "#457b9d", "White" = "#a8dadc"),
                                      GENDER=c("F" = "#a3b18a", "M" = "#588157")
                           ),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6, family = "Arial"),
                             labels_gp = gpar(fontsize = 6, family = "Arial")
                           )
)
anno2 <- HeatmapAnnotation(show_legend = c("AGE" = FALSE, "ISEESCORE" = FALSE),
                           annotation_name_gp = gpar(fontsize = 6, family = "Arial"),
                           annotation_height = unit.c(unit(rep(0.8, 2), "cm")),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6, family = "Arial"),
                             labels_gp = gpar(fontsize = 6, family = "Arial")
                           ),
                           AGE = anno_lines(tmp.anno$AGE,
                                            ylim = c(2, 18),
                                            gp = gpar(lwd = 1, col = "gray50"),
                                            axis_param = list(
                                              side = "left",
                                              at = c(5, 10, 15),
                                              labels = c(5, 10, 15)
                                            )),
                           `I-SEE score` = anno_lines(tmp.anno$ISEESCORE,
                                                      ylim = c(0, 25),
                                                      gp = gpar(col = "#540d6e", lwd = 1),
                                                      axis_param = list(
                                                        side = "left",
                                                        at = c(0, 10, 25),
                                                        labels = c(0, 10, 25)
                                                      ),
                                                      add_points = T,
                                                      pt_gp = gpar(col = "#540d6e", cex = 1)))

isee.de.genes.anno.map <- c(anno1, anno2)
breaks <- seq(min(tmp.exp), max(tmp.exp), length.out = 100)
colors <- viridis(length(breaks), direction = -1)
col_fun <- colorRamp2(breaks, colors)
all_labels <- tmp.dend$labels
names(all_labels) <- as.character(1:length(all_labels))

all_orders <- tmp.dend$order
order_labels <- all_labels[all_orders]

picked_gene_labels <- order_labels[order_labels %in% isee.picked.genes]
label_colors <- direction[picked_gene_labels]

picked_gene_pos <- as.numeric(names(picked_gene_labels))

ha.map <- rowAnnotation(foo = anno_mark(at = picked_gene_pos,
                                        labels = picked_gene_labels,
                                        labels_gp = gpar(col = "black", fontface = "plain", fontsize = 6, family = "Arial")))

isee.de.genes.exp.map <- Heatmap(as.matrix(tmp.exp),
                                 name = "z-score",
                                 #col =  colorRamp2(c(-3, 0, 3), c("#35a7ff", "white", "#ff5964")),
                                 col =  colorRamp2(c(-3, 0, 3), c("#247ba0", "white", "#ff1654")),
                                 #col = col_fun,
                                 #width = unit(8, "cm"),
                                 show_column_names = F,
                                 column_names_side = "bottom",
                                 column_names_gp = gpar(fontsize = 6, family = "Arial"),
                                 show_row_names = F,
                                 row_names_side = "right",
                                 cluster_rows = tmp.dend,
                                 show_row_dend = F,
                                 row_names_gp = gpar(fontsize = 6, family = "Arial"),
                                 row_dend_side = "left",
                                 cluster_columns = F,
                                 show_column_dend = T,
                                 column_dend_side="bottom",
                                 right_annotation = ha.map,
                                 top_annotation = isee.de.genes.anno.map,
                                 heatmap_legend_param = list(
                                   direction = "vertical",
                                   title_gp = gpar(fontsize = 6, family = "Arial"),
                                   labels_gp = gpar(fontsize = 6, family = "Arial")
                                 )
)

draw(isee.de.genes.exp.map, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")

CairoPDF(file=paste("Girish_Saliva", "DEgenes", "isee", tstamp, "pdf", sep = "."), width = 3, height = 4, pointsize = 8, onefile=T)
draw(isee.de.genes.exp.map, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()


#######################Fig. 2C##################################################
isee.picked.genes <- setdiff(sign_genes_venn_lst[[4]], unique(unlist(sign_genes_venn_lst[1:3])))
picked_gene_labels <- order_labels[order_labels %in% isee.picked.genes]
###
isee.vsd.new <- data.frame(assay(vsd.isee)) %>%
  rownames_to_column("symbol") %>%
  dplyr::filter(symbol %in% isee.picked.genes) %>%
  dplyr::select(one_of(c("symbol",as.character(rownames(meta.isee))))) %>%
  gather("Sample","Reads",2:ncol(.)) %>%
  spread(symbol, Reads) %>%
  gather("symbol", "Expression", -Sample)


isee.df.new <- meta.isee %>%
  rownames_to_column("Sample") %>%
  dplyr::select(Sample, GROUP, ISEESCORE) %>%
  left_join(., isee.vsd.new, by = "Sample") %>%
  mutate(symbol = factor(symbol, levels = picked_gene_labels)) %>%
  mutate(GROUP = factor(GROUP, levels = c("control", "iEoE", "aEoE")),
         ISEESCORE = as.numeric(ISEESCORE)) %>%
  arrange(symbol)

stat.test <- isee.df.new %>%
  group_by(symbol) %>%
  cor_test(ISEESCORE, Expression, method = "spearman") %>%
  mutate(
    p.adj = p.adjust(p, method = "BH")
  )

y_pos_df <- isee.df.new %>%
  group_by(symbol) %>%
  dplyr::summarise(y = max(Expression, na.rm = TRUE) * 1.01)

stat.test <- stat.test %>% 
  left_join(., y_pos_df, by = "symbol") %>%
  left_join(., Res.isee_df, by = c("symbol" = "GENE")) %>%
  mutate(symbol = factor(symbol, levels = picked_gene_labels)) %>%
  mutate(label = paste0(
    "r = ", formatC(cor, digits = 2, format = "f"), "\n",
    "padj = ", sprintf("%.1e", padj)
  ))

isee.DE.new.plot <- isee.df.new %>%
  ggplot(aes(x = ISEESCORE, y = Expression)) +
  geom_point(aes(color = GROUP), size = 0.5, alpha = 0.6) +
  geom_smooth(method = "lm", color = "black", size = 0.3, se = FALSE) +
  facet_wrap( ~ symbol, ncol=5, scales='free') +
  xlab("I-SEE score") + ylab("Expression") +
  ggtitle("") +
  geom_text(data = stat.test, aes(x = 0.5, y = y, label = label),
            inherit.aes = FALSE, size = 2, hjust = 0, vjust = 0) +
  scale_color_manual(values = c("#f9c74f", "#f94144")) +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.6))) +
  theme_bw() +
  theme(legend.position=c(0.8, 0.08),
        plot.margin = unit(c(0, 0.2, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        legend.text = element_text(family = "Arial", size = 6),
        panel.border=element_blank(),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(family = "Arial", size = 6, colour = "black", angle = 0),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=6, colour = "black"),
        axis.text.x = element_text(family = "Arial", size=6, colour = "black", angle = 90, vjust = 0.5, hjust = 0),
        axis.text.y = element_text(family = "Arial", size=6, colour = "black"),
        axis.title.x = element_text(family = "Arial", size = 6, colour = "black"),
        axis.title.y = element_text(family = "Arial", size = 6, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.1),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))


ggsave("Girish_isee_picked_genes_corplot.svg", isee.DE.new.plot, height = 5.5, width = 4.5, device = svglite)
rsvg::rsvg_pdf("Girish_isee_picked_genes_corplot.svg", "Girish_isee_picked_genes_corplot.pdf")




#######################Fig. S1B, C##############################################
log2fc_all <- Res.com.EoE_vs_cont.all_df[,c("GENE", "log2FoldChange", "padj")] %>%
  dplyr::rename(EoE_vs_ctrl = log2FoldChange, EoE_vs_ctrl_padj = padj) %>%
  full_join(., Res.sub1.iEoE_vs_cont.all_df[,c("GENE", "log2FoldChange", "padj")], by = "GENE") %>%
  dplyr::rename(iEoE_vs_ctrl = log2FoldChange, iEoE_vs_ctrl_padj = padj) %>%
  full_join(., Res.sub2.aEoE_vs_cont.all_df[,c("GENE", "log2FoldChange", "padj")], by = "GENE") %>%
  dplyr::rename(aEoE_vs_ctrl = log2FoldChange, aEoE_vs_ctrl_padj = padj) %>%
  full_join(., Res.eoe.aEoE_vs_iEoE.all_df[,c("GENE", "log2FoldChange", "padj")], by = "GENE") %>%
  dplyr::rename(aEoE_vs_iEoE = log2FoldChange, aEoE_vs_iEoE_padj = padj) %>%
  full_join(., Res.isee.all_df[,c("GENE", "log2FoldChange", "padj")], by = "GENE") %>%
  dplyr::rename(ISEESCORE = log2FoldChange, ISEESCORE_padj = padj)

EoE_vs_ctrl_aEoE_vs_ctrl_log2fc_df <- log2fc_all %>%
  mutate(significance = if_else(EoE_vs_ctrl_padj < 0.05 & aEoE_vs_ctrl_padj < 0.05, "both",
                                if_else(EoE_vs_ctrl_padj < 0.05 & aEoE_vs_ctrl_padj >= 0.05, "EoE vs control only",
                                        if_else(EoE_vs_ctrl_padj >= 0.05 & aEoE_vs_ctrl_padj < 0.05, "aEoE vs control only", "n. s.")))) %>%
  dplyr::filter(!is.na(significance)) %>%
  mutate(significance = factor(significance, levels = c("both", "EoE vs control only", "aEoE vs control only", "n. s.")))
EoE_vs_ctrl_aEoE_vs_ctrl_log2fc_plt <- ggplot(EoE_vs_ctrl_aEoE_vs_ctrl_log2fc_df, aes(EoE_vs_ctrl, aEoE_vs_ctrl)) +
  geom_point(data = subset(EoE_vs_ctrl_aEoE_vs_ctrl_log2fc_df, significance == "n. s."), aes(color = significance), alpha = 0.65, size = 1) +
  geom_point(data = subset(EoE_vs_ctrl_aEoE_vs_ctrl_log2fc_df, significance != "n. s."), aes(color = significance), alpha = 0.65, size = 1) +
  scale_color_manual(
    values = c(
      both = "#f94144",
      `EoE vs control only` = "#2b9348",
      `aEoE vs control only` = "#2667ff",
      `n. s.` = "#7f7f7f"
    ),
    breaks = c("both", "EoE vs control only", "aEoE vs control only", "n. s.")
  ) +
  xlim(min(c(log2fc_all$EoE_vs_ctrl, log2fc_all$aEoE_vs_ctrl), na.rm = T), max(c(log2fc_all$EoE_vs_ctrl, log2fc_all$aEoE_vs_ctrl), na.rm = T)) +
  ylim(min(c(log2fc_all$EoE_vs_ctrl, log2fc_all$aEoE_vs_ctrl), na.rm = T), max(c(log2fc_all$EoE_vs_ctrl, log2fc_all$aEoE_vs_ctrl), na.rm = T)) + 
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", colour="red", linewidth = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  ggpubr::stat_cor(method = "spearman",
                   label.x.npc = "left", label.y.npc = "top",
                   size = 3) +
  coord_equal() +
  labs(x = expression(log[2]*"FC"[EoE~vs~control]), y = expression(log[2]*"FC"[aEoE~vs~control]), title = NULL) +
  theme_bw() +
  theme(legend.position=c(0.75, 0.1),
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.border=element_blank(),
        panel.spacing = unit(0.2, "lines"),
        strip.background = element_blank(), 
        strip.placement = "outside",
        strip.text = element_text(family = "Arial", size = 8, colour = "black", margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black"),
        axis.text = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_text(family = "Arial", size = 8, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave("EoE_vs_ctrl_aEoE_vs_ctrl_log2fc_plt.svg", EoE_vs_ctrl_aEoE_vs_ctrl_log2fc_plt, device = svglite, width = 3, height = 3, onefile = T)
rsvg::rsvg_pdf("EoE_vs_ctrl_aEoE_vs_ctrl_log2fc_plt.svg", "EoE_vs_ctrl_aEoE_vs_ctrl_log2fc_plt.pdf")

aEoE_vs_ctrl_aEoE_vs_iEoE_log2fc_df <- log2fc_all %>%
  mutate(significance = if_else(aEoE_vs_ctrl_padj < 0.05 & aEoE_vs_iEoE_padj < 0.05, "both",
                                if_else(aEoE_vs_ctrl_padj < 0.05 & aEoE_vs_iEoE_padj >= 0.05, "aEoE vs control only",
                                        if_else(aEoE_vs_ctrl_padj >= 0.05 & aEoE_vs_iEoE_padj < 0.05, "aEoE vs iEoE only", "n. s.")))) %>%
  dplyr::filter(!is.na(significance)) %>%
  mutate(significance = factor(significance, levels = c("both", "aEoE vs iEoE only", "aEoE vs control only", "n. s.")))
aEoE_vs_ctrl_aEoE_vs_iEoE_log2fc_plt <- ggplot(aEoE_vs_ctrl_aEoE_vs_iEoE_log2fc_df, aes(aEoE_vs_iEoE, aEoE_vs_ctrl)) +
  geom_point(data = subset(aEoE_vs_ctrl_aEoE_vs_iEoE_log2fc_df, significance == "n. s."), aes(color = significance), alpha = 0.65, size = 1) +
  geom_point(data = subset(aEoE_vs_ctrl_aEoE_vs_iEoE_log2fc_df, significance != "n. s."), aes(color = significance), alpha = 0.65, size = 1) +
  scale_color_manual(
    values = c(
      both = "#f94144",
      `aEoE vs iEoE only` = "#2b9348",
      `aEoE vs control only` = "#2667ff",
      `n. s.` = "#7f7f7f"
    ),
    breaks = c("both", "aEoE vs iEoE only", "aEoE vs control only", "n. s.")
  ) +
  xlim(min(c(log2fc_all$aEoE_vs_ctrl, log2fc_all$aEoE_vs_iEoE), na.rm = T), max(c(log2fc_all$aEoE_vs_ctrl, log2fc_all$aEoE_vs_iEoE), na.rm = T)) +
  ylim(min(c(log2fc_all$aEoE_vs_ctrl, log2fc_all$aEoE_vs_iEoE), na.rm = T), max(c(log2fc_all$aEoE_vs_ctrl, log2fc_all$aEoE_vs_iEoE), na.rm = T)) + 
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", colour="red", linewidth = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  ggpubr::stat_cor(method = "spearman",
                   label.x.npc = "left", label.y.npc = "top",
                   size = 3) +
  coord_equal() +
  labs(x = expression(log[2]*"FC"[aEoE~vs~iEoE]), y = expression(log[2]*"FC"[aEoE~vs~control]), title = NULL) +
  theme_bw() +
  theme(legend.position=c(0.75, 0.1),
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.border=element_blank(),
        panel.spacing = unit(0.2, "lines"),
        strip.background = element_blank(), 
        strip.placement = "outside",
        strip.text = element_text(family = "Arial", size = 8, colour = "black", margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black"),
        axis.text = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_text(family = "Arial", size = 8, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave("aEoE_vs_ctrl_aEoE_vs_iEoE_log2fc_plt.svg", aEoE_vs_ctrl_aEoE_vs_iEoE_log2fc_plt, device = svglite, width = 3, height = 3)
rsvg::rsvg_pdf("aEoE_vs_ctrl_aEoE_vs_iEoE_log2fc_plt.svg", "aEoE_vs_ctrl_aEoE_vs_iEoE_log2fc_plt.pdf")


#######################Fig. 1C##################################################
sign_genes_venn_lst <- list()
sign_genes_venn_lst[["aEoE vs control"]] <- Res.sub2.aEoE_vs_cont_df$GENE
sign_genes_venn_lst[["EoE vs control"]] <- Res.com.EoE_vs_cont_df$GENE
sign_genes_venn_lst[["aEoE vs iEoE"]] <- Res.eoe.aEoE_vs_iEoE_df$GENE
sign_genes_venn_lst[["I-SEE score"]] <- Res.isee_df$GENE
#gene_venn_lst[["eoe_vs_ctrl"]] <- Res.com.EoE_vs_cont_df$GENE

sign_genes_venn_plt <- ggvenn(sign_genes_venn_lst,
                              stroke_size = 0.1,
                              set_name_size = 3,
                              text_size = 3,
                              show_percentage = F,
                              fill_color = c("#f28482", "#2196f3", "#9d4edd", "#8ac926"),
                              auto_scale = F) + 
  ggtitle("DE genes") + theme(plot.title = element_text(family = "Arial", hjust = 0.5, size = 8))

ggsave("all_DEG_sign_venn.svg", sign_genes_venn_plt, height = 3, width = 3, device = svglite)
rsvg::rsvg_pdf("all_DEG_sign_venn.svg", "all_DEG_sign_venn.pdf")

#######################Fig. 1E##################################################
sign_genes_entriz_venn_lst <- list()
sign_genes_entriz_venn_lst[["aEoE vs control"]] <- clusterProfiler::bitr(rownames(Res.sub2.aEoE_vs_cont), fromType="SYMBOL", toType="ENTREZID", OrgDb= "org.Hs.eg.db")$ENTREZID
sign_genes_entriz_venn_lst[["EoE vs control"]] <- clusterProfiler::bitr(rownames(Res.com.EoE_vs_cont), fromType="SYMBOL", toType="ENTREZID", OrgDb= "org.Hs.eg.db")$ENTREZID
sign_genes_entriz_venn_lst[["aEoE vs iEoE"]] <- clusterProfiler::bitr(rownames(Res.eoe.aEoE_vs_iEoE), fromType="SYMBOL", toType="ENTREZID", OrgDb= "org.Hs.eg.db")$ENTREZID
sign_genes_entriz_venn_lst[["I-SEE score"]] <- clusterProfiler::bitr(rownames(Res.isee), fromType="SYMBOL", toType="ENTREZID", OrgDb= "org.Hs.eg.db")$ENTREZID

all_fe_go <- clusterProfiler::compareCluster(sign_genes_entriz_venn_lst, fun = "enrichGO", ont = "BP", OrgDb = OrgDB, pvalueCutoff = 0.05)
all_fe_go.simp <- simplify(
  all_fe_go,
  cutoff = 0.6,
  by = "p.adjust",
  select_fun = min,
  measure = "Wang",
  semData = NULL
)
all_fe_all_go <- clusterProfiler::compareCluster(sign_genes_entriz_venn_lst, fun = "enrichGO", OrgDb = OrgDB, pvalueCutoff = 0.05, qvalueCutoff = 0.05)
#write.csv(all_fe_all_go@compareClusterResult, "Functional_Enrichment_GO_4comparisons.tsv", quote = T, row.names = F)
all_fe_all_go.simp <- simplify(
  all_fe_all_go,
  cutoff = 0.6,
  by = "p.adjust",
  select_fun = min,
  measure = "Wang",
  semData = NULL
)

gobp_all.plt <- enrichplot::dotplot(all_fe_go.simp, title= "GO: Biological Process", font.size = 8, showCategory = 8) +
  scale_fill_viridis(name = "Padj",
                     option = "D",
                     direction = -1) +
  xlab("") +
  scale_x_discrete(labels = c("aEoE vs control", "EoE vs control", "aEoE vs iEoE", "I-SEE score")) + 
  scale_size(range = c(1, 5)) +
  theme(legend.position="right",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.title = element_text(family = "Arial", size = 8, colour = "black", margin = margin(b = 2)),
        legend.text = element_text(family = "Arial", size = 8, colour = "black"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.box.margin = margin(l = -1, unit = "pt"),
        legend.box = "vertical",
        legend.box.spacing = unit(0.25, "cm"),
        legend.spacing.x = unit(0, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.spacing = unit(0.2, "lines"),
        strip.placement = "outside",
        strip.text = element_text(family = "Arial", size = 8, colour = "black", margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black", margin = margin(t = 2, unit = "pt")),
        axis.text.x = element_text(family = "Arial", size=8, vjust = 1, hjust = 1, angle = 30, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_text(family = "Arial", size = 8, colour = "black"),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.01),
        axis.ticks.y = element_line(colour = "black", size = 0.01),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave(paste("Girish_Saliva", "enrichment", "all_comparison", "GOBP", "fdr0.05.svg", sep = "."), gobp_all.plt, height = 4.5, width = 3, device = svglite)
rsvg::rsvg_pdf(paste("Girish_Saliva", "enrichment", "all_comparison", "GOBP", "fdr0.05.svg", sep = "."), paste("Girish_Saliva", "enrichment", "all_comparison", "GOBP", "fdr0.05.pdf", sep = "."))


#######################Fig. S1D#################################################
sign_genes_entriz_venn_lst_react <- lapply(sign_genes_entriz_venn_lst, unlist)
all_fe_reactome <- compareCluster(sign_genes_entriz_venn_lst_react, fun = "enrichPathway", organism="human", pvalueCutoff = 0.05, readable = T, qvalueCutoff = 0.05)
write.csv(all_fe_reactome@compareClusterResult, "Functional_Enrichment_Reactome_4comparisons.tsv", quote = T, row.names = F)
selected_react_df <- read_excel("Reactome pathways_noredundant.xlsx", sheet = "Sheet1", skip = 1)
all_fe_reactome.selected <- all_fe_reactome
all_fe_reactome.selected@compareClusterResult <- all_fe_reactome.selected@compareClusterResult %>% 
  dplyr::filter(ID %in% selected_react_df$ID)

final_react.plt <- enrichplot::dotplot(all_fe_reactome.selected, title= "Reactome", font.size = 8, showCategory = 14, label_format = 50) +
  scale_fill_viridis(name = "Padj",
                     option = "D",
                     direction = -1) +
  scale_x_discrete(labels = c("aEoE vs control", "EoE vs control", "aEoE vs iEoE", "I-SEE score")) + 
  xlab("") +
  scale_size(range = c(1, 5)) +
  theme(legend.position="right",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.title = element_text(family = "Arial", size = 8, colour = "black", margin = margin(b = 2)),
        legend.text = element_text(family = "Arial", size = 8, colour = "black"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.box.margin = margin(l = -1, unit = "pt"),
        legend.box = "vertical",
        legend.box.spacing = unit(0.25, "cm"),
        legend.spacing.x = unit(0, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.spacing = unit(0.2, "lines"),
        strip.placement = "outside",
        strip.text = element_text(family = "Arial", size = 8, colour = "black", margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black", margin = margin(t = 2, unit = "pt")),
        axis.text.x = element_text(family = "Arial", size=8, vjust = 1, hjust = 1, angle = 30, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_text(family = "Arial", size = 8, colour = "black"),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.01),
        axis.ticks.y = element_line(colour = "black", size = 0.01),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave(paste("Girish_Saliva", "enrichment", "all_comparison", "Reactome", tstamp, "fdr0.05.selected.svg", sep = "."), final_react.plt, device = svglite, width = 4, height = 3, units = "in")
rsvg::rsvg_pdf(paste("Girish_Saliva", "enrichment", "all_comparison", "Reactome", tstamp, "fdr0.05.selected.svg", sep = "."), paste("Girish_Saliva", "enrichment", "all_comparison", "Reactome", tstamp, "fdr0.05.selected.pdf", sep = "."))


#######################Fig. 2D##################################################
all_fe_all_go_df <- all_fe_all_go@compareClusterResult
isee_all_go <- all_fe_all_go_df$Description[all_fe_all_go_df$Cluster == "I-SEE score"]
others_go <- all_fe_all_go_df$Description[all_fe_all_go_df$Cluster != "I-SEE score"]
isee_unique_go <- setdiff(isee_all_go, others_go)
all_fe_kegg_df <- all_fe_kegg@compareClusterResult
isee_all_kegg <- all_fe_kegg_df$Description[all_fe_kegg_df$Cluster == "I-SEE score"]
others_kegg <- all_fe_kegg_df$Description[all_fe_kegg_df$Cluster != "I-SEE score"]
isee_unique_kegg <- setdiff(isee_all_kegg, others_kegg)
all_fe_reactome_df <- all_fe_reactome@compareClusterResult
isee_all_reactome <- all_fe_reactome_df$Description[all_fe_reactome_df$Cluster == "I-SEE score"]
others_reactome <- all_fe_reactome_df$Description[all_fe_reactome_df$Cluster != "I-SEE score"]
isee_unique_reactome <- setdiff(isee_all_reactome, others_reactome)

isee_go <- all_fe_all_go
isee_go@compareClusterResult <- all_fe_all_go_df[all_fe_all_go_df$Cluster == "I-SEE score" & all_fe_all_go_df$Description %in% isee_unique_go,]

isee_only_go.plt <- enrichplot::dotplot(isee_go, title= "GO", font.size = 8, showCategory = 8) +
  scale_fill_viridis(name = "Padj",
                     option = "D",
                     direction = -1) +
  xlab("") +
  scale_x_discrete(labels = NULL) + 
  scale_size(range = c(1, 5)) +
  theme(legend.position="right",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.title = element_text(family = "Arial", size = 8, colour = "black", margin = margin(b = 2)),
        legend.text = element_text(family = "Arial", size = 8, colour = "black"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.box.margin = margin(l = -1, unit = "pt"),
        legend.box = "vertical",
        legend.box.spacing = unit(0.25, "cm"),
        legend.spacing.x = unit(0, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.spacing = unit(0.2, "lines"),
        strip.placement = "outside",
        strip.text = element_text(family = "Arial", size = 8, colour = "black", margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black", margin = margin(t = 2, unit = "pt")),
        axis.text.x = element_text(family = "Arial", size=8, vjust = 1, hjust = 1, angle = 30, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_text(family = "Arial", size = 8, colour = "black"),
        panel.background = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(colour = "black", size = 0.01),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave(paste("Girish_Saliva", "enrichment", "ISEESCORE_only", "GOBP", "fdr0.05.svg", sep = "."), final_react.plt, device = svglite, width = 3, height = 2, units = "in")
rsvg::rsvg_pdf(paste("Girish_Saliva", "enrichment", "ISEESCORE_only", "GOBP", "fdr0.05.svg", sep = "."), paste("Girish_Saliva", "enrichment", "ISEESCORE_only", "GOBP", "fdr0.05.pdf", sep = "."))


#######################Fig. 2E##################################################
isee.unique.gsea <- isee_gsea.df$pathway[!(isee_gsea.df$pathway %in% unique(c(com.EoE_vs_cont_gsea.df$pathway, sub1.iEoE_vs_cont_gsea.df$pathway, sub2.aEoE_vs_cont_gsea.df$pathway, eoe.aEoE_vs_iEoE_gsea.df$pathway)))]

isee.unique.gsea.df <- isee_gsea.df %>%
  mutate(comparison = "I-SEE score") %>%
  dplyr::filter(pathway %in% isee.unique.gsea) %>%
  dplyr::filter(category %in% c("C2", "C5")) %>%
  dplyr::arrange(padj) %>%
  slice_head(n = 100) %>%
  mutate(significant = if_else(padj < 0.05, "yes", "no"),
         neglogPadj = -1 * log10(padj)) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway)))
isee.choose.gs <- c("REGULATION OF T HELPER 17 TYPE IMMUNE RESPONSE", 
                    "NEGATIVE REGULATION OF T HELPER 17 TYPE IMMUNE RESPONSE", 
                    "T HELPER 17 TYPE IMMUNE RESPONSE", 
                    "REGULATION OF LEUKOCYTE CHEMOTAXIS", 
                    "NEGATIVE REGULATION OF INTERLEUKIN 1 BETA PRODUCTION", 
                    "HUMORAL IMMUNE RESPONSE MEDIATED BY CIRCULATING IMMUNOGLOBULIN", 
                    "ANTIBACTERIAL INNATE IMMUNE RESPONSE", 
                    "MACROPHAGE CHEMOTAXIS", 
                    "EXTRACELLULAR MATRIX ORGANIZATION", 
                    "AVB3 INTEGRIN PATHWAY", 
                    "DERMAL ATROPHY", 
                    "ABNORMAL BLISTERING OF THE SKIN", 
                    "EGF SIGNALING UP", 
                    "MAPK SIGNALING PATHWAY", 
                    "SIGNALING BY RECEPTOR TYROSINE KINASES", 
                    "PURINERGIC NUCLEOTIDE RECEPTOR SIGNALING PATHWAY", 
                    "LEPTININSULIN SIGNALING OVERLAP")
isee.unique.gsea.plt <- isee.unique.gsea.df %>%
  dplyr::filter(shortname %in% isee.choose.gs) %>%
  mutate(shortname = if_else(shortname == "SENESCENCEASSOCIATED SECRETORY PHENOTYPE SASP", "SASP",
                             if_else(shortname == "INTERFERON ALPHA RESPONSE", "INTERFERON \u03B1 RESPONSE",
                                     if_else(shortname == "EPITHELIAL MESENCHYMAL TRANSITION", "EMT", shortname)))) %>%
  dplyr::arrange(desc(NES)) %>%
  ggplot(., aes(x=comparison, y=reorder(shortname, neglogPadj), color=NES, size=neglogPadj)) +
  geom_point() +
  scale_color_gradient2(low="#247ba0",  mid="white", high="#ff1654", midpoint=0) +
  scale_size_continuous(range = c(0.1, 4)) +
  #scale_shape_manual(values = c("yes" = 16, "no" = 1)) +
  xlab(NULL) + ylab(NULL) + ggtitle("I-SEE score unique") +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 40)) +
  guides(
    size = guide_legend(title=expression(-log[10]~P[adj])),
    shape = guide_legend(title=expression(P[adj]~"<"~0.05), override.aes = list(size = 4))) +
  theme_bw() +
  theme(legend.position="right",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.title = element_text(family = "Arial", size = 8, colour = "black", margin = margin(b = 2)),
        legend.text = element_text(family = "Arial", size = 8, colour = "black"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.box.margin = margin(l = -1, unit = "pt"),
        legend.box = "vertical",
        legend.box.spacing = unit(0.25, "cm"),
        legend.spacing.x = unit(0, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.spacing = unit(0.2, "lines"),
        strip.placement = "outside",
        strip.text = element_text(family = "Arial", size = 8, colour = "black", margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black", margin = margin(t = 2, unit = "pt")),
        axis.text.x = element_blank(),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_text(family = "Arial", size = 8, colour = "black"),
        panel.background = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_line(colour = "black", size = 0.01),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave("GSEA_ISEE-score_unique_sort.svg", isee.unique.gsea.plt, device = svglite, height = 4, width = 3.6)
rsvg::rsvg_pdf("GSEA_ISEE-score_unique_sort.svg", "GSEA_ISEE-score_unique_sort.pdf")


#######################Fig. 1F##################################################
notsign_hm <- c("XENOBIOTIC METABOLISM", 
                "WNT BETA CATENIN SIGNALING", 
                "UNFOLDED PROTEIN RESPONSE", 
                "TGF BETA SIGNALING", 
                "UV RESPONSE DN", #down, duplicate
                "SPERMATOGENESIS", 
                "REACTIVE OXYGEN SPECIES PATHWAY", 
                "PI3K AKT MTOR SIGNALING", 
                "PEROXISOME", 
                "NOTCH SIGNALING", 
                "KRAS SIGNALING DN", 
                "GLYCOLYSIS", 
                "ESTROGEN RESPONSE EARLY", 
                "CHOLESTEROL HOMEOSTASIS", 
                "BILE ACID METABOLISM", 
                "APICAL SURFACE", 
                "ADIPOGENESIS")

hallmark.EoE_vs_cont.df <- com.EoE_vs_cont_gsea.all.df %>%
  dplyr::filter(category == "Hallmark") %>%
  mutate(comparison = "EoE vs control")
hallmark.iEoE_vs_cont.df <- sub1.iEoE_vs_cont_gsea.all.df %>%
  dplyr::filter(category == "Hallmark") %>%
  mutate(comparison = "iEoE vs control")
hallmark.aEoE_vs_cont.df <- sub2.aEoE_vs_cont_gsea.all.df %>%
  dplyr::filter(category == "Hallmark") %>%
  mutate(comparison = "aEoE vs control")
hallmark.aEoE_vs_iEoE.df <- eoe.aEoE_vs_iEoE_gsea.all.df %>%
  dplyr::filter(category == "Hallmark") %>%
  mutate(comparison = "aEoE vs iEoE")
hallmark.iSEE.df <- isee_gsea.all.df %>%
  dplyr::filter(category == "Hallmark") %>%
  mutate(comparison = "I-SEE score")

hallmark.all.df <- bind_rows(hallmark.EoE_vs_cont.df, hallmark.iEoE_vs_cont.df, hallmark.aEoE_vs_cont.df, hallmark.aEoE_vs_iEoE.df, hallmark.iSEE.df) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  mutate(shortname = if_else(shortname == "INTERFERON GAMMA RESPONSE", "INTERFERON \u03B3 RESPONSE",
                             if_else(shortname == "INTERFERON ALPHA RESPONSE", "INTERFERON \u03B1 RESPONSE",
                                     if_else(shortname == "EPITHELIAL MESENCHYMAL TRANSITION", "EMT", shortname)))) %>%
  mutate(significant = if_else(padj < 0.05, "yes", "no"),
         neglogPadj = -1 * log10(padj),
         comparison = factor(comparison, levels = c("aEoE vs control", "EoE vs control", "iEoE vs control", "aEoE vs iEoE", "I-SEE score"))) %>%
  dplyr::filter(!(shortname %in% notsign_hm))

hallmark.all.df.order <- hallmark.all.df %>%
  group_by(pathway) %>%
  dplyr::summarise(mean_nes = mean(NES))
hallmark.all.df <- hallmark.all.df %>%
  left_join(., hallmark.all.df.order, by = "pathway")

hallmark.all.plt <- ggplot(hallmark.all.df, aes(x=comparison, y=reorder(shortname, mean_nes), color=NES, size=neglogPadj, shape=significant)) +
  geom_point() +
  scale_color_gradient2(low="#247ba0",  mid="white", high="#ff1654", midpoint=0) +
  scale_size_continuous(range = c(0.1, 4)) +
  scale_shape_manual(values = c("yes" = 16, "no" = 1)) +
  xlab(NULL) + ylab(NULL) + ggtitle("Hallmark") +
  guides(
    size = guide_legend(title=expression(-log[10]~P[adj])),
    shape = guide_legend(title=expression(P[adj]~"<"~0.05), override.aes = list(size = 4))) +
  theme_bw() +
  theme(legend.position="right",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.title = element_text(family = "Arial", size = 8, colour = "black", margin = margin(b = 2)),
        legend.text = element_text(family = "Arial", size = 8, colour = "black"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.box.margin = margin(l = -1, unit = "pt"),
        legend.box = "vertical",
        legend.box.spacing = unit(0.25, "cm"),
        legend.spacing.x = unit(0, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.spacing = unit(0.2, "lines"),
        strip.placement = "outside",
        strip.text = element_text(family = "Arial", size = 8, colour = "black", margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black", margin = margin(t = 2, unit = "pt")),
        axis.text.x = element_text(family = "Arial", size=8, vjust = 1, hjust = 1, angle = 30, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_text(family = "Arial", size = 8, colour = "black"),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.01),
        axis.ticks.y = element_line(colour = "black", size = 0.01),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave("GSEA_hallmark_all_comparison_filtered_sort.svg", hallmark.all.plt, device = svglite, height = 4, width = 3.5)
rsvg::rsvg_pdf("GSEA_hallmark_all_comparison_filtered_sort.svg", "GSEA_hallmark_all_comparison_filtered_sort.pdf")
fwrite(hallmark.all.df, "EoE_4comparisons_hallmark.all.csv", quote = T)


#######################Fig. S1G#################################################
c2.EoE_vs_cont.df <- com.EoE_vs_cont_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "EoE vs control") %>%
  arrange(padj) %>%
  dplyr::slice_head(n = 50) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.all.df$shortname, collapse = "|"), negate = T))
c2.iEoE_vs_cont.df <- sub1.iEoE_vs_cont_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "iEoE vs control") %>%
  arrange(padj) %>%
  dplyr::slice_head(n = 50) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.all.df$shortname, collapse = "|"), negate = T))
c2.aEoE_vs_cont.df <- sub2.aEoE_vs_cont_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "aEoE vs control") %>%
  arrange(padj) %>%
  dplyr::slice_head(n = 50) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.all.df$shortname, collapse = "|"), negate = T))
c2.aEoE_vs_iEoE.df <- eoe.aEoE_vs_iEoE_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "aEoE vs iEoE") %>%
  arrange(padj) %>%
  dplyr::slice_head(n = 50) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.all.df$shortname, collapse = "|"), negate = T))
c2.iSEE.df <- isee_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "I-SEE score") %>%
  arrange(padj) %>%
  dplyr::slice_head(n = 50) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.all.df$shortname, collapse = "|"), negate = T))

c2.all.df <- bind_rows(c2.EoE_vs_cont.df, c2.iEoE_vs_cont.df, c2.aEoE_vs_cont.df, c2.aEoE_vs_iEoE.df, c2.iSEE.df) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.all.df$shortname, collapse = "|"), negate = T))

c2.EoE_vs_cont.df.step2 <- com.EoE_vs_cont_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "EoE vs control") %>%
  arrange(padj)
c2.iEoE_vs_cont.df.step2 <- sub1.iEoE_vs_cont_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "iEoE vs control") %>%
  arrange(padj)
c2.aEoE_vs_cont.df.step2 <- sub2.aEoE_vs_cont_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "aEoE vs control") %>%
  arrange(padj)
c2.aEoE_vs_iEoE.df.step2 <- eoe.aEoE_vs_iEoE_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "aEoE vs iEoE") %>%
  arrange(padj)
c2.iSEE.df.step2 <- isee_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "I-SEE score") %>%
  arrange(padj)

filtered_genesets_by_ds <- c("EGFR TKI DRUG TOLERANT CELL DN", 
                             "RHO GTPASE EFFECTORS", 
                             "NRF2 UP", 
                             "CERVICAL CANCER PROLIFERATION CLUSTER", 
                             "INVASIVE BREAST CANCER UP", 
                             "MELANOMA METASTASIS UP", 
                             "EMBRYONIC STEM CELL CORE", 
                             "OLIGODENDROCYTE DIFFERENTIATION UP", 
                             "ADIPOGENESIS 3", 
                             "EARLY T LYMPHOCYTE UP", 
                             "DNA REPLICATION", 
                             "MEIOTIC RECOMBINATION", 
                             "SENESCENCE ASSOCIATED SECRETORY PHENOTYPE SASP", 
                             "EXTRACELLULAR MATRIX ORGANIZATION", 
                             "TRANSCRIPTIONAL REGULATION OF GRANULOPOIESIS", 
                             "MELO BRONCHIAL EPITHELIAL CELLS INFLUENZA A DEL NS1 INFECTION UP", 
                             "SMARCA2 TARGETS UP", 
                             "HDACS DEACETYLATE HISTONES", 
                             "YBX1 TARGETS UP", 
                             "SIRT1 NEGATIVELY REGULATES RRNA EXPRESSION", 
                             "MIR21 TARGETS", 
                             "BOUND BY PML RARA FUSION")
c2.all.df.step2 <- bind_rows(c2.EoE_vs_cont.df.step2, c2.iEoE_vs_cont.df.step2, c2.aEoE_vs_cont.df.step2, c2.aEoE_vs_iEoE.df.step2, c2.iSEE.df.step2) %>%
  dplyr::filter(pathway %in% c2.all.df$pathway) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  mutate(shortname = if_else(shortname == "SENESCENCE ASSOCIATED SECRETORY PHENOTYPE SASP", "SASP",
                             if_else(shortname == "MELO BRONCHIAL EPITHELIAL CELLS INFLUENZA A DEL NS1 INFECTION UP", "EPITHELIAL INFLUENZA A \u0394NS1 INFECTION UP",
                                     if_else(shortname == "EPITHELIAL MESENCHYMAL TRANSITION", "EMT", shortname)))) %>%
  mutate(significant = if_else(padj < 0.05, "yes", "no"),
         neglogPadj = -1 * log10(padj),
         comparison = factor(comparison, levels = c("aEoE vs control", "EoE vs control", "iEoE vs control", "aEoE vs iEoE", "I-SEE score"))) %>%
  dplyr::filter(shortname %in% filtered_genesets_by_ds)


c2.all.df.step2.order <- c2.all.df.step2 %>%
  group_by(pathway) %>%
  dplyr::summarise(mean_nes = mean(NES))
c2.all.df.step2 <- c2.all.df.step2 %>%
  left_join(., c2.all.df.step2.order, by = "pathway")

c2.all.plt <- ggplot(c2.all.df.step2, aes(x=comparison, y=reorder(shortname, mean_nes), color=NES, size=neglogPadj, shape=significant)) +
  geom_point() +
  scale_color_gradient2(low="#247ba0",  mid="white", high="#ff1654", midpoint=0) +
  scale_size_continuous(range = c(0.1, 4)) +
  scale_shape_manual(values = c("yes" = 16, "no" = 1)) +
  xlab(NULL) + ylab(NULL) + ggtitle("C2: curated gene sets") +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 40)) +
  guides(
    size = guide_legend(title=expression(-log[10]~P[adj])),
    shape = guide_legend(title=expression(P[adj]~"<"~0.05), override.aes = list(size = 4))) +
  theme_bw() +
  theme(legend.position="right",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.title = element_text(family = "Arial", size = 8, colour = "black", margin = margin(b = 2)),
        legend.text = element_text(family = "Arial", size = 8, colour = "black"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.box.margin = margin(l = -1, unit = "pt"),
        legend.box = "vertical",
        legend.box.spacing = unit(0.25, "cm"),
        legend.spacing.x = unit(0, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.spacing = unit(0.2, "lines"),
        strip.placement = "outside",
        strip.text = element_text(family = "Arial", size = 8, colour = "black", margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=8, colour = "black", margin = margin(t = 2, unit = "pt")),
        axis.text.x = element_text(family = "Arial", size=8, vjust = 1, hjust = 1, angle = 30, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_text(family = "Arial", size = 8, colour = "black"),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.01),
        axis.ticks.y = element_line(colour = "black", size = 0.01),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave("GSEA_C2_all_comparison_filtered_sort.svg", c2.all.plt, device = svglite, height =3.5, width = 4)
rsvg::rsvg_pdf("GSEA_C2_all_comparison_filtered_sort.svg", "GSEA_C2_all_comparison_filtered_sort.pdf")
fwrite(c2.all.df.step2, "EoE_4comparisons_c2_filtered.all.csv", quote = T)


#######################Fig. S1I#################################################
isee.dd.cor.df <- metaData.eoe %>%
  mutate(Duration_of_disease = if_else(DISEASE_TIME == "Less than 6 months", "<= 12 mos.", 
                                       if_else(DISEASE_TIME == "6 to 12 months", "<= 12 mos.", 
                                               if_else(DISEASE_TIME == "13 to 24 months", "> 12 mos. & <= 24 mos.", "> 24 mos.")))) %>%
  mutate(Duration_of_disease = factor(Duration_of_disease, levels = c("<= 12 mos.", "> 12 mos. & <= 24 mos.", "> 24 mos.")))
desc_stats <- isee.dd.cor.df %>%
  group_by(Duration_of_disease) %>%
  summarise(
    n = n(),
    mean = mean(ISEESCORE, na.rm = TRUE),
    sd = sd(ISEESCORE, na.rm = TRUE),
    median = median(ISEESCORE, na.rm = TRUE),
    Q1 = quantile(ISEESCORE, 0.25, na.rm = TRUE),
    Q3 = quantile(ISEESCORE, 0.75, na.rm = TRUE),
    min = min(ISEESCORE, na.rm = TRUE),
    max = max(ISEESCORE, na.rm = TRUE)
  )

kruskal_test <- kruskal.test(ISEESCORE ~ Duration_of_disease, data = isee.dd.cor.df)
#print(kruskal_test)

isee.dd.cor.plt <- isee.dd.cor.df %>%
  ggplot(aes(x = Duration_of_disease, y = ISEESCORE, fill = Duration_of_disease)) +
  geom_boxplot(width = 0.6, alpha = 0.6, outliers.shape = NA, outliers = F) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1, color = "black") +
  xlab("Duration of disease") + ylab("I-SEE score") +
  labs(
    title = "I-SEE Scores ~ Disease Duration",
    subtitle = paste0("Kruskal-Wallis test: p = ", format.pval(kruskal_test$p.value, digits = 3)),
    x = "Duration of disease",
    y = "I-SEE score"
  ) +
  scale_fill_manual(values = c("#00a6fb", "#0582ca", "#003554")) +
  theme_bw() +
  theme(legend.position= "none",
        plot.margin = unit(c(0, 0.2, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        legend.text = element_text(family = "Arial", size = 6),
        panel.border=element_blank(),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(family = "Arial", size = 6, colour = "black", angle = 0),
        plot.title = element_text(family = "Arial", hjust = 0.5, size=6, colour = "black"),
        plot.subtitle = element_text(family = "Arial", hjust = 0, size=6, colour = "black"),
        axis.text.x = element_text(family = "Arial", size=6, colour = "black", angle = 30, vjust = 1, hjust = 1),
        axis.text.y = element_text(family = "Arial", size=6, colour = "black"),
        axis.title.x = element_text(family = "Arial", size = 6, colour = "black"),
        axis.title.y = element_text(family = "Arial", size = 6, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.1),
        axis.ticks.y = element_line(colour = "black", size = 0.1),
        axis.line = element_line(colour = "black", size = 0.1))


ggsave("Girish_isee_durationdisease_corplot.svg", isee.dd.cor.plt, height = 2, width = 3, device = svglite)
rsvg::rsvg_pdf("Girish_isee_durationdisease_corplot.svg", "Girish_isee_durationdisease_corplot.pdf")



#######################Fig. S1F#################################################
vali.metaData.raw <- read_excel("sample_table_all.xlsx", sheet = "sample_table")
vali.exclude_info <- read_excel("sample_table_all.xlsx", sheet = "excluded")
vali.counttable.raw <- read_excel("limma_comp1.xlsx", sheet = "Sheet 1")

vali.metaData.eoe <- vali.metaData.raw %>%
  mutate(Dataset = factor(Dataset),
         Gender = factor(Gender, levels = c("Female", "Male")),
         AgeGroup = factor(AgeGroup, levels = c("Peds", "Adults")),
         DiseaseStatus = factor(DiseaseStatus, levels = c("Control", "Disease"))) %>%
  column_to_rownames("SimpleID")
rownames(vali.metaData.raw) <- data.frame(vali.metaData.raw)$SimpleID

vali.counttable.eoe <- vali.counttable.raw %>%
  dplyr::select(all_of(c("symbol", vali.metaData.raw$SimpleID))) %>%
  column_to_rownames("symbol")

#vali peds
vali.peds.metaData.eoe <- vali.metaData.eoe %>%
  rownames_to_column("SimpleID") %>%
  dplyr::filter(AgeGroup == "Peds") %>%
  mutate(Age = as.numeric(Age),
         Dataset = droplevels(Dataset)) %>%
  column_to_rownames("SimpleID")

vali.peds.counttable.eoe <- vali.counttable.raw %>%
  dplyr::select(all_of(c("symbol", rownames(vali.peds.metaData.eoe)))) %>%
  column_to_rownames("symbol")

#EoE vs Ctrl in peds

ddsHTseq.vali.peds <- DESeqDataSetFromMatrix( countData = vali.peds.counttable.eoe,
                                              colData = vali.peds.metaData.eoe,
                                              design = ~ 1)
ddsHTseq.vali.peds <- ddsHTseq.vali.peds[rowSums(DESeq2::counts(ddsHTseq.vali.peds) > 2) > 4, ]

design(ddsHTseq.vali.peds) <- ~ Dataset + Gender + Age + DiseaseStatus
# Calculate size factor
ddsHTseq.vali.peds <- estimateSizeFactors(ddsHTseq.vali.peds)

# Run the DEG analysis
dds.vali.peds <- DESeq(ddsHTseq.vali.peds, parallel = F, betaPrior=FALSE)
#rld.vali <- rlogTransformation(dds.vali.peds, blind=F)
vsd.vali.peds <- varianceStabilizingTransformation(dds.vali.peds, blind=F)

#rld.raw <- rlogTransformation(dds.raw, blind=F)


pca_plt1.peds <- plotPCA(vsd.vali.peds, intgroup=c("Dataset"), returnData=F)
pca_plt3.peds <- plotPCA(vsd.vali.peds, intgroup=c("AgeGroup"), returnData=F)
pca_plt4.peds <- plotPCA(vsd.vali.peds, intgroup=c("DiseaseStatus"), returnData=F)

pdf("Girish_Saliva_PCA_peds_v2_241111.pdf", width = 9, height = 9, pointsize = 1, onefile=T)
(pca_plt1) /
  (pca_plt3 | pca_plt4)
dev.off()


resultsNames(dds.vali.peds)

#eoe vs control
Res.vali.peds.eoe_vs_ctrl.all <- results(dds.vali.peds, name="DiseaseStatus_Disease_vs_Control", lfcThreshold = lfcThreshold)
Res.vali.peds.eoe_vs_ctrl <- ResFiltered(Res.vali.peds.eoe_vs_ctrl.all, padj_cutoff = 0.05)
Res.vali.peds.eoe_vs_ctrl_df <- as.data.frame(Res.vali.peds.eoe_vs_ctrl) %>%
  rownames_to_column("GENE")

Res.vali.peds.eoe_vs_ctrl.rnk <- data.frame(Res.vali.peds.eoe_vs_ctrl.all)[,"stat", drop = F]
Res.vali.peds.eoe_vs_ctrl.rnk <- Res.vali.peds.eoe_vs_ctrl.rnk[order(-Res.vali.peds.eoe_vs_ctrl.rnk$stat),,drop = F]
Res.vali.peds.eoe_vs_ctrl.rnk <- as.data.frame(Res.vali.peds.eoe_vs_ctrl.rnk)

Res.vali.peds.eoe_vs_ctrl.all_df <- data.frame(Res.vali.peds.eoe_vs_ctrl.all) %>%
  rownames_to_column("GENE") %>%
  arrange(padj)

vali.peds.picked.genes <- c("TSPAN12", "FLG", "KRTAP3-2", "MT1G", "MT1H", "ALOX12", "CDA", "ACER1", "CES1", "HCG22",
                            "DSG1", "CRISP3", "GYS2", "EPGN", "SPINK7", "APOBEC3A", "RARB", "CAPN14", "MSLN", "IL17RB",
                            "ATP13A5", "CDH26", "NTRK1", "GLDC", "SYNPO", "ALOX15", "SLC9A3", "PTCHD4", "PMCH", "CCL26",
                            "POSTN", "LRRC31", "TMEM71", "BCL2L15", "TNFAIP6", "CTSC", "EPPK1", "IL1RL1", "SIGLEC6", "TGM6", "BMPR1B", "GATA3")

meta.vali.peds <- vali.peds.metaData.eoe[,c("Dataset", "Gender", "Age", "DiseaseStatus")]
meta.vali.peds <- data.frame(meta.vali.peds) %>%
  mutate_if(is.factor, as.character)

vali.peds.genes <- Res.vali.peds.eoe_vs_ctrl_df$GENE
vali.peds.mat <- data.frame(assay(vsd.vali.peds))
tmp.mtx <- vali.peds.mat[which(rownames(vali.peds.mat) %in% vali.peds.genes),]
tmp.meta <- meta.vali.peds
tmp.mtx <- tmp.mtx[,which(colnames(tmp.mtx) %in% rownames(tmp.meta))]
tmp.t.scale <- scale(t(tmp.mtx), center = T, scale = T)
tmp.RM <- as.data.frame(rowMeans(tmp.t.scale))
colnames(tmp.RM) <- "rowMeans"
tmp.all <- merge(tmp.meta, tmp.t.scale, by = "row.names")
tmp.all <- merge(tmp.RM,tmp.all,by.x= "row.names",by.y= "Row.names")
rownames(tmp.all) <- tmp.all$Row.names
tmp.all <- tmp.all[,-1]
tmp.all$DiseaseStatus <- factor(tmp.all$DiseaseStatus, levels = c("Control", "Disease"))
tmp.all <- tmp.all[order(tmp.all$DiseaseStatus, tmp.all$rowMeans),]
tmp.all <- tmp.all[ , colSums(is.na(tmp.all)) == 0]

tmp.anno <- tmp.all[,c("Dataset", "Gender", "Age", "DiseaseStatus"), drop = F]
tmp.exp <- data.frame(t(tmp.all[,-c(1:5)]))
tmp.exp <- tmp.exp[order(match(rownames(tmp.exp), vali.peds.genes)), , drop = FALSE]

tmp.dend = hclust(as.dist(1 - cor(t(tmp.exp))))
tmp.dend2 = hclust(as.dist(1 - cor(tmp.exp)))


anno1 <- HeatmapAnnotation(df = tmp.anno[,c("DiseaseStatus", "Dataset", "Gender"), drop = F],
                           show_legend = T,
                           na_col = "grey",
                           which = "column",
                           #gap = unit(c(0.5,0.5),"mm"),
                           show_annotation_name = T,
                           annotation_name_gp = gpar(fontsize = 6, family = "Arial"),
                           annotation_name_side="right",
                           annotation_height = unit.c(unit(rep(0.2, 3), "cm")),
                           #anno_block(groups = brewer.pal(8, "Set2"))
                           #col = list(groups=brewer.pal(8, "Set2"))
                           col = list(DiseaseStatus = c("Control" = "#2b9348", "Disease" = "#f94144"),
                                      Dataset = c("Hiremath" = "#e07a5f", "Wheeler" = "#3d405b", "Sherrill" = "#81b29a", "Menard-Katcher" = "#f2cc8f"),
                                      Gender=c("Female" = "#a3b18a", "Male" = "#588157")
                           ),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6, family = "Arial"),
                             labels_gp = gpar(fontsize = 6, family = "Arial")
                           )
)
anno2 <- HeatmapAnnotation(show_legend = c("Age" = FALSE),
                           annotation_name_gp = gpar(fontsize = 6, family = "Arial"),
                           annotation_height = unit.c(unit(rep(0.8, 1), "cm")),
                           annotation_legend_param = list(
                             title_gp = gpar(fontsize = 6, family = "Arial"),
                             labels_gp = gpar(fontsize = 6, family = "Arial")
                           ),
                           Age = anno_lines(tmp.anno$Age,
                                            ylim = c(1, 18),
                                            gp = gpar(lwd = 1, col = "gray50"),
                                            axis_param = list(
                                              side = "left",
                                              at = c(5, 10, 15),
                                              labels = c(5, 10, 15)
                                            )))

vali.peds.de.genes.anno.map <- c(anno1, anno2)
breaks <- seq(min(tmp.exp), max(tmp.exp), length.out = 100)
colors <- viridis(length(breaks), direction = -1)
col_fun <- colorRamp2(breaks, colors)

avali.peds_mean <- rowMeans(tmp.exp[vali.peds.picked.genes, colnames(tmp.exp) %in% rownames(tmp.anno)[tmp.anno$DiseaseStatus == "Disease"], drop = FALSE])
ivali.peds_mean <- rowMeans(tmp.exp[vali.peds.picked.genes, colnames(tmp.exp) %in% rownames(tmp.anno)[tmp.anno$DiseaseStatus == "Control"], drop = FALSE])

# Determine direction
direction <- ifelse(avali.peds_mean > ivali.peds_mean, "#f94144", "#2b9348")
names(direction) <- vali.peds.picked.genes

all_labels <- tmp.dend$labels
names(all_labels) <- as.character(1:length(all_labels))

all_orders <- tmp.dend$order
order_labels <- all_labels[all_orders]

picked_gene_labels <- order_labels[order_labels %in% vali.peds.picked.genes]
label_colors <- direction[picked_gene_labels]

picked_gene_pos <- as.numeric(names(picked_gene_labels))


ha.map <- rowAnnotation(foo = anno_mark(at = picked_gene_pos,
                                        labels = picked_gene_labels,
                                        labels_gp = gpar(col = label_colors, fontface = "plain", fontsize = 6, family = "Arial")))
#col_fun <- colorRamp2(c(min(tmp.exp), max(tmp.exp)), viridis(256))
vali.peds.de.genes.exp.map <- Heatmap(as.matrix(tmp.exp),
                                      name = "z-score",
                                      col =  colorRamp2(c(-3, 0, 3), c("#35a7ff", "white", "#ff5964")),
                                      #col =  colorRamp2(c(-3, 0, 3), c("#247ba0", "white", "#ff1654")),
                                      #col = col_fun,
                                      #width = unit(8, "cm"),
                                      show_column_names = F,
                                      column_names_side = "bottom",
                                      column_names_gp = gpar(fontsize = 6, family = "Arial"),
                                      show_row_names = F,
                                      row_names_side = "right",
                                      cluster_rows = tmp.dend,
                                      show_row_dend = F,
                                      row_names_gp = gpar(fontsize = 6, family = "Arial"),
                                      row_dend_side = "left",
                                      cluster_columns = F,
                                      show_column_dend = T,
                                      column_dend_side="bottom",
                                      right_annotation = ha.map,
                                      #split =2,
                                      top_annotation = vali.peds.de.genes.anno.map,
                                      heatmap_legend_param = list(
                                        direction = "vertical",
                                        title_gp = gpar(fontsize = 6, family = "Arial"),
                                        labels_gp = gpar(fontsize = 6, family = "Arial")
                                      )
)

draw(vali.peds.de.genes.exp.map, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")

CairoPDF(file=paste("Validation.peds", "DEgenes", "EoE_vs_ctrl", "pdf", sep = "."), width = 4, height = 5.5, pointsize = 8, onefile=T)
draw(vali.peds.de.genes.exp.map, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

#######################Fig. S1H#################################################
gene_venn_lst <- list()
gene_venn_lst[["EoE vs control"]] <- Res.com.EoE_vs_cont_df$GENE
gene_venn_lst[["aEoE vs iEoE"]] <- Res.eoe.aEoE_vs_iEoE_df$GENE
gene_venn_lst[["Jacobse et al., peds"]] <- Res.vali.peds.eoe_vs_ctrl_df$GENE
#gene_venn_lst[["aEoE_vs_ctrl"]] <- Res.sub2.aEoE_vs_cont_df$GENE

venn_plt <- ggvenn(gene_venn_lst,
                   stroke_size = 0.1,
                   set_name_size = 3,
                   text_size = 3,
                   show_percentage = F,
                   fill_color = c("#f28482", "#84a59d", "#f6bd60"),
                   auto_scale = F) + ggtitle("DE genes") + theme(plot.title = element_text(hjust = 0.5, size = 8, family = "Arial"), text = element_text(family = "Arial", size = 8),)

ggsave("DEG_validation_venn.svg", venn_plt, height = 3, width = 3, device = svglite)
rsvg::rsvg_pdf("DEG_validation_venn.svg", "DEG_validation_venn.pdf")


