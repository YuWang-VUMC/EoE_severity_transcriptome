require(ggplot2)
require(RColorBrewer)
require(reshape2)
require(formattable)
require(BayesPrism)
require(Scissor)
require(monocle3)
require(DT)
require(rms)
require(edgeR)
require(DESeq2)
require(fgsea)
require(clusterProfiler)
require(org.Hs.eg.db)
require(viridis)
require(htmlTable)
require(tidyverse)
require(stImage)
require(SpatialPCA)
require(BayesSpace)
require(patchwork)
require(data.table)
require(reticulate)
require(tensorflow)
require(rstatix)
require(ggvenn)
require(ggpubr)
require(keras)
require(Seurat)
require(spacexr)
require(biomaRt)
require(Matrix)
require(stringr)
require(Matrix)
require(scales)
require(Cairo)
require(gridExtra)
require(UpSetR)


rootdir <- "./"
wrkdir <- paste0(rootdir, "/Fig3_S2")
dir.create(wrkdir, showWarnings = FALSE, recursive = TRUE)
setwd(wrkdir)

source(file.path(rootdir, "fun.R"))
OrgDB = "org.Hs.eg.db"
species = "Hs"

metaData.raw <- fread(file="Girish.metaData.raw_241111.tsv")
counttable.raw <- fread(file="Girish.counttable.raw_241111.tsv")
ref_rds <- readRDS("Rochman_2022_major.rds")
epi_rds <- readRDS("Rochman_2022_epi.rds")

metaData.eoe <- metaData.raw %>%
  dplyr::filter(EoEGROUP == "EoE")

counttable.eoe <- counttable.raw[,metaData.eoe$ID]
mtx.eoe <- as.matrix(counttable.eoe)
ISEESCORE <- as.matrix(metaData.eoe[,"ISEESCORE", drop = F])

# Run Scissor to get the informative cells 
reprocess_ref <- Seurat_preprocessing(ref_rds@assays$RNA$counts, verbose = F)
infos1 <- Scissor_custom(mtx.eoe, reprocess_ref, ISEESCORE, 
                         assay = "RNA", alpha = NULL, cutoff = 0.1, 
                         tag = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 22, 23, 24), 
                         family = "gaussian", Save_file = 'Scissor_ISEESCORE.RData')
saveRDS(infos1, "infos1.rds")
infos2 <- Scissor_custom(mtx.eoe, reprocess_ref, ISEESCORE, 
                         assay = "RNA", alpha = 0.05, cutoff = 0.1, 
                         tag = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 22, 23, 24), 
                         family = "gaussian", 
                         Load_file = "Scissor_ISEESCORE.RData")

load("Scissor_ISEESCORE.RData")


# calculate the naive coefficients of cells and ISEESCORE

cell_coef_lst <- list()
if(identical(rownames(ISEESCORE), rownames(X))){
  cell_isee_coef <- cbind(ISEESCORE, X)
  for(i in 1:ncol(X)){
    barcode = colnames(X)[i]
    tmp.mtx = data.frame(cell_isee_coef[,c("ISEESCORE", barcode)])
    tmp.res <- do_association(barcode, tmp.mtx, "ISEESCORE", covariants = NULL)
    names(tmp.res) <- c("pvalue", "coefficient", "se")
    cell_coef_lst[[barcode]] <- tmp.res
  }
}

cell_coef.df <- bind_rows(cell_coef_lst)
cell_coef.df$barcode <- colnames(X)
cell_coef.df$scissor <- ifelse(cell_coef.df$barcode %in% infos2$Scissor_pos, "pos.",
                               ifelse(cell_coef.df$barcode %in% infos2$Scissor_neg, "neg.", "N.S."))
cell_coef.df$scissor_coef <- infos2$Coefs

saveRDS(cell_coef.df, "cell_coef.df.rds")
#Reliability significance test
numbers <- length(infos1$Scissor_pos) + length(infos1$Scissor_neg)
result1 <- reliability.test(X, Y, network, alpha = 0.05, family = "gaussian", cell_num = numbers, n = 100, nfold = 10)
#> result1 <- reliability.test(X, Y, network, alpha = 0.05, family = "gaussian", cell_num = numbers, n = 100, nfold = 10)
#[1] "|**************************************************|"
#[1] "Perform cross-validation on X with true label"
#Finished!
#[1] "|**************************************************|"
#[1] "Perform cross-validation on X with permutated label"
#Finished!
#[1] "Test statistic = 79.508"
#[1] "Reliability significance test p = 0.650"
#Cell level evaluations
saveRDS(result1, "result1.rds")
evaluate_summary <- evaluate.cell('Scissor_ISEESCORE.RData', infos1, FDR = 0.05, bootstrap_n = 100)
saveRDS(evaluate_summary, "evaluate_summary.rds")

Scissor_select <- rep("N.S.", ncol(ref_rds))
names(Scissor_select) <- colnames(ref_rds)
Scissor_select[infos1$Scissor_pos] <- "pos."
Scissor_select[infos1$Scissor_neg] <- "neg."


ref_rds <- AddMetaData(ref_rds, metadata = Scissor_select, col.name = "scissor")
sci_sel_epi <- Scissor_select[intersect(names(Scissor_select), Cells(epi_rds))]
epi_rds <- AddMetaData(epi_rds, metadata = sci_sel_epi, col.name = "scissor_epi")
sci.ref.plt <- DimPlot(ref_rds, reduction = 'umap', group.by = 'scissor', cols = c('#99999980','#d9042980','#072ac880'), pt.size = 1.2, order = c("neg.", "pos.", "N.S.")) + ggtitle("") + custom_theme()
sci.epi.plt <- DimPlot(epi_rds, reduction = 'umap', group.by = 'scissor_epi', cols = c('#99999980','#d9042980','#072ac880'), pt.size = 1.2, order = c("neg.", "pos.", "N.S.")) +  ggtitle("") + custom_theme()

#######################Fig. 4A, B###############################################
sci_umap_plt <- patchwork::wrap_plots(list(sci.ref.plt, sci.epi.plt),ncol=2) +
  plot_layout(guides = "collect") &  # Collect legends
  theme(legend.position = "right") &
  scale_color_manual(labels = c("neg." = "Scissor neg.", "pos." = "Scissor pos.", "N.S." = "N.S."), 
                     values = c("neg." = "#072ac880", "pos." = "#d9042980", "N.S." = "#99999980"))

ggsave("sci_umap_plt.pdf", sci_umap_plt, width = 6, height = 2.8, device = pdf)


scissor.meta <- epi_rds@meta.data %>%
  rownames_to_column("barcode") %>%
  left_join(., cell_coef.df, by = "barcode") %>%
  mutate(scissor = if_else(scissor %in% c("neg.", "pos."), scissor_epi, 
                           if_else(coefficient < 0, "N.S. neg.", "N.S. pos.")))
rownames(scissor.meta) <- scissor.meta$barcode
epi_rds@meta.data <- scissor.meta

#######################Fig. 4D##################################################
coef_lin_sci.p <- ggplot(cell_coef.df, aes(x=coefficient, y=scissor_coef, color = scissor))+
  geom_point(aes(color = scissor), alpha=0.5) + 
  scale_color_manual(values=c("#999999", "#072ac8", "#d90429"))+
  scale_fill_manual(values=c("#999999", "#072ac8", "#d90429"))+
  xlab(expression(beta["linear regression"])) +
  ylab(expression(beta["Scissor"])) +
  ggtitle("") +
  custom_theme()

ggsave("sci_scissor_lin_coef.pdf", coef_lin_sci.p, width = 2, height = 2.8, device = pdf)


#######################Fig. S3A#################################################
# define subsets for comparison
#1)	Sessor pos
#2)	Sessor neg
#3)	All the other cells > mean(pos) -2SD would be treated as potential pos cells and be excluded
#4)	All the other cells < mean(neg)+2SD would be treated as potential neg cells and be excluded
#5)	Calculate NS.pos and NS.neg separately and remove overlapped cells
#a.	Remove NS.pos cells < mean(NS.neg)+2SD
#b.	Remove NS.neg cells > mean(NS.pos)-2SD
#6)	We also filter sessor pos and sessor neg based on NS.pos and NS.neg distributions too.
sci.pos.coef <- scissor.meta$coefficient[scissor.meta$scissor == "pos."]
sci.pos.coef.cutoff <- mean(sci.pos.coef) - 3 * sd(sci.pos.coef)
sci.neg.coef <- scissor.meta$coefficient[scissor.meta$scissor == "neg."]
sci.neg.coef.cutoff <- mean(sci.neg.coef) + 3 * sd(sci.neg.coef)
ns.pos.coef <- scissor.meta$coefficient[scissor.meta$scissor == "N.S. pos."]
ns.pos.coef.cutoff <- min(mean(ns.pos.coef) - 3 * sd(ns.pos.coef), 0)
ns.neg.coef <- scissor.meta$coefficient[scissor.meta$scissor == "N.S. neg."]
ns.neg.coef.cutoff <- max(mean(ns.neg.coef) + 3 * sd(ns.neg.coef), 0)

scissor.meta$final_group <- scissor.meta$scissor
scissor.meta$final_group <- ifelse(scissor.meta$coefficient >= sci.pos.coef.cutoff & scissor.meta$scissor != "pos.", "poten. pos.",
                                   ifelse(scissor.meta$coefficient <= sci.neg.coef.cutoff & scissor.meta$scissor != "neg.", "poten. neg.", scissor.meta$scissor))
scissor.meta$final_group <- ifelse(scissor.meta$final_group == "neg.", "Scissor neg.", 
                                   ifelse(scissor.meta$final_group == "pos.", "Scissor pos.", scissor.meta$final_group))
scissor.meta$final_group <- factor(scissor.meta$final_group, levels = c("N.S. neg.", "poten. neg.", "Scissor neg.", "N.S. pos.", "poten. pos.", "Scissor pos."))
scissor.meta <- scissor.meta %>%
  mutate(group = fct_recode(group, "control" = "Normal", "iEoE" = "Remiss", "aEoE" = "Active")) %>%
  mutate(group = factor(group, levels = c("control", "iEoE", "aEoE")))
epi_rds$final_group <- scissor.meta$final_group


grp_coef_final.mu <- scissor.meta %>%
  group_by(group, epi_subtype, final_group) %>%
  dplyr::summarise(mean = mean(coefficient))


grp_coef.p.final <- ggplot(scissor.meta, aes(x=coefficient, color = final_group, fill = final_group)) + 
  geom_histogram(aes(y=..density..), position="dodge", alpha=0.5, bins=50)+
  geom_density(aes(color = final_group), alpha=0.3)+
  geom_vline(data=grp_coef_final.mu, aes(xintercept=mean, color=final_group),
             linetype="dashed")+
  scale_color_manual(values=c("#8ecae6", "#00a6ed", "#072ac8", "#f9c74f", "#f6511d", "#d90429"))+
  scale_fill_manual(values=c("#8ecae6", "#00a6ed", "#072ac8", "#f9c74f", "#f6511d", "#d90429"))+
  facet_grid(group ~ epi_subtype, scales = "fixed") +
  coord_cartesian(xlim = c(-30, 30)) + 
  ggtitle("") +
  theme_bw3() + 
  theme(legend.position = "none")

ggsave("group_epi_subtype_linear_coef_with_ISEESCORE_final_group.pdf", grp_coef.p.final, width = 5.5, height = 4)

#######################Fig. S3B#################################################
cnt.p.final <- scissor.meta %>%
  group_by(group, epi_subtype, final_group) %>%
  dplyr::summarise(n = n(), .groups = 'drop') %>%
  tidyr::complete(group, epi_subtype, final_group, fill = list(n = 0)) %>%
  ggplot(., aes(x = epi_subtype, y=n, color = final_group, fill = final_group)) + 
  geom_bar(stat="identity", alpha=0.5)+
  scale_color_manual(values=c("#8ecae6", "#00a6ed", "#072ac8", "#f9c74f", "#f6511d", "#d90429"))+
  scale_fill_manual(values=c("#8ecae6", "#00a6ed", "#072ac8", "#f9c74f", "#f6511d", "#d90429"))+
  geom_text(aes(label=n, color = final_group), position = position_stack(vjust = 1.2), size = 2) + 
  facet_wrap(~ group, ncol = 3, scales = "fixed") +
  ylim(0, 8200) +
  xlab("") + ylab("cell numbers") + labs(fill='final_group', color='final_group') +
  ggtitle("") +
  theme_bw3() + 
  theme(plot.title = element_text(hjust = 0.5, colour = "black"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

ggsave("scissor_count_final_group.pdf", cnt.p.final, width = 6, height = 4)


#######################Fig. 4C##################################################
sci_rds <- subset(epi_rds, cells = c(infos1$Scissor_pos, infos1$Scissor_neg))
DefaultAssay(sci_rds) <- "RNA"
sci_rds <- NormalizeData(sci_rds)
sci_rds$scissor_epi <- factor(sci_rds$scissor_epi, levels = c("neg.", "pos."))
Idents(sci_rds) <- sci_rds$scissor_epi

sci_de_genes <- FindMarkers(sci_rds, ident.1 = "pos.", ident.2 = "neg.", 
                            assay = "RNA", latent.vars = "orig.ident",
                            min.pct = 0.25, logfc.threshold = 0.25, test.use = "MAST")
sci_rds@misc$sci_de_genes <- sci_de_genes

sci_de_genes <- sci_de_genes[order(sci_de_genes$avg_log2FC),]
sci_de_genes.rnk <- sci_de_genes[,"avg_log2FC"]
names(sci_de_genes.rnk) <- rownames(sci_de_genes)
sci_de_genes.sign <- sci_de_genes %>%
  dplyr::filter(p_val_adj < 0.05) 
write.csv(sci_de_genes.sign, "sci_de_genes.sign.csv", quote = F)
sci_rds <- ScaleData(sci_rds, features = rownames(sci_rds@assays$RNA@counts))

sci_rds@meta.data <- dplyr::rename(sci_rds@meta.data, barcode_meta = barcode)
sci_rds$Group <- fct_recode(sci_rds$Group, "control" = "Normal", "iEoE" = "Remiss", "aEoE" = "Active")
sci_rds$Group <- factor(sci_rds$Group, levels = c("control", "iEoE", "aEoE"))
sci_rds$Epithelial <- sci_rds$epi_subtype
sci_rds$Epithelial <- factor(sci_rds$Epithelial, levels = c("Quiescent", "Proliferating", "Trans1", "Trans2", "Differentiated"))
sci_rds$Scissor <- fct_recode(sci_rds$scissor_epi, "Scissor neg." = "neg.", "Scissor pos." = "pos.")
sci_rds$Scissor <- factor(sci_rds$Scissor, levels = c("Scissor neg.", "Scissor pos."))
custom_colors <- list(
  Scissor = c("Scissor neg." = "#072ac8", "Scissor pos." = "#d90429"), 
  Group = c("control" = "#2b9348", "iEoE" = "#f9c74f", "aEoE" = "#f94144"),
  Epithelial = c("Quiescent" = "#ff595e", "Proliferating" = "#ffca3a", "Trans1" = "#8ac926", "Trans2" = "#1982c4", "Differentiated" = "#6a4c93"))

sci_pos_vs_neg_de.p <- Scillus::plot_heatmap(dataset = sci_rds, 
                                             markers = rownames(sci_de_genes.sign),
                                             sort_var = c("Scissor","Group"),
                                             anno_var = c("Scissor","Group","Epithelial"),
                                             anno_colors = custom_colors,
                                             hm_limit = c(-2,0,2),
                                             hm_colors = c("#440154", "#21908C", "#FDE725"),
                                             row_font_size = 0.1)

CairoPDF("scissor_pos_vs_neg_DE.pdf", width = 5, height = 4)
draw(sci_pos_vs_neg_de.p)
dev.off()


#######################Fig. S3C#################################################
tmp.df <- epi_rds@meta.data %>%
  dplyr::filter(final_group == "pos." & group == "Active") %>%
  mutate(orig.ident = as.character(orig.ident), 
         patient = gsub("run\\d+\\:", "", orig.ident)) %>%
  dplyr::select(patient, group, final_group, epi_subtype) %>%
  group_by(patient, epi_subtype) %>%
  dplyr::summarise(n()) %>%
  mutate(perc = `n()` / 1494)
tmp<-table(tmp.df$epi_subtype, tmp.df$patient)
tmp2<-prop.table(tmp,margin = 1)
tmp3<-prop.table(tmp,margin = 2)

p.sample <- tmp.df %>%
  ggplot(., aes(x = epi_subtype, y = perc, fill = patient)) +
  geom_col(position = position_dodge()) +
  theme_bw3() +
  scale_fill_brewer(palette="Dark2") +
  guides(shape = guide_legend(override.aes = list(size = 0.5)),
         color = guide_legend(override.aes = list(size = 0.5))) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        legend.title = element_text( size=8), 
        legend.text=element_text(size=8),
        legend.position = "right") +
  labs(x = NULL, y = "proportion")

ggsave(filename = "scissor_pos_active_subtypes_proportion_barplot.pdf", plot = p.sample, device = "pdf", width = 4, height = 2, units = "in")


# Pseudobulk DE analysis
foldChange <- 1.5
cutoff <- 0.2
percentage <- 0.5
DefaultAssay(epi_rds) <- "RNA"
epi_rds$patient <- gsub("run\\d+\\:", "", as.character(epi_rds$orig.ident))
#options(Seurat.object.assay.version = "v5")
pb.de.p.lst <- list()
pb.de.t.lst <- list()
pb.de.all.t.lst <- list()
pb.kegg.p.lst <- list()
pb.kegg.t.lst <- list()
pb.gsea.p.lst <- list()
pb.gsea.t.lst <- list()

for(i in 1:length(grps)){
  grp <- grps[i]
  #print(grp)
  cat(paste0("\n\n## ", grp, "\n\n"))
  for(j in 1:length(epi_sts)){
    epi_st <- epi_sts[j]
    #print(epi_st)
    cat(paste0("\n\n### ", epi_st, "\n\n"))
    id <- paste0(grp, "_", epi_st)
    pb.de.p.lst[[id]] <- NULL
    pb.de.t.lst[[id]] <- NULL
    pb.kegg.p.lst[[id]] <- NULL
    pb.kegg.t.lst[[id]] <- NULL
    pb.gsea.p.lst[[id]] <- NULL
    pb.gsea.t.lst[[id]] <- NULL
    pb_rds <- subset(epi_rds, subset = group == grp & epi_subtype == epi_st & final_group %in% c("pos.", "N.S. pos."))
    if(all(table(pb_rds$final_group)[c("N.S. pos.", "pos.")] > 2)) {
      pb_pos_rds <- subset(pb_rds, subset = final_group == "pos.")
      pb_pos_mtx <- pb_pos_rds@assays$RNA$counts
      pb_pos_mtx.high <- pb_pos_mtx[rowSums(pb_pos_mtx >= 2) > percentage * ncol(pb_pos_mtx),]
      pb_pos_mtx.high.genes <- rownames(pb_pos_mtx.high)
      patients <- unique(pb_pos_rds$patient)
      if(length(patients) >= 3){
        pb_pat_lst <- list()
        for(k in 1:length(patients)){
          pat <- patients[k]
          pat_rds <- subset(pb_rds, patient == pat)
          pb_agg_rds <- AggregateExpression(
            pat_rds,
            assays = "RNA",
            return.seurat = T,
            group.by = "final_group"
          )
          pb_agg_rds <- RenameCells(pb_agg_rds, new.names = paste0(Cells(pb_agg_rds), "_", pat))
          pb_agg_rds$patient <- pat
          pb_pat_lst[[pat]] <- pb_agg_rds
        }
        
        pb_all_obj <- merge(x = pb_pat_lst[[1]], y = pb_pat_lst[c(2:length(pb_pat_lst))])
        pb_all_obj <- NormalizeData(pb_all_obj)
        pb_all_obj <- ScaleData(pb_all_obj)
        
        pb_all_obj <- JoinLayers(pb_all_obj)
        pb_all_mtx <- data.frame(pb_all_obj@assays$RNA$counts, check.rows = F, check.names = F)
        pb_all_meta <- data.frame(pb_all_obj@meta.data)
        pb_all_meta.2 <- pb_all_meta %>%
          dplyr::filter(final_group %in% c("pos.", "N.S. pos.")) %>%
          mutate(final_group = factor(final_group, levels = c("N.S. pos.", "pos.")))
        pb_all_mtx.2 <- pb_all_mtx[,colnames(pb_all_mtx) %in% rownames(pb_all_meta.2)]
        
        ddsHTseq.core <- DESeqDataSetFromMatrix( countData = pb_all_mtx.2,
                                                 colData = pb_all_meta.2,
                                                 design = ~ patient + final_group)
        
        # Reset the levels of colData factor variables
        ddsHTseq.core <- estimateSizeFactors(ddsHTseq.core)
        colData(ddsHTseq.core) <- DataFrame(droplevels(data.frame(colData(ddsHTseq.core))))
        dds.core <- DESeq(ddsHTseq.core, parallel = F, betaPrior=FALSE)
        rld.core <- rlogTransformation(dds.core, blind=F)
        vsd.core <- varianceStabilizingTransformation(dds.core, blind=F)

        pca.plt <- plotPCA(rld.core, intgroup = c("patient", "final_group"), returnData = F) + geom_text(aes(label = rld.core$patient), position = position_nudge(y = 1))
        ggsave(paste0("pseudobulk_", id, "_DESeq2_PCA.pdf"), pca.plt, width = 6, height = 6, pointsize = 12, onefile=T)
        Res.de.all <- results(dds.core, contrast=c("final_group","pos.","N.S. pos."))
        Res.de.all$gene <- rownames(Res.de.all)
        Res.de.all$epi_subtype <- epi_st
        Res.de.all$group <- grp
        pb.de.all.t.lst[[id]] <- data.frame(Res.de.all)
        Res.de <- ResFiltered(Res.de.all)
        Res.de <- Res.de[order(Res.de$padj),]
        
        Res.de.rnk <- data.frame(Res.de.all)[,"stat", drop = F]
        Res.de.rnk <- Res.de.rnk[order(-Res.de.rnk$stat),,drop = F]
        Res.de.rnk <- na.omit(Res.de.rnk)
        #write.table(Res.de.rnk,file="Stafford_7618.Chow.exer_vs_sede.rnk",quote=F,sep="\t",col.names="#gene\twald_stat")
        if(nrow(Res.de) >= 1){
          Res.de$gene <- rownames(Res.de)
          Res.de$epi_subtype <- epi_st
          Res.de$group <- grp
          pb.de.t.lst[[id]] <- data.frame(Res.de)
          
          if(nrow(Res.de) >= 2){
            vsd.scale <- t(scale(t(assay(vsd.core))))
            pb.scale.sign <- vsd.scale[rownames(vsd.scale) %in% Res.de$gene,]
            
            pb_de.p <- pheatmap(pb.scale.sign, annotation_col = pb_all_meta.2[,"final_group", drop = F], cluster_rows = T, cluster_cols = T)
            pdf(paste0("pseudobulk_", id, "_DE.pdf"), width = 6, height = 6, onefile = T)
            print(draw(pb_de.p))
            dev.off()
            cat(paste0("\n\n#### psuedo-bulk DE genes between scissor pos. vs N.S. pos.\n\n"))
            print(draw(pb_de.p))
          }
          pb.de.p.lst[[id]] <- pb_de.p

          #function enrichment
          pb_sub_entrezids.com <- clusterProfiler::bitr(Res.de$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb= "org.Hs.eg.db")$ENTREZID
          pb_sub_com.kegg <- clusterProfiler::enrichKEGG(gene = pb_sub_entrezids.com,
                                                         organism         = "hsa",
                                                         pvalueCutoff  = 0.05)
          pb_sub_com.kegg.res <- pb_sub_com.kegg@result %>% dplyr::filter(p.adjust < 0.05)
          pb.kegg.t.lst[[id]] <- pb_sub_com.kegg@result
          if(nrow(pb_sub_com.kegg.res) >= 1){
            pb_kegg.p <- enrichplot::dotplot(pb_sub_com.kegg, title= paste0("KEGG: scissor pos. vs. non-significant pos. in ", epi_st, " epithelials of ", grp, " patients"))
            pb.kegg.p.lst[[id]] <- pb_kegg.p
            ggsave(filename = paste0("pseudobulk_", id, "_KEGG.pdf"), plot = pb_kegg.p, device = "pdf", width = 8, height = 6, units = "in")
            cat(paste0("\n\n#### KEGG enrichment of psuedo-bulk DE genes between scissor pos. vs N.S. pos.\n\n"))
            
            print(pb_kegg.p)
          }
        }
        #gsea
        com.sub.pos_vs_ns_gsea <- runfgsea(Res.de.rnk, hc235678)
        if(nrow(com.sub.pos_vs_ns_gsea) >= 1){
          com.sub.pos_vs_ns_gsea.df <- com.sub.pos_vs_ns_gsea %>%
            left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
            dplyr::select(category, collections, everything()) %>%
            mutate(category = factor(category, levels = c("Hallmark", "C2", "C3", "C5", "C6", "C7", "C8"))) %>%
            arrange(category, padj, desc(abs(NES)))
          fwrite(com.sub.pos_vs_ns_gsea.df, file=paste0("pseudobulk_", id, "_pos.vs.ns.gsea.fdr0.05.tsv"), sep="\t", sep2=c("", " ", ""))
          pb.gsea.t.lst[[id]] <- com.sub.pos_vs_ns_gsea.df
          cat(paste0("\n\n#### GSEA results of DE genes between scissor pos. vs N.S. pos.\n\n"))
          
          com.sub.pos_vs_ns_gsea.plot <- gseaplot(com.sub.pos_vs_ns_gsea)
          ggsave(filename = paste0("pseudobulk_", id, "_GSEA.pdf"), plot = com.sub.pos_vs_ns_gsea.plot, device = "pdf", width = 8, height = 6, units = "in")
          print(com.sub.pos_vs_ns_gsea.plot)
          pb.gsea.p.lst[[id]] <- com.sub.pos_vs_ns_gsea.plot
        }
      }
    }
  }
}

#######################Fig. 4E##################################################
pb_act_trans1_df <- data.frame(pb.de.all.t.lst[["Active_Trans1"]]) %>%
  dplyr::filter(!is.na(log2FoldChange)) %>%
  dplyr::filter(!(pvalue < 0.003 & is.na(padj))) %>%
  mutate(log10padj = -1 * log10(padj),
         group = if_else(log2FoldChange <= 0 & padj < 0.05 & (!is.na(padj)), "Down-reg.",
                         if_else(log2FoldChange >= 0 & padj < 0.05 & (!is.na(padj)), "Up-reg.", "Not Sign.")),
         size = if_else(group == "Not Sign.", 1, 2),
         shape = if_else(group == "Not Sign.", 1, 16))

pb_act_trans1_up10 <- pb_act_trans1_df %>%
  dplyr::filter(group == "Up-reg.") %>%
  arrange(padj, desc(log2FoldChange)) %>%
  dplyr::slice(1:10)
pb_act_trans1_dn10 <- pb_act_trans1_df %>%
  dplyr::filter(group == "Down-reg.") %>%
  arrange(padj, log2FoldChange) %>%
  dplyr::slice(1:10)

pb_act_trans1.sign20 <- pb_act_trans1_df %>%
  dplyr::filter(gene %in% c(pb_act_trans1_up10$gene, pb_act_trans1_dn10$gene)) %>%
  arrange(padj)

pb_act_trans1_plt <- ggplot(data = pb_act_trans1_df, aes(x = log2FoldChange, y = log10padj, col = group)) +
  geom_hline(yintercept = -log10(0.05), col = "black", linetype = 'dashed') +
  geom_point(size = 1, shape = 16, alpha = 0.8) +
  scale_shape(solid = FALSE) +
  geom_text_repel(data = pb_act_trans1.sign20,
                  aes(x = log2FoldChange, y = log10padj, label = gene),
                  size = 2,
                  max.overlaps = getOption("ggrepel.max.overlaps", default = 20),
                  position = position_jitter(seed = 1),
                  color = "black",
                  force = 1) +
  scale_color_manual(values = c("#3a86ff", "grey", "#ff006e"), 
                     labels = c("Down-reg.", "Not Sign.", "Up-reg.")) +
  labs(color = '', 
       x = expression("log"[2]*" Fold Change"), y = expression("-log"[10]*"P"[adj])) +
  ggtitle("Trans1 in aEoE", subtitle = 'Scissor pos. vs N.S. pos.') +
  theme_classic() +
  theme(plot.title = element_text(family = "Arial", hjust = 0.5, size = 8, face="bold"),
        legend.position="right",
        text = element_text(family = "Arial", size=8),
        plot.subtitle = element_text(family = "Arial", hjust = 0.5, size = 8),
        panel.background = element_blank(),
        axis.ticks = element_line(colour = "black", size = 0.2, linewidth = 0.1),
        axis.line = element_line(colour = "black", linewidth = 0.1),
        axis.text.x = element_text(family = "Arial", colour="black",size=8,angle=0,face="plain"),
        axis.text.y = element_text(family = "Arial", colour="black",size=8,angle=0,face="plain"),
        axis.title.x = element_text(family = "Arial", colour="black",size=8,angle=0,hjust=.5,vjust=0,face="plain"),
        axis.title.y = element_text(family = "Arial", colour="black",size=8,angle=90,hjust=.5,vjust=.5,face="plain")
  )

ggsave("pseudobulk_active_trans1_pos_vs_NSpos.svg", plot = pb_act_trans1_plt, device = svglite, width = 4, height = 3)
rsvg::rsvg_pdf("pseudobulk_active_trans1_pos_vs_NSpos.svg", "pseudobulk_active_trans1_pos_vs_NSpos.pdf")

#######################Fig. 4F##################################################
pb_act_pro_df <- data.frame(pb.de.all.t.lst[["Active_Proliferating"]]) %>%
  dplyr::filter(!is.na(log2FoldChange)) %>%
  dplyr::filter(!(pvalue < 0.002621473 & is.na(padj))) %>%
  mutate(log10padj = -1 * log10(padj),
         group = if_else(log2FoldChange <= 0 & padj < 0.05 & (!is.na(padj)), "Down-reg.",
                         if_else(log2FoldChange >= 0 & padj < 0.05 & (!is.na(padj)), "Up-reg.", "Not Sign.")),
         size = if_else(group == "Not Sign.", 1, 2),
         shape = if_else(group == "Not Sign.", 1, 16))

pb_act_pro_up10 <- pb_act_pro_df %>%
  dplyr::filter(group == "Up-reg.") %>%
  arrange(padj, log2FoldChange) %>%
  dplyr::slice(1:10)
pb_act_pro_dn10 <- pb_act_pro_df %>%
  dplyr::filter(group == "Down-reg.") %>%
  arrange(padj, log2FoldChange) %>%
  dplyr::slice(1:10)

pb_act_pro.sign20 <- pb_act_pro_df %>%
  dplyr::filter(gene %in% c(pb_act_pro_up10$gene, pb_act_pro_dn10$gene)) %>%
  arrange(padj)

pb_act_pro_plt <- ggplot(data = pb_act_pro_df, aes(x = log2FoldChange, y = log10padj, col = group)) +
  geom_hline(yintercept = -log10(0.05), col = "black", linetype = 'dashed') +
  geom_point(size = 1, shape = 16, alpha = 0.8) +
  scale_shape(solid = FALSE) +
  geom_text_repel(data = pb_act_pro.sign20,
                  aes(x = log2FoldChange, y = log10padj, label = gene),
                  size = 2,
                  max.overlaps = getOption("ggrepel.max.overlaps", default = 20),
                  position = position_jitter(seed = 1),
                  color = "black",
                  force = 1) +
  scale_color_manual(values = c("#3a86ff", "grey", "#ff006e"),
                     labels = c("Down-reg.", "Not Sign.", "Up-reg.")) +
  labs(color = '', 
       x = expression("log"[2]*" Fold Change"), y = expression("-log"[10]*"P"[adj])) +
  ggtitle("Proliferating in aEoE", subtitle = 'Scissor pos. vs N.S. pos.') +
  theme_classic() +
  theme(plot.title = element_text(family = "Arial", hjust = 0.5, size = 8, face="bold"),
        legend.position="right",
        text = element_text(family = "Arial", size=8),
        plot.subtitle = element_text(family = "Arial", hjust = 0.5),
        panel.background = element_blank(),
        axis.ticks = element_line(colour = "black", size = 0.2, linewidth = 0.1),
        axis.line = element_line(colour = "black", linewidth = 0.1),
        axis.text.x = element_text(family = "Arial", colour="black",size=8,angle=0,face="plain"),
        axis.text.y = element_text(family = "Arial", colour="black",size=8,angle=0,face="plain"),
        axis.title.x = element_text(family = "Arial", colour="black",size=8,angle=0,hjust=.5,vjust=0,face="plain"),
        axis.title.y = element_text(family = "Arial", colour="black",size=8,angle=90,hjust=.5,vjust=.5,face="plain")
  )

ggsave("pseudobulk_active_proliferating_pos_vs_NSpos.svg", plot = pb_act_pro_plt, device = svglite, width = 4, height = 3)
rsvg::rsvg_pdf("pseudobulk_active_proliferating_pos_vs_NSpos.svg", "pseudobulk_active_proliferating_pos_vs_NSpos.pdf")



#######################Fig. S3G#################################################
###final picked EoE genes expression
pb_sci_pos_de_summ <- pb_sci_pos_de.df %>%
  dplyr::select(gene, cluster, significance) %>%
  group_by(gene, significance) %>%
  dplyr::summarise(n = n()) %>%
  dplyr::filter(significance == "adjusted P < 0.05")
pb_sci_pos_de.picked.df <- pb_sci_pos_de.df %>%
  dplyr::filter(gene %in% intersect(picked.df$Gene, pb_sci_pos_de_summ$gene)) %>%
  mutate(log10padj = -1 * log10(padj),
         significance = fct_recode(significance, "sign." = "adjusted P < 0.05", "Not sign." = "adjusted P >= 0.05")) %>% 
  replace(is.na(.), 0)
pb_sci_pos_vs_ns_picked.plt <- ggplot(pb_sci_pos_de.picked.df, aes(x=cluster, y=gene, color=log2FoldChange, size=log10padj, shape=significance)) +
  geom_point() +
  scale_color_gradient2(high="#e03524", mid="#c0c0c0", low="#0e581d",  midpoint=0) +
  scale_size_continuous(range = c(0.1, 5)) +
  scale_shape_manual(values = c("sign." = 16, "Not sign." = 1)) +
  ggtitle("Scissor pos. vs N.S. pos.") +
  guides(
    color = guide_legend(title = expression("log"[2]*" Fold Change")),
    size = guide_legend(title=expression("-log"[10]*"P"[adj])),
    shape = guide_legend(title="Significance")) +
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
        plot.title = element_text(family = "Arial", face="bold", hjust = 0.5, size=8, colour = "black", margin = margin(t = 2, unit = "pt")),
        axis.text.x = element_text(family = "Arial", size=8, vjust = 1, hjust = 1, angle = 30, colour = "black"),
        axis.text.y = element_text(family = "Arial", size=8, colour = "black"),
        axis.title = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.01),
        axis.ticks.y = element_line(colour = "black", size = 0.01),
        axis.line = element_line(colour = "black", size = 0.1))

ggsave("pseudobulk_all_celltypes_scissor_DE_pos_vs_NSpos_picked.svg", plot = pb_sci_pos_vs_ns_picked.plt, device = svglite, width = 2.8, height = 2.5)
rsvg::rsvg_pdf("pseudobulk_all_celltypes_scissor_DE_pos_vs_NSpos_picked.svg", "pseudobulk_all_celltypes_scissor_DE_pos_vs_NSpos_picked.pdf")


#######################Fig. S3D#################################################
pb_act_pro_sign_df <- pb_act_pro_df %>% dplyr::filter(group != "Not Sign.") %>% 
  dplyr::select(gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, epi_subtype, group) %>%
  arrange(padj, desc(log2FoldChange))
pb_act_trans1_sign_df <- pb_act_trans1_df %>% dplyr::filter(group != "Not Sign.") %>% 
  dplyr::select(gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, epi_subtype, group) %>%
  arrange(padj, desc(log2FoldChange))

scissor_pb_entriz_venn_lst <- list()
scissor_pb_entriz_venn_lst[["Proliferating in aEoE"]] <- clusterProfiler::bitr(pb_act_pro_sign_df$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb= "org.Hs.eg.db")$ENTREZID
scissor_pb_entriz_venn_lst[["Trans1 in aEoE"]] <- clusterProfiler::bitr(pb_act_trans1_sign_df$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb= "org.Hs.eg.db")$ENTREZID
scissor_pb_entriz_venn_lst[["I-SEE score"]] <- clusterProfiler::bitr(rownames(Res.isee), fromType="SYMBOL", toType="ENTREZID", OrgDb= "org.Hs.eg.db")$ENTREZID
write.csv(pb_act_pro_sign_df, "Active_Proliferating_de.csv", row.names = F)
write.csv(pb_act_trans1_sign_df, "Active_Trans1_de.csv", row.names = F)

scissor_pb_venn_plt <- ggvenn(scissor_pb_entriz_venn_lst,
                              stroke_size = 0.1,
                              set_name_size = 3,
                              text_size = 3,
                              show_percentage = F,
                              fill_color = c("#ffca3a", "#8ac926", "#6a4c93"),
                              auto_scale = F) + ggtitle("DE genes") + theme(plot.title = element_text(hjust = 0.5, size = 8, family = "Arial"), text = element_text(family = "Arial", size = 8),)

ggsave("scissor_pb_venn.svg", scissor_pb_venn_plt, height = 3, width = 3, device = svglite)
rsvg::rsvg_pdf("scissor_pb_venn.svg", "scissor_pb_venn.pdf")


#######################Fig. S3E#################################################
scissor_pb_fe_go <- clusterProfiler::compareCluster(scissor_pb_entriz_venn_lst, fun = "enrichGO", ont = "BP", OrgDb = OrgDB, pvalueCutoff = 0.05)
scissor_pb_fe_go.simp <- simplify(
  scissor_pb_fe_go,
  cutoff = 0.6,
  by = "p.adjust",
  select_fun = min,
  measure = "Wang",
  semData = NULL
)
write.csv(scissor_pb_fe_go@compareClusterResult, "Functional_Enrichment_GO_scissor_pseudobulk.tsv", quote = T, row.names = F)
scissor_gobp.plt <- enrichplot::dotplot(scissor_pb_fe_go.simp, title= "GO: Biological Process", font.size = 8, showCategory = 8, label_format = 40) +
  scale_fill_viridis(name = "Padj",
                     option = "D",
                     direction = -1) +
  xlab("") +
  scale_x_discrete(labels = c("Proliferating in aEoE", "Trans1 in aEoE", "I-SEE score")) + 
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

ggsave(paste("EoE", "enrichment", "scissor_pseudobulk", "GOBP", "fdr0.05.svg", sep = "."), scissor_gobp.plt, height = 6, width = 3.5, device = svglite)
rsvg::rsvg_pdf(paste("EoE", "enrichment", "scissor_pseudobulk", "GOBP", "fdr0.05.svg", sep = "."), paste("EoE", "enrichment", "scissor_pseudobulk", "GOBP", "fdr0.05.pdf", sep = "."))


#######################Fig. S3F#################################################

scissor_pb_fe_reactome <- compareCluster(scissor_pb_entriz_venn_lst, fun = "enrichPathway", organism="human", pvalueCutoff = 0.05, readable = T, qvalueCutoff = 0.05)
write.csv(scissor_pb_fe_reactome@compareClusterResult, "Functional_Enrichment_Reactome_scissor_pb.tsv", quote = T, row.names = F)
scissor_reactome.plt <- enrichplot::dotplot(scissor_pb_fe_reactome, title= "Reactome", font.size = 8, showCategory = 8, label_format = 50) +
  scale_fill_viridis(name = "Padj",
                     option = "D",
                     direction = -1) +
  scale_x_discrete(labels = c("Proliferating in aEoE", "Trans1 in aEoE", "I-SEE score")) + 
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

ggsave(paste("Girish_Saliva", "enrichment", "scissor_pseudobulk", "Reactome", "fdr0.05.pdf", sep = "."), scissor_gobp.plt, height = 5, width = 4, device = svglite)
rsvg::rsvg_pdf(paste("Girish_Saliva", "enrichment", "scissor_pseudobulk", "Reactome", "fdr0.05.svg", sep = "."), paste("Girish_Saliva", "enrichment", "scissor_pseudobulk", "Reactome", "fdr0.05.pdf", sep = "."))



#######################Fig. 4G##################################################

scissor.filtered.hm <- c("OXIDATIVE PHOSPHORYLATION", 
                         "MYC TARGETS V2", 
                         "APICAL JUNCTION", 
                         "IL6 JAK STAT3 SIGNALING", 
                         "UV RESPONSE UP",#
                         "ALLOGRAFT REJECTION", 
                         "REACTIVE OXYGEN SPECIES PATHWAY", 
                         "PI3K AKT MTOR SIGNALING", 
                         "DNA REPAIR", #
                         "HEDGEHOG SIGNALING", 
                         "ESTROGEN RESPONSE LATE", #
                         "KRAS SIGNALING DN", 
                         "GLYCOLYSIS", 
                         "APOPTOSIS", 
                         "PEROXISOME", 
                         "XENOBIOTIC METABOLISM", 
                         "FATTY ACID METABOLISM",
                         "TGF BETA SIGNALING",
                         "P53 PATHWAY",
                         "PANCREAS BETA CELLS",
                         "CHOLESTEROL HOMEOSTASIS",
                         "SPERMATOGENESIS",
                         "APICAL SURFACE",
                         "REACTIVE OXYGEN SPECIES PATHWAY",
                         "ADIPOGENESIS",
                         "ESTROGEN RESPONSE EARLY", 
                         "UNFOLDED PROTEIN RESPONSE",#
                         "HYPOXIA",
                         "PI3K AKT MTOR SIGNALING",
                         "ANDROGEN RESPONSE", 
                         "NOTCH SIGNALING",
                         "HEME METABOLISM", 
                         "MTORC1 SIGNALING",
                         "BILE ACID METABOLISM",
                         "PROTEIN SECRETION")

Active_Trans1.de.rnk <- data.frame(pb.de.all.t.lst[["Active_Trans1"]])[,"stat", drop = F]
Active_Trans1.de.rnk <- Active_Trans1.de.rnk[order(Active_Trans1.de.rnk$stat),,drop = F]
Active_Trans1.de.rnk <- na.omit(Active_Trans1.de.rnk)
Active_Trans1.pos_vs_ns_gsea <- runfgsea_all(Active_Trans1.de.rnk, hc235678)
Active_Trans1.pos_vs_ns_gsea.df <- Active_Trans1.pos_vs_ns_gsea %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, collections, everything()) %>%
  mutate(category = factor(category, levels = c("Hallmark", "C2", "C3", "C5", "C6", "C7", "C8"))) %>%
  arrange(category, padj, desc(abs(NES)))

Active_Proliferating.de.rnk <- data.frame(pb.de.all.t.lst[["Active_Proliferating"]])[,"stat", drop = F]
Active_Proliferating.de.rnk <- Active_Proliferating.de.rnk[order(Active_Proliferating.de.rnk$stat),,drop = F]
Active_Proliferating.de.rnk <- na.omit(Active_Proliferating.de.rnk)
Active_Proliferating.pos_vs_ns_gsea <- runfgsea_all(Active_Proliferating.de.rnk, hc235678)
Active_Proliferating.pos_vs_ns_gsea.df <- Active_Proliferating.pos_vs_ns_gsea %>%
  left_join(., msigdb_cat.df, by = c("pathway" = "genesets")) %>%
  dplyr::select(category, collections, everything()) %>%
  mutate(category = factor(category, levels = c("Hallmark", "C2", "C3", "C5", "C6", "C7", "C8"))) %>%
  arrange(category, padj, desc(abs(NES)))

hallmark.Active_Trans1.df <- Active_Trans1.pos_vs_ns_gsea.df %>%
  dplyr::filter(category == "Hallmark") %>%
  mutate(comparison = "Trans1 in aEoE")
hallmark.Active_Proliferating.df <- Active_Proliferating.pos_vs_ns_gsea.df %>%
  dplyr::filter(category == "Hallmark") %>%
  mutate(comparison = "Proliferating in aEoE")
hallmark.iSEE.df <- isee_gsea.all.df %>%
  dplyr::filter(category == "Hallmark") %>%
  mutate(comparison = "I-SEE score")

hallmark.scissor.df <- bind_rows(hallmark.Active_Trans1.df, hallmark.Active_Proliferating.df, hallmark.iSEE.df) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  mutate(shortname = if_else(shortname == "INTERFERON GAMMA RESPONSE", "INTERFERON \u03B3 RESPONSE",
                             if_else(shortname == "INTERFERON ALPHA RESPONSE", "INTERFERON \u03B1 RESPONSE",
                                     if_else(shortname == "EPITHELIAL MESENCHYMAL TRANSITION", "EMT", shortname)))) %>%
  mutate(significant = if_else(padj < 0.05, "yes", "no"),
         neglogPadj = -1 * log10(padj),
         comparison = factor(comparison, levels = c("Proliferating in aEoE", "Trans1 in aEoE", "I-SEE score")))

hallmark.scissor.filter <- hallmark.scissor.df %>%
  dplyr::filter(comparison %in% c("Proliferating in aEoE", "Trans1 in aEoE")) %>%
  group_by(shortname) %>%
  dplyr::summarise(n = sum(significant == "no")) %>%
  dplyr::filter(n == 2)
scissor.filtered.hm <- hallmark.scissor.filter$shortname
hallmark.scissor.df <- hallmark.scissor.df %>%
  dplyr::filter(!(shortname %in% scissor.filtered.hm))
hallmark.scissor.df.order <- hallmark.scissor.df %>%
  group_by(pathway) %>%
  dplyr::summarise(mean_nes = mean(NES))
hallmark.scissor.df <- hallmark.scissor.df %>%
  left_join(., hallmark.scissor.df.order, by = "pathway")

hallmark.scissor.plt <- ggplot(hallmark.scissor.df, aes(x=comparison, y=reorder(shortname, mean_nes), color=NES, size=neglogPadj, shape=significant)) +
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

ggsave("GSEA_hallmark_scissor_filtered_sort.svg", hallmark.scissor.plt, device = svglite, height = 4.4, width = 3)
rsvg::rsvg_pdf("GSEA_hallmark_scissor_filtered_sort.svg", "GSEA_hallmark_scissor_filtered_sort.pdf")
fwrite(hallmark.scissor.df[,colnames(hallmark.scissor.df) != "leadingEdge"], "scissor_pseudobulk_hallmark.all.csv", quote = T)


#######################Fig. 4H##################################################
c2.Active_Trans1.df <- Active_Trans1.pos_vs_ns_gsea.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "Trans1 in Active") %>%
  arrange(padj) %>%
  dplyr::slice_head(n = 50) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.scissor.df$shortname, collapse = "|"), negate = T))
c2.Active_Proliferating.df <- Active_Proliferating.pos_vs_ns_gsea.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "Proliferating in Active") %>%
  arrange(padj) %>%
  dplyr::slice_head(n = 50) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.scissor.df$shortname, collapse = "|"), negate = T))
c2.iSEE.df <- isee_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "I-SEE score") %>%
  arrange(padj) %>%
  dplyr::slice_head(n = 50) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.scissor.df$shortname, collapse = "|"), negate = T))

c2.scissor_pb.df <- bind_rows(c2.Active_Trans1.df, c2.Active_Proliferating.df, c2.iSEE.df) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  dplyr::filter(str_detect(shortname, paste(hallmark.scissor.df$shortname, collapse = "|"), negate = T))

c2.Active_Trans1.df.step2 <- Active_Trans1.pos_vs_ns_gsea.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "Trans1 in aEoE") %>%
  arrange(padj)
c2.Active_Proliferating.df.step2 <- Active_Proliferating.pos_vs_ns_gsea.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "Proliferating in aEoE") %>%
  arrange(padj)
c2.iSEE.df.step2 <- isee_gsea.all.df %>%
  dplyr::filter(category == "C2") %>%
  mutate(comparison = "I-SEE score") %>%
  arrange(padj)

filtered_genesets_by_ds <- c("HEPATOBLASTOMA CLASSES UP", 
                             "CHEK2 PCC NETWORK", 
                             "PLURINET", 
                             "EZH2 TARGETS UP", 
                             "MATRISOME", 
                             "EXTRACELLULAR MATRIX ORGANIZATION", 
                             "MITOCHONDRIAL TRANSLATION", 
                             "RIBOSOME", 
                             "AGING KIDNEY UP", 
                             "PSEUDOPODIA HAPTOTAXIS UP", 
                             "NRF2 UP", 
                             "PROSTATE CANCER RACE UP", 
                             "CELL CYCLE", 
                             "METABOLISM OF RNA", 
                             "EUKARYOTIC TRANSLATION ELONGATION", 
                             "EUKARYOTIC TRANSLATION INITIATION", 
                             "NONSENSE MEDIATED DECAY", 
                             "MITOCHONDRIA", 
                             "INTEGRIN1 PATHWAY", 
                             "CELLULAR RESPONSE TO STARVATION")
c2.scissor_pb.df.step2 <- bind_rows(c2.Active_Trans1.df.step2, c2.Active_Proliferating.df.step2, c2.iSEE.df.step2) %>%
  dplyr::filter(pathway %in% c2.scissor_pb.df$pathway) %>%
  mutate(shortname = gsub("_", " ", sub("^[A-Z0-9]+\\_", "", pathway))) %>%
  mutate(shortname = if_else(shortname == "SENESCENCE ASSOCIATED SECRETORY PHENOTYPE SASP", "SASP",
                             if_else(shortname == "MELO BRONCHIAL EPITHELIAL CELLS INFLUENZA A DEL NS1 INFECTION UP", "EPITHELIAL INFLUENZA A \u0394NS1 INFECTION UP",
                                     if_else(shortname == "EPITHELIAL MESENCHYMAL TRANSITION", "EMT", shortname)))) %>%
  mutate(significant = if_else(padj < 0.05, "yes", "no"),
         neglogPadj = -1 * log10(padj),
         comparison = factor(comparison, levels = c("Proliferating in aEoE", "Trans1 in aEoE", "I-SEE score"))) %>%
  dplyr::filter(shortname %in% filtered_genesets_by_ds)


c2.scissor_pb.df.step2.order <- c2.scissor_pb.df.step2 %>%
  group_by(pathway) %>%
  dplyr::summarise(mean_nes = mean(NES))
c2.scissor_pb.df.step2 <- c2.scissor_pb.df.step2 %>%
  left_join(., c2.scissor_pb.df.step2.order, by = "pathway")

c2.scissor_pb.plt <- ggplot(c2.scissor_pb.df.step2, aes(x=comparison, y=reorder(shortname, mean_nes), color=NES, size=neglogPadj, shape=significant)) +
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

ggsave("GSEA_C2_scissor_pseudobulk_filtered_sort.svg", c2.scissor_pb.plt, device = svglite, height =3.5, width = 3.6)
rsvg::rsvg_pdf("GSEA_C2_scissor_pseudobulk_filtered_sort.svg", "GSEA_C2_scissor_pseudobulk_filtered_sort.pdf")
fwrite(c2.scissor_pb.df.step2[,colnames(c2.scissor_pb.df.step2) != "leadingEdge"], "scissor_pseudobulk_c2_filtered.all.csv", quote = T)









