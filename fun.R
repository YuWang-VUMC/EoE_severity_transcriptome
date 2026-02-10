require(tidyverse)

tstamp <- as.numeric(Sys.time())
# Result filter function: no NA & FDR < 0.05
ResFiltered <- function(x, 
                        padj_cutoff = 0.05) {
  temp <- na.omit(x)
  temp <- temp[which(temp$padj < padj_cutoff),]
  temp <- temp[order(temp$padj),]
  return(temp)
}
                                                         
runfgsea <- function(rank, 
                     geneset = hc235678, 
                     p_adj = 0.05) {
  rnk <- rank %>%
    rownames_to_column(var = "symbol") %>%
    deframe()
  fgsea_df <- fgsea(pathways = geneset,
                    stats = rnk,
                    minSize=1,
                    maxSize=1000)
  
  if(!is.null(p_adj)) {
    fgsea_df <- fgsea_df %>%
      dplyr::filter(padj < p_adj)
  }
  
  fgsea_df %>%
    as_tibble() %>%
    arrange(padj, pval)
  
  return(fgsea_df)
}


custom_theme <- function(legend.position = "right",
                         legend.title = T,
                         plot.title = T,
                         panel.grid = T,
                         axis.title.x.angle = 30) {
  theme <- theme_bw() +
  theme(legend.position="right",
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.margin = margin(0, 0, 0, 0, "cm"),
        legend.title = element_blank(),
        legend.spacing.x = unit(0.01, 'cm'),
        legend.spacing.y = unit(0.01, 'cm'),
        legend.key.height= unit(0.3, 'cm'),
        legend.key.width= unit(0.3, 'cm'),
        panel.border=element_blank(),
        strip.background = element_blank(), 
        strip.placement = "outside",
        strip.text.x = element_text(size = 8, colour = "black", angle = 0),
        plot.title = element_blank(),
        axis.text.x = element_text(size=8, hjust = 0.5, colour = "black"),
        axis.text.y = element_text(size=8, hjust = 0.5, colour = "black"),
        axis.title.x = element_text(size = 8, angle = axis.title.x.angle, colour = "black"),
        axis.title.y = element_text(size = 8, colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.x = element_line(colour = "black", size = 0.1, linewidth = 0.1),
        axis.ticks.y = element_line(colour = "black", size = 0.1, linewidth = 0.1),
        axis.line = element_line(colour = "black", linewidth = 0.1))
  if(!is.null(legend.position)) {
    theme <- theme + 
      theme(legend.position=legend.position)
  }
  if(legend.title) {
    theme <- theme + 
      theme(legend.title = element_text(size=8, colour = "black"))
  }
  if(plot.title) {
    theme <- theme + 
      theme(plot.title = element_text(hjust = 0.5, size=8, colour = "black"))
  }
  if(panel.grid) {
    theme <- theme + 
      theme(panel.grid.major = element_line(linewidth = 0.1),
            panel.grid.minor = element_line(linewidth = 0.1))
  }
  return(theme)
}
