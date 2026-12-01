# Heatmaps of PHENSIM activity scores for the predicted nodes (Figures 3-5 and
# related plots). Input DEGs of each infection are NA in
# ../excels/viral_comparison_data.xlsx and are drawn in grey ("Input DEG").
# Run create_unique_matrix.R first.
library(readxl)
activities <- read_excel("../excels/viral_comparison_data.xlsx")
class(activities) <- "data.frame"
rownames(activities) <- make.names(activities$gene_name, unique = TRUE)
activities <- activities[,3:7]
colnames(activities) <- c("SARS-CoV2", "HPIV3", "HRV", "IAV", "RSV")
library(readxl)
ISG15 <- read_excel("../excels/ISG15.xlsx")
class(ISG15) <- "data.frame"
rownames(ISG15) <- make.names(ISG15$`Node Name`, unique = TRUE)
ISG15[,colnames(ISG15)[-(1:2)]] <- activities[ISG15[[1]],colnames(ISG15)[-(1:2)]]
ISG15 <- ISG15[apply(ISG15[,-(1:2)], 1, function(x)(!all(is.na(x)))),]
orig.names <- ISG15$`Node Name`
classes <- ISG15$`Node Class`
ISG15 <- ISG15[,-(1:2)]
ISG15 <- data.matrix(ISG15)


library(ComplexHeatmap)
library(circlize)
na_col <- "grey"
na_lgd <- Legend(labels = "Input DEG", legend_gp = gpar(fill = na_col), title = "")
s <- classes != "JNK-AP1"
col_fun = colorRamp2(c(-6, 0, 6), c("blue", "white", "red"))
pdf("../figures/ISG15.pdf", height = 20)
ht <- Heatmap(ISG15[s,c(1,3,2,4,5)], row_names_side = "left", row_dend_side = "right", 
              column_names_side = "top", column_dend_side = "bottom", 
              row_split = classes[s], row_gap = unit(0, "mm"), border = TRUE, 
              row_title_rot = 0,
              row_labels = orig.names[s], cluster_columns = TRUE, name="Activity", 
              width = unit(3, "cm"), height = unit(20, "cm"), col=col_fun, na_col = na_col, 
              use_raster = TRUE, raster_device = "png")
draw(ht, heatmap_legend_list = list(na_lgd), merge_legend = TRUE)
dev.off()

IFNg <- read_excel("../excels/IFNgamma.xlsx")
class(IFNg) <- "data.frame"
rownames(IFNg) <- make.names(IFNg$`Node Name`, unique = TRUE)
tmp <- rownames(IFNg)
tmp[tmp == "TICAM1..TRIF."] <- "TICAM1"
IFNg[,colnames(IFNg)[-1]] <- activities[tmp,colnames(IFNg)[-1]]
IFNg <- IFNg[apply(IFNg[,-1], 1, function(x)(!all(is.na(x)))),]
orig.names.ifn <- IFNg$`Node Name`
IFNg <- IFNg[,-1]
IFNg <- data.matrix(IFNg)

col_fun = colorRamp2(c(-6, 0, 6), c("blue", "white", "red"))
pdf("../figures/IFNg.pdf", height = 10)
ht <-Heatmap(IFNg[,c(1,3,2,4,5)], row_names_side = "left", row_dend_side = "right", 
             column_names_side = "top", column_dend_side = "bottom", 
             border = TRUE, row_labels = orig.names.ifn, cluster_columns = TRUE, 
             name="Activity", 
             width = unit(3, "cm"), height = unit(7, "cm"), col=col_fun, na_col = na_col, 
             use_raster = TRUE, raster_device = "png")
draw(ht, heatmap_legend_list = list(na_lgd), merge_legend = TRUE)
dev.off()


library(readxl)
innate_ifn <- read_excel("../excels/virus_activity.xlsx", sheet = "Innate_IFN")
class(innate_ifn) <- "data.frame"
rownames(innate_ifn) <- make.names(innate_ifn$gene, unique = TRUE)
orig.names <- sapply(strsplit(innate_ifn$gene, " "), function(x)(x[1]))
tmp <- make.names(orig.names)
tmp[tmp == "RIG.I"] <- "RIGI"
tmp[tmp == "MDA5.IFIH1"] <- "IFIH1"
tmp[tmp == "Tyk2"] <- "TYK2"
tmp[tmp == "Jak.1"] <- "JAK1"
tmp[tmp == "PKR.EIF2AK2"] <- "EIF2AK2"
innate_ifn[,colnames(innate_ifn)[-(1:2)]] <- activities[tmp,colnames(innate_ifn)[-(1:2)]]
innate_ifn <- innate_ifn[apply(innate_ifn[,-(1:2)], 1, function(x)(!all(is.na(x)))),]
orig.names <- sapply(strsplit(innate_ifn$gene, " "), function(x)(x[1]))
classes <- innate_ifn$pathway
innate_ifn <- innate_ifn[,-(1:2)]
innate_ifn <- data.matrix(innate_ifn)

library(ComplexHeatmap)
library(circlize)
col_fun = colorRamp2(c(-6, 0, 6), c("blue", "white", "red"))
pdf("../figures/innate_inf.pdf", height = 10)
ht <- Heatmap(innate_ifn[,c(1,3,2,4,5)], row_names_side = "left", row_dend_side = "right", 
              column_names_side = "top", column_dend_side = "bottom", 
              row_split = classes, row_gap = unit(0, "mm"), border = TRUE, 
              row_labels = orig.names, cluster_columns = TRUE, name="Activity", 
              width = unit(3, "cm"), height = unit(20, "cm"), col=col_fun, na_col = na_col, 
              use_raster = TRUE, raster_device = "png")
draw(ht, heatmap_legend_list = list(na_lgd), merge_legend = TRUE)
dev.off()


library(readxl)
nucleo <- read_excel("../excels/virus_activity.xlsx", sheet = "Nucleoporins")
class(nucleo) <- "data.frame"
rownames(nucleo) <- make.names(nucleo$gene, unique = TRUE)
tmp <- make.names(nucleo$gene)
nucleo[,colnames(nucleo)[-(1:2)]] <- activities[tmp,colnames(nucleo)[-(1:2)]]
nucleo <- nucleo[apply(nucleo[,-(1:2)], 1, function(x)(!all(is.na(x)))),]
position <- nucleo$position
orig.names <- sapply(strsplit(nucleo$gene, " "), function(x)(x[1]))
nucleo <- nucleo[,-(1:2)]
nucleo <- data.matrix(nucleo)

library(ComplexHeatmap)
library(circlize)
col_fun = colorRamp2(c(-6, 0, 6), c("blue", "white", "red"))
pdf("../figures/nucleoporins.pdf", height = 10)
ht <- Heatmap(nucleo[,c(1,3,2,4,5)], row_names_side = "left", row_dend_side = "right", 
              column_names_side = "top", column_dend_side = "bottom", 
              row_split = position, row_gap = unit(0, "mm"), row_title_rot = 0, 
              border = TRUE, row_labels = orig.names, cluster_columns = TRUE, 
              name="Activity", width = unit(3, "cm"), height = unit(20, "cm"), 
              col=col_fun, na_col = na_col, use_raster = TRUE, raster_device = "png")
draw(ht, heatmap_legend_list = list(na_lgd), merge_legend = TRUE)
dev.off()

library(readxl)
muci <- read_excel("../excels/virus_activity.xlsx", sheet = "Mucins")
class(muci) <- "data.frame"
rownames(muci) <- make.names(muci$gene, unique = TRUE)
tmp <- make.names(muci$gene)
muci[,colnames(muci)[-(1:2)]] <- activities[tmp,colnames(muci)[-(1:2)]]
muci <- muci[apply(muci[,-(1:2)], 1, function(x)(!all(is.na(x)))),]
orig.names <- sapply(strsplit(muci$gene, " "), function(x)(x[1]))
muci <- muci[,-1]
muci$class <- NULL
muci <- data.matrix(muci)

library(ComplexHeatmap)
library(circlize)
col_fun = colorRamp2(c(-6, 0, 6), c("blue", "white", "red"))
pdf("../figures/mucins.pdf", height = 10)
ht <- Heatmap(muci[,c(1,3,2,4,5)], row_names_side = "left", row_dend_side = "right", 
              column_names_side = "top", column_dend_side = "bottom", 
              border = TRUE, row_labels = orig.names, cluster_columns = TRUE, 
              name="Activity", width = unit(3, "cm"), height = unit(20, "cm"), 
              col=col_fun, na_col = na_col, use_raster = TRUE, raster_device = "png")
draw(ht, heatmap_legend_list = list(na_lgd), merge_legend = TRUE)
dev.off()
