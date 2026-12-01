# Heatmaps of Figures 3, 4B and 5B, sized for publication (fonts >= 8 pt at
# final size). Input DEGs of each infection are shown in grey. Run from
# sources/figures/ after sources/create_unique_matrix.R.
build <- "../../figures/paper/build"; dir.create(build, recursive = TRUE, showWarnings = FALSE)
suppressMessages({library(readxl); library(ComplexHeatmap); library(circlize); library(grid)})
mm <- function(x) x/25.4
ht_opt(heatmap_row_names_gp=gpar(fontsize=8), heatmap_column_names_gp=gpar(fontsize=8),
       heatmap_row_title_gp=gpar(fontsize=8), heatmap_column_title_gp=gpar(fontsize=8),
       legend_title_gp=gpar(fontsize=8, fontface="bold"), legend_labels_gp=gpar(fontsize=8),
       ROW_ANNO_PADDING=unit(1,"mm"), COLUMN_ANNO_PADDING=unit(1,"mm"))
activities <- read_excel("../../excels/viral_comparison_data.xlsx")
class(activities) <- "data.frame"
rownames(activities) <- make.names(activities$gene_name, unique = TRUE)
activities <- activities[,3:7]
colnames(activities) <- c("SARS-CoV-2", "HPIV3", "HRV", "IAV", "RSV")
va <- "../../excels/virus_activity.xlsx"
na_col <- "grey"
col_fun <- colorRamp2(c(-6, 0, 6), c("blue", "white", "red"))
lgd <- function(dir="vertical") list(Legend(col_fun=col_fun, title="Activity score", at=c(-6,-3,0,3,6), direction=dir,
          legend_height=unit(22,"mm"), legend_width=unit(25,"mm"), grid_width=unit(3,"mm"), title_position=if(dir=="vertical") "topleft" else "topcenter"),
          Legend(labels="Input DEG", legend_gp=gpar(fill=na_col), title="", grid_width=unit(3,"mm"), grid_height=unit(3,"mm")))
fill <- function(tab, keycol, map=NULL) {
  class(tab) <- "data.frame"
  nm <- sapply(strsplit(tab[[keycol]], " "), function(x)(x[1]))
  key <- make.names(nm); if (!is.null(map)) key <- ifelse(key %in% names(map), map[key], key)
  m <- as.matrix(activities[key, c("SARS-CoV-2","HPIV3","HRV","IAV","RSV")])
  keep <- apply(m,1,function(x)!all(is.na(x)))
  list(m=m[keep,,drop=FALSE], names=nm[keep], tab=tab[keep,])
}
# ---------- Figure 3
inn <- read_excel(va, sheet="Innate_IFN")
x <- fill(inn, "gene", c(RIG.I="RIGI", MDA5.IFIH1="IFIH1", Tyk2="TYK2", Jak.1="JAK1", PKR.EIF2AK2="EIF2AK2"))
cairo_pdf(file.path(build, "Figure3.pdf"), width=mm(85), height=mm(165), family="Liberation Sans")
ht <- Heatmap(x$m, name="Activity score", col=col_fun, na_col=na_col, row_names_side="left", row_dend_side="right",
  column_names_side="top", column_dend_side="bottom", row_split=factor(c("IFN signaling/production"="IFN signaling/\nproduction","Infection/cell entry"="Infection/\ncell entry","ISG mediation"="ISG\nmediation")[x$tab$pathway], levels=c("IFN signaling/\nproduction","Infection/\ncell entry","ISG\nmediation")), cluster_row_slices=FALSE, row_gap=unit(0,"mm"), border=TRUE,
  row_labels=x$names, cluster_columns=TRUE, width=unit(5*5.5,"mm"), height=unit(nrow(x$m)*4.2,"mm"),
  row_dend_width=unit(6,"mm"), column_dend_height=unit(5,"mm"), show_heatmap_legend=FALSE,
  row_title_gp=gpar(fontsize=8, fontface="bold"))
draw(ht, annotation_legend_list=lgd("horizontal"), merge_legend=TRUE, annotation_legend_side="bottom", heatmap_legend_side="bottom", legend_grouping="original", padding=unit(c(1,1,1,1),"mm"))
dev.off()
# ---------- Figure 4B (horizontal)
nup <- read_excel(va, sheet="Nucleoporins")
x <- fill(nup, "gene")
pos <- x$tab$position
lab <- c("Cytoplasmic filament"="Cytoplasmic\nfilament","Cytoplasmic and nuclear ring"="Cytoplasmic and\nnuclear ring","Lumen"="Lumen","Scaffold"="Scaffold","Nuclear basket"="Nuclear\nbasket")
cairo_pdf(file.path(build, "Figure4B.pdf"), width=mm(180), height=mm(62), family="Liberation Sans")
ht <- Heatmap(t(x$m), name="Activity score", col=col_fun, na_col=na_col, row_names_side="left", row_dend_side="right",
  column_names_side="bottom", column_dend_side="top", column_split=factor(lab[pos], levels=unname(lab)), column_gap=unit(0,"mm"), border=TRUE,
  column_labels=x$names, cluster_rows=TRUE, cluster_columns=TRUE, cluster_column_slices=FALSE, width=unit(ncol(t(x$m))*4.15,"mm"), height=unit(5*5,"mm"),
  row_dend_width=unit(5,"mm"), column_dend_height=unit(5,"mm"), show_heatmap_legend=FALSE, column_names_rot=90,
  column_title_gp=gpar(fontsize=8, fontface="bold"))
draw(ht, annotation_legend_list=lgd(), merge_legend=TRUE, annotation_legend_side="right", padding=unit(c(1,1,1,1),"mm"))
dev.off()
# ---------- Figure 5B
muc <- read_excel(va, sheet="Mucins")
muc <- muc[!duplicated(muc$gene),1:7]
x <- fill(muc, "gene")
cairo_pdf(file.path(build, "Figure5B.pdf"), width=mm(80), height=mm(100), family="Liberation Sans")
ht <- Heatmap(x$m, name="Activity score", col=col_fun, na_col=na_col, row_names_side="left", row_dend_side="right",
  column_names_side="top", column_dend_side="bottom", border=TRUE, row_labels=x$names, cluster_columns=TRUE,
  width=unit(5*5.5,"mm"), height=unit(nrow(x$m)*4.2,"mm"), row_dend_width=unit(6,"mm"), column_dend_height=unit(5,"mm"), show_heatmap_legend=FALSE)
draw(ht, annotation_legend_list=lgd(), merge_legend=TRUE, annotation_legend_side="right", padding=unit(c(1,1,1,1),"mm"))
dev.off()

