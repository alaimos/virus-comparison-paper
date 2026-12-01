# Figure 2: Venn diagrams of up- and down-regulated pathways and nodes
# (activity score > 0 / < 0) in the five simulations. Run from sources/figures/
# after building the supplementary data.
build <- "../../figures/paper/build"; dir.create(build, recursive = TRUE, showWarnings = FALSE)
suppressMessages({library(readxl); library(VennDiagram); library(grid)})
f <- "../../supplementary/Supplementary_Data_S2_Node_and_Pathway_Activity.xlsx"
nodes <- read_excel(f, sheet="Nodes"); pw <- read_excel(f, sheet="Pathways")
V <- c("SARS-CoV-2","HPIV3","HRV","IAV","RSV")
sets <- function(d, idcol, sgn) setNames(lapply(V, function(v){ a <- d[[paste0(v," | Activity score")]]; d[[idcol]][!is.na(a) & a*sgn > 0] }), c("SARS-CoV-2","HPIV3","HRV","IAV","RSV"))
L <- list(A=list("Upregulated pathways", sets(pw,"Pathway ID",1)),
          B=list("Downregulated pathways", sets(pw,"Pathway ID",-1)),
          C=list("Upregulated genes", sets(nodes,"Node ID",1)),
          D=list("Downregulated genes", sets(nodes,"Node ID",-1)))
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
cols <- c("#999999", "#E69F00", "#56B4E9", "#009E73", "#9E2A2B")
mm <- function(x) x/25.4
W <- 180; H <- 178
cairo_pdf(file.path(build, "Figure2.pdf"), width=mm(W), height=mm(H), family="Liberation Sans")
grid.newpage()
pos <- list(A=c(0,1), B=c(0.5,1), C=c(0,0.5), D=c(0.5,0.5))
vh <- 88/H  # each venn block height fraction
for (k in names(L)) {
  x0 <- pos[[k]][1]; ytop <- if (k %in% c("A","B")) 1 else 1-vh
  vp <- viewport(x=x0, y=ytop, width=0.5, height=vh, just=c("left","top"))
  pushViewport(vp)
  grid.text(k, x=unit(1,"mm"), y=unit(1,"npc")-unit(1,"mm"), just=c("left","top"), gp=gpar(fontsize=12, fontface="bold"))
  grid.text(L[[k]][[1]], x=0.5, y=unit(1,"npc")-unit(1.5,"mm"), just=c("center","top"), gp=gpar(fontsize=10, fontface="bold"))
  pushViewport(viewport(x=0.5, y=0.46, width=0.98, height=0.90))
  g <- venn.diagram(L[[k]][[2]], filename=NULL, fill=cols, alpha=0.5, lwd=0.6,
                    cex=0.72, fontfamily="Liberation Sans", cat.cex=0.72, cat.fontfamily="Liberation Sans",
                    cat.pos=c(0, 0, 140, 100, 0), cat.dist=c(0.2,0.22,0.2,0.2,0.21), margin=0.06, disable.logging=TRUE)
  grid.draw(g)
  popViewport(2)
}
dev.off()

