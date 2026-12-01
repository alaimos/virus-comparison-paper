library(ggplot2)

# Correlation between the PHENSIM signature of SARS-CoV-2 infection and the
# signatures of the other infections, and its decomposition by pathway.
# The signature is the vector of activity scores of the (pathway, endpoint)
# pairs of KEGG pathways and of the immune-related pathways listed in
# ../data/immunity_identifiers.rds, restricted to predicted (non-input) nodes.
# Pearson correlation is computed on the pairs shared by the two infections and
# decomposed into pathway-wise partial correlations that sum to the total.
# Outputs: ../figures/correlation/ (plots) and ../tables/signature_correlation.csv
infected.base  <-  "../simulations/A549_COV2_MOI_2.tsv.gz"
imp.pathways   <- c("R-HSA-168249", "R-HSA-913531")
immune.pathways <- unique(unname(unlist(readRDS("../data/immunity_identifiers.rds"))))
drugs          <- c("A549_HPIV3", "A549_HRV_24hpi", "A549_IAV", "A549_RSV")
drugs.names    <- c("HPIV3", "HRV", "IAV", "RSV")
drugs.base     <- "../simulations/%s.tsv.gz"
out.dir        <- "../figures/correlation"
read.phensim  <- function (INPUT.FILE.PHENSIM, selected.pathways) {
    phensim.output <- na.omit(read.delim(gzfile(INPUT.FILE.PHENSIM), check.names = FALSE, stringsAsFactors = FALSE))
    if (!is.null(selected.pathways)) {
        phensim.output <- phensim.output[phensim.output[[1]] %in% selected.pathways, ]
    }
    phensim.output <- phensim.output[phensim.output[[6]] == "No", ]
    pathway.output <- unique(phensim.output[,c(1,11)])
    pathway.output <- setNames(pathway.output[[2]], pathway.output[[1]])
    genes.output <- unique(phensim.output[,c(3,7)])
    genes.output <- setNames(genes.output[[2]], genes.output[[1]])
    kegg.endpoints <- grepl("^path:hsa", phensim.output[[1]], perl = TRUE) | phensim.output[[1]] %in% immune.pathways
    ep.output <- unique(phensim.output[kegg.endpoints & phensim.output[[5]] == "Yes",c(3,7)])
    ep.output <- setNames(ep.output[[2]], ep.output[[1]])
    ep.by.pa <- tapply(1:nrow(phensim.output), phensim.output[[1]], function(x) ((phensim.output[x,])[kegg.endpoints[x] & phensim.output[[5]][x] == "Yes",c(3,7)]))
    ep.by.pa <- Filter(function (x) (length(x) > 0), lapply(ep.by.pa, function(x)(setNames(x[[2]], x[[1]]))))
    gn.by.pa <- tapply(1:nrow(phensim.output), phensim.output[[1]], function(x) ((phensim.output[x,])[,c(3,7)]))
    gn.by.pa <- Filter(function (x) (length(x) > 0), lapply(gn.by.pa, function(x)(setNames(x[[2]], x[[1]]))))
    pathways.names <- unique(phensim.output[,c(1,2)])
    pathways.names <- setNames(pathways.names[[2]], pathways.names[[1]])
    return (list(
        pa=pathway.output,
        ge=genes.output,
        ep=ep.output,
        ep.by.pa=ep.by.pa,
        gn.by.pa=gn.by.pa,
        pn=pathways.names
    ))
}

raw.corr <- function () {
    x <- inf.data$ep
    y <- drug.data$ep
    c  <- intersect(names(x), names(y))
    x  <- x[c]
    y  <- y[c]
    xm <- mean(x)
    ym <- mean(y)
    x  <- x - xm
    y  <- y - ym
    sp <- sqrt(sum(x ^ 2)) * sqrt(sum(y ^ 2))
    a <- sum(x * y)
    return ((a / sp))
}

label.bold <- function(src, bolder) {
    b.vec <- rep("plain", length(src))
    b.vec[src %in% bolder] <- "bold"
    return (b.vec)
}

partial.corr <- function (pp) {
    x <- unlist(inf.data$ep.by.pa)
    y <- unlist(drug.data$ep.by.pa)
    c  <- intersect(names(x), names(y))
    x  <- x[c]
    y  <- y[c]
    xm <- mean(x)
    ym <- mean(y)
    x  <- x - xm
    y  <- y - ym
    sp <- sqrt(sum(x ^ 2)) * sqrt(sum(y ^ 2))
    t <- paste(pp,names(inf.data$ep.by.pa[[pp]]),sep = ".")
    a <- sum(x[intersect(t, c)] * y[intersect(t,c)])
    return ((a / sp))
}

df.data.corr <- NULL
n.tot        <- 20

df.data.all <- data.frame(name=drugs.names, Correlation=0, row.names = drugs)

for (drug in drugs) {
    dir.create(file.path(out.dir, drug), recursive = TRUE)
    inf.data  <- read.phensim(infected.base, NULL)
    drug.data <- read.phensim(sprintf(drugs.base, drug), NULL)
    pcorr <- na.omit(sapply(intersect(names(inf.data$ep.by.pa), names(drug.data$ep.by.pa)), function(pp) {
        return (partial.corr(pp))
    }))
    ocorr <- na.omit(sapply(intersect(names(inf.data$ep.by.pa), names(drug.data$ep.by.pa)), function(pp) {
        a <- na.omit(inf.data$ep.by.pa[[pp]])
        b <- na.omit(drug.data$ep.by.pa[[pp]])
        c <- intersect(names(a),names(b))
        return (cor(a[c], b[c], method = "pearson"))
    }))
    df.data <- data.frame(pathway=names(pcorr), name=inf.data$pn[names(pcorr)], Correlation=unname(pcorr))
    df.data.ep <- df.data[order(df.data$Correlation),]
    df.data1 <- data.frame(pathway=names(ocorr), name=inf.data$pn[names(ocorr)], Correlation=unname(ocorr), Drug=drug, RAW=raw.corr())
    if (is.null(df.data.corr)) {
        df.data.corr <- df.data1
    } else {
        df.data.corr <- rbind(df.data.corr, df.data1)
    }
    df.data.all[drug, "Correlation"] <- sum(df.data$Correlation)
    cat(drug,sum(df.data$Correlation),sum(df.data$Correlation[df.data$Correlation < 0]),sum(df.data$Correlation[df.data$Correlation > 0]),quantile(abs(df.data.ep$Correlation), 0.40),"\n")
    tmp.neg <- df.data.ep[df.data.ep$Correlation < 0, ]
    tmp.neg <- tmp.neg[order(tmp.neg$Correlation, decreasing = FALSE),]
    tmp.pos <- df.data.ep[df.data.ep$Correlation > 0, ]
    tmp.pos <- tmp.pos[order(tmp.pos$Correlation, decreasing = TRUE),]
    if (nrow(tmp.neg) > 0) tmp.neg <- tmp.neg[1:min(n.tot,nrow(tmp.neg)),] else tmp.neg <- NULL
    if (nrow(tmp.pos) > 0) tmp.pos <- tmp.pos[1:min(n.tot,nrow(tmp.pos)),] else tmp.pos <- NULL
    df.data.ep.filt <- rbind(tmp.neg, tmp.pos)
    dff <- setdiff(imp.pathways, df.data.ep.filt$pathway)
    if (length(dff) > 0) {
        df.data.ep.filt <- rbind(df.data.ep.filt, df.data.ep[df.data.ep$pathway %in% dff,])
    }
    df.data.ep.filt <- df.data.ep.filt[order(df.data.ep.filt$Correlation),]
    important.pathways <- df.data.ep[df.data.ep$pathway %in% imp.pathways, "name"]
    # th.filter <- max(1e-04, quantile(abs(df.data.ep$Correlation), 0.40))
    # df.data.ep.filt <- df.data.ep[abs(df.data.ep$Correlation) > th.filter,]
    ppl <- ggplot(df.data.ep, aes(x = reorder(name, Correlation), y = Correlation)) +
        geom_col(aes(fill=Correlation)) +
        scale_fill_gradient2(low = "blue", mid="gray", high = "orange", midpoint = 0) +
        labs(x="", y="Partial Correlation") + geom_hline(yintercept=0) +
        theme_light() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(),
                              axis.title.x=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank())
    ggsave(filename = paste0(out.dir, "/", drug, "/partial.png"), plot = ppl, width = 35, height = 20, units = "cm", dpi=600)
    
    ppl <- ggplot(df.data.ep, aes(x = reorder(name, Correlation), y = Correlation)) +
        geom_col(aes(fill=Correlation)) +
        scale_fill_gradient2(low = "blue", mid="gray", high = "orange", midpoint = 0) +
        labs(x="", y="Partial Correlation") + geom_hline(yintercept=0) +
        theme_light() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(),
                              axis.text.x = element_text(size = 10, angle = 300, hjust = 0, vjust = 0.3),
                              axis.title.x=element_blank())
    ggsave(filename = paste0(out.dir, "/", drug, "/partial_with_titles.png"), plot = ppl, width = 100, height = 20, units = "cm", dpi=600)
    
    ppl <- ggplot(df.data.ep.filt, aes(x = reorder(name, Correlation), y = Correlation)) +
        geom_col(aes(fill=Correlation)) +
        scale_fill_gradient2(low = "blue", mid="gray", high = "orange", midpoint = 0) +
        labs(x="", y="Partial Correlation") + geom_hline(yintercept=0) +
        theme_light() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(),
                              axis.text.x = element_text(size = 16, angle = 290, hjust = 0, vjust = 0.3,face=label.bold(df.data.ep.filt$name, important.pathways)),
                              axis.title.x=element_blank())
    ggsave(filename = paste0(out.dir, "/", drug, "/partial_top_and_important.png"), plot = ppl, width = 30, height = 30, units = "cm", dpi=600)
    
    df.data.immune.ep <- df.data.ep[df.data.ep$pathway %in% immune.pathways,]
    ppl <- ggplot(df.data.immune.ep, aes(x = reorder(name, Correlation), y = Correlation)) +
      geom_col(aes(fill=Correlation)) +
      scale_fill_gradient2(low = "blue", mid="gray", high = "orange", midpoint = 0) +
      labs(x="", y="Partial Correlation") + geom_hline(yintercept=0) +
      theme_light() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(),
                            axis.text.x = element_text(size = 10, angle = 290, hjust = 0, vjust = 0.3),
                            axis.title.x=element_blank())
    ggsave(filename = paste0(out.dir, "/", drug, "/partial_immune_pathways.png"), plot = ppl, width = 30, height = 30, units = "cm", dpi=600)
}

pp1 <- ggplot(df.data.all, aes(reorder(name, Correlation), Correlation)) +
    geom_col(aes(fill=Correlation)) +
    scale_fill_gradient2(low = "green", mid="gray", high = "red", midpoint = 0) +
    labs(x="", y="Pearson Correlation") + geom_hline(yintercept=0) +
    theme_light() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(),
                          axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
                          axis.title.x=element_blank()) #,axis.text.x=element_blank(),axis.ticks.x=element_blank())
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
write.csv(df.data.all, "../tables/signature_correlation.csv", row.names = FALSE)
ggsave(file.path(out.dir, "correlation.png"), pp1, width = 7, height = 4, dpi=600)



