# Builds the node x virus matrix of PHENSIM activity scores restricted to the
# predicted (non-input) nodes of each infection.
# For each simulation, rows with missing values are removed and the nodes
# supplied as input to that simulation (Is Direct Target == "Yes") are dropped,
# so that input DEGs appear as NA in the output matrix.
# Output: ../excels/viral_comparison_data.xlsx (used by heatmaps.R)
library(dplyr)
library(openxlsx)
files <- c(
  "SARS-COV2" = "../simulations/A549_COV2_MOI_2.tsv.gz",
  "HPIV3"    = "../simulations/A549_HPIV3.tsv.gz",
  "HRV"      = "../simulations/A549_HRV_24hpi.tsv.gz",
  "IAV"      = "../simulations/A549_IAV.tsv.gz",
  "RSV"      = "../simulations/A549_RSV.tsv.gz"
)
read.predicted <- function(f) {
  d <- na.omit(read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE))
  d <- d[d[[6]] == "No", ]
  unique(d[, c(3, 4, 7)])
}
filtered.data <- lapply(files, read.predicted)
for (i in seq_along(filtered.data)) {
  colnames(filtered.data[[i]]) <- c("gene_id", "gene_name", names(files)[i])
}
tmp <- filtered.data[[1]]
for (i in 2:length(filtered.data)) {
  tmp <- tmp %>% full_join(filtered.data[[i]], by = c("gene_id", "gene_name"))
}
write.xlsx(tmp, file = "../excels/viral_comparison_data.xlsx", keepNA = TRUE)
