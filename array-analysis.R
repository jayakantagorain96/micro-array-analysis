# ---- Load libraries ----
library(GEOquery)
library(limma)
library(sva)

# ---- Helper function to extract gene-level expression ----
get_expr_with_symbols <- function(gse_id) {
  message("Processing: ", gse_id)
  
  gse <- getGEO(gse_id, GSEMatrix = TRUE)[[1]]
  expr <- exprs(gse)
  pdata <- pData(gse)
  annot <- fData(gse)
  
  # robust search for gene symbol column
  possible_cols <- c("gene symbol", "gene_symbol", "symbol", "gene", "gene_symbol")
  sym_col <- intersect(possible_cols, tolower(colnames(annot)))
  
  if(length(sym_col) == 0) stop(paste("No gene symbol column found for", gse_id))
  genes <- annot[[which(tolower(colnames(annot)) %in% sym_col)[1]]]
  
  # take first symbol if multiple
  genes <- sapply(strsplit(as.character(genes), "///"), function(x) trimws(x[1]))
  
  keep <- !is.na(genes) & genes != ""
  expr <- expr[keep, , drop = FALSE]
  genes <- genes[keep]
  
  expr_gene <- limma::avereps(expr, ID = genes)
  rownames(expr_gene) <- make.unique(as.character(rownames(expr_gene)))
  
  return(list(expr = expr_gene, pdata = pdata, gse_id = gse_id))
}

# ---- Load datasets ----
# Tumor datasets
gse1 <- get_expr_with_symbols("GSE63885")   # 101 ovarian cancer
gse2 <- get_expr_with_symbols("GSE73614")   # 107 high-grade ovarian cancer
gse3 <- get_expr_with_symbols("GSE65986")   # 55 ovarian cancer

# Mixed datasets: only select normal samples
gse4 <- get_expr_with_symbols("GSE6008")    # mixed, take 4 normal
gse5 <- get_expr_with_symbols("GSE18520")   # mixed, take 10 normal
gse6 <- get_expr_with_symbols("GSE40595")   # mixed, take 8 normal

# ---- Subset only normal samples from mixed datasets ----
gse4_norm <- gse4$expr[, grepl("normal|control", tolower(gse4$pdata$source_name_ch1))]
gse5_norm <- gse5$expr[, grepl("normal|control", tolower(gse5$pdata$source_name_ch1))]
gse6_norm <- gse6$expr[, grepl("normal|control", tolower(gse6$pdata$source_name_ch1))]

# ---- Union of all genes across datasets ----
all_genes <- unique(c(
  rownames(gse1$expr),
  rownames(gse2$expr),
  rownames(gse3$expr),
  rownames(gse4_norm),
  rownames(gse5_norm),
  rownames(gse6_norm)
))

# ---- Helper to pad matrices with missing genes as NA ----
pad_matrix <- function(expr, all_genes) {
  m <- matrix(NA, nrow = length(all_genes), ncol = ncol(expr),
              dimnames = list(all_genes, colnames(expr)))
  common <- intersect(rownames(expr), all_genes)
  m[common, ] <- expr[common, ]
  return(m)
}

# ---- Pad all matrices ----
expr1_pad <- pad_matrix(gse1$expr, all_genes)
expr2_pad <- pad_matrix(gse2$expr, all_genes)
expr3_pad <- pad_matrix(gse3$expr, all_genes)
expr4_pad <- pad_matrix(gse4_norm, all_genes)
expr5_pad <- pad_matrix(gse5_norm, all_genes)
expr6_pad <- pad_matrix(gse6_norm, all_genes)

# ---- Combine all datasets ----
expr_combined <- cbind(expr1_pad, expr2_pad, expr3_pad,
                       expr4_pad, expr5_pad, expr6_pad)

# ---- Build batch and group vectors ----
batch <- factor(c(
  rep("GSE63885", ncol(expr1_pad)),
  rep("GSE73614", ncol(expr2_pad)),
  rep("GSE65986", ncol(expr3_pad)),
  rep("GSE6008",  ncol(expr4_pad)),
  rep("GSE18520", ncol(expr5_pad)),
  rep("GSE40595", ncol(expr6_pad))
))

group <- factor(c(
  rep("Tumor", ncol(expr1_pad)),
  rep("Tumor", ncol(expr2_pad)),
  rep("Tumor", ncol(expr3_pad)),
  rep("Normal", ncol(expr4_pad)),
  rep("Normal", ncol(expr5_pad)),
  rep("Normal", ncol(expr6_pad))
))



# 1. Find common genes across all datasets
common_genes <- Reduce(intersect, list(
  rownames(gse1$expr),
  rownames(gse2$expr),
  rownames(gse3$expr),
  rownames(gse4_norm),
  rownames(gse5_norm),
  rownames(gse6_norm)
))

# 2. Subset datasets to common genes
expr1_sub <- gse1$expr[common_genes, ]
expr2_sub <- gse2$expr[common_genes, ]
expr3_sub <- gse3$expr[common_genes, ]
expr4_sub <- gse4_norm[common_genes, ]
expr5_sub <- gse5_norm[common_genes, ]
expr6_sub <- gse6_norm[common_genes, ]

# 3. Combine into one matrix
expr_combined <- cbind(expr1_sub, expr2_sub, expr3_sub,
                       expr4_sub, expr5_sub, expr6_sub)

# 4. Build group vector
group <- factor(c(
  rep("Tumor", ncol(expr1_sub) + ncol(expr2_sub) + ncol(expr3_sub)),
  rep("Normal", ncol(expr4_sub) + ncol(expr5_sub) + ncol(expr6_sub))
))

# Check each dataset individually
lapply(list(gse1$expr, gse2$expr, gse3$expr, gse4_norm, gse5_norm, gse6_norm),
       function(x) grep("IL4R", rownames(x), value = TRUE, ignore.case = TRUE))

# Prepare a list of datasets
datasets <- list(gse1$expr, gse2$expr, gse3$expr, gse4_norm, gse5_norm, gse6_norm)
names(datasets) <- c("GSE63885","GSE73614","GSE65986","GSE6008","GSE18520","GSE40595")

# Extract IL4R row for each dataset (if missing, fill with NA)
il4r_list <- lapply(datasets, function(x){
  row <- grep("IL4R", rownames(x), value = TRUE, ignore.case = TRUE)
  if(length(row) == 0){
    # fill with NA
    return(rep(NA, ncol(x)))
  } else {
    return(x[row[1], ])
  }
})

# Combine into a single vector
il4r_values <- unlist(il4r_list)

# Build group vector
group <- c(
  rep("Tumor", ncol(gse1$expr)),
  rep("Tumor", ncol(gse2$expr)),
  rep("Tumor", ncol(gse3$expr)),
  rep("Normal", ncol(gse4_norm)),
  rep("Normal", ncol(gse5_norm)),
  rep("Normal", ncol(gse6_norm))
)

# Simple boxplot
boxplot(il4r_values ~ group,
        col = c("salmon", "skyblue"),
        main = "IL4R expression (Tumor vs Normal)",
        ylab = "Expression",
        outline = TRUE)


