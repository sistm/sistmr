#' Function to preprocess data before visualization with Fingerprint.R
#'
#' @param res_dgsaseq an object of \code{dgsa_seq} function in \code{dearseq} package.
#' @param data_log2FC  a data.frame with genes in rownames and if (time == NULL) 1 column with Fold Change else several columns are allowed but colnames must contain time's string characters.
#' @param time a string character to filter on time. This time must be present on \code{datalog2FC}'s colnames. Default is \code{NULL}.
#' @param geneset_modules a string character "BTM" or "Chaussabel" to use genesets included or an other gmt object. Default is \code{Chaussabel}.
#'
#' @return a \code{data.frame} object
#' 
#' @author Quentin Laval & Mélanie Huchon
#' 
#' @keywords internal
#'
table_GS <- function(res_dgsaseq,
                     data_log2FC,
                     time = NULL,
                     geneset_modules) {
  
  if (length(time) > 1) 
    stop("time must be a single character string")
  if (!is.null(time) && !is.character(time)) 
    stop("time must be a character string, a pattern present in 'data_log2FC' colnames")
  
  # Create dataframe with geneset's name, pvalue, description, foldchange and aggregate by geneset
  res <- data.frame(gene_set = rownames(res_dgsaseq$pvals),
                    adjusted_pvalues = res_dgsaseq$pvals$adjPval,
                    description = NA_character_,
                    median_log2FC = NA_real_,
                    aggregate = NA_character_)
  
  # Function to compute median fold change
  compute_fc <- function(genes) {
    cols <- if (is.null(time)) colnames(data_log2FC) 
    else colnames(data_log2FC)[stringr::str_detect(colnames(data_log2FC), time)]
    median(data_log2FC[genes, cols], na.rm = TRUE)
  }

  for (i in seq_len(nrow(res))) {
    
    # Get geneset id
    mod <- res$gene_set[i]
    idx <- which(geneset_modules$geneset.names == mod)
    
    if (length(idx) == 0) {
      if (!is.na(suppressWarnings(as.numeric(mod)))) idx <- as.numeric(mod) else next
    }
    
    res$description[i]  <- geneset_modules$geneset.descriptions[idx]
    res$aggregate[i]    <- geneset_modules$Cluster[idx]
    res$median_log2FC[i] <- compute_fc(geneset_modules$genesets[[mod]])
    rownames(res)[i]    <- geneset_modules$geneset.names[idx]
  }
  na.omit(res)
}



