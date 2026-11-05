library(tidyverse)
library(readxl)

cal_maf <- function(dataset){ 
  dataset <- as.data.frame(dataset)
  maf_df <- data.frame(matrix(ncol = 5, nrow = length(colnames(dataset)))) 
  colnames(maf_df) <- c('probe', 'maf', 'A1', 'A2', 'obs') 
  for (i in 1:length(colnames(dataset))){ 
    if (length(unique(dataset[,i])) == 1){ 
      maf_i <- 0 
      maf_df[i,1] <- colnames(dataset)[i] 
      maf_df[i,2] <- maf_i 
    } else { 
      freq <- sort(table(dataset[,i], useNA = 'no'), decreasing = T) 
      maf_i <- freq[2]/(freq[1] + freq[2]) 
      maf_df[i,1] <- colnames(dataset)[i] 
      maf_df[i,2] <- maf_i 
      maf_df[i,3] <- names(freq)[1] 
      maf_df[i,4] <- names(freq)[2] 
      maf_df[i,5] <- freq[1] + freq[2] 
    }
  }  
  return(maf_df) 
} 
rm_het <- function(dataset){
  het_codes <- c('K', 'R', 'W', 'S', 'M', 'Y')
  has_het <- vapply(dataset, function(x) any(x %in% het_codes), logical(1))
  dataset <- dataset[, !has_het, drop = FALSE]
  return(dataset)
}
halve_snpdf <- function(dataset){
  if (is.data.frame(dataset) == T){
    maf_max <- cal_maf(dataset) %>% 
      slice_max(order_by = maf) %>% 
      arrange(desc(obs)) 
    selected_probe <- maf_max[1,1] 
    allele_max <- maf_max[1,3] 
    allele_min <- maf_max[1,4]
    subset1 <- dataset[dataset[,selected_probe] == allele_max,] 
    subset2 <- dataset[dataset[,selected_probe] == allele_min,]
    subset_list <- list(subset1, subset2) 
    dataset_name <- deparse(substitute(dataset)) 
    name_max <- paste(dataset_name, 1, sep = '') 
    name_min <- paste(dataset_name, 2, sep = '') 
    names(subset_list) <- c(name_max, name_min) 
    subset_list <- append(subset_list, selected_probe) 
    names(subset_list)[length(subset_list)] <- 'probe'
    return(subset_list)
  } else {
    if (is.list(dataset) == T){
      selected_probes <- lapply(dataset, cal_maf) %>%  
        purrr::reduce(full_join, by='probe') %>% 
        mutate(maf_sum = rowSums(select(., starts_with("maf"))),
               obs_sum = rowSums(select(., starts_with("obs")))) %>% 
        slice_max(order_by = maf_sum) %>% 
        arrange(desc(obs_sum))
      selected_probe <- selected_probes[1,1] 
      allele_max <- selected_probes[1,3] 
      allele_min <- selected_probes[1,4]
      subset_list <- list(lapply(dataset, function(x) x[x[,selected_probe] == allele_max,]), 
                          lapply(dataset, function(x) x[x[,selected_probe] == allele_min,])) 
      for (i in 1:2){ 
        subset_list_names <- names(subset_list[[i]])
        new_names <- paste(subset_list_names, i, sep = '')
        names(subset_list[[i]]) <- new_names
      }
      subset_list <- list_flatten(subset_list, name_spec = "{inner}") 
      subset_list <- append(subset_list, selected_probe)
      names(subset_list)[length(subset_list)] <- 'probe'
      return(subset_list) 
    } else {
      stop('The input must be a dataframe or a list') 
    }
  }
} 
snp_finder <- function(dataset){ 
  num_dis_var <- length(rownames(dataset))
  sel_probes <- vector() 
  dis_var <- vector()
  subsets <- halve_snpdf(dataset) 
  sel_probes <- append(sel_probes, subsets['probe'][[1]]) 
  subsets['probe'] <- NULL 
  while (length(dis_var) < num_dis_var){ 
    subsets <- halve_snpdf(subsets) 
    if (any(rapply(subsets, is.na)) == F){
      sel_probes <- append(sel_probes, subsets['probe'][[1]])
      subsets['probe'] <- NULL
      subset_var <- lapply(subsets, rownames) 
      index_rm <- vector()
      for (i in 1:length(subset_var)){ 
        if (length(subset_var[[i]]) %in% c(0, 1, NA)){ 
          dis_var <- append(dis_var, subset_var[[i]]) 
          index_rm <- append(index_rm, i) 
        }
      }
      if (length(index_rm) != 0){ 
        subsets <- subsets[-index_rm] 
        message(length(dis_var), ' varieties discriminated using ', length(sel_probes), ' variants') 
      } 
    } else {
      nondis_var <- length(rownames(dataset)) - length(dis_var)
      message('Discriminated ', length(dis_var), ' varieties using ', length(sel_probes), ' variants')
      message('Impossible to find other SNPs able to discriminate the remaining ', nondis_var,' varieties')
      return(sel_probes)
    }
  }
  print(paste('Discriminated', length(dis_var), 'varieties using', length(sel_probes), 'variants'))
  return(sel_probes)
} 
import_biomark_results <- function(path){
  df <- read_xlsx(path = path)
  col_names <- c('ID', 'Assay', 'AlleleX', 'AlleleY', 'Name', 'Type', 'Auto', 'confidence', 'Final','Converted', 'intX', 'intY', 'comment' )
  colnames(df) <- col_names
  df <- df[-c(1,2),]
  df <- df %>% dplyr::filter(Final != 'Invalid', Final != 'No Call', Final != 'NTC')
  return(df)
}
homozigosity <- function(x) {
  lung_hom <- if (!is.null(x$hom_snps)) length(x$hom_snps) else 0
  lung_invalid <- if (!is.null(x$invalid_snps)) length(x$invalid_snps) else 0
  lung_het <- if (!is.null(x$het_snps)) length(x$het_snps) else 0
  somma <- lung_het + lung_hom
  return(lung_hom / somma)
}
invalid_ratio <- function(x) {
  lung_hom <- if (!is.null(x$hom_snps)) length(x$hom_snps) else 0
  lung_invalid <- if (!is.null(x$invalid_snps)) length(x$invalid_snps) else 0
  lung_het <- if (!is.null(x$het_snps)) length(x$het_snps) else 0
  somma <- lung_het + lung_hom + lung_invalid
  return(lung_invalid / somma)
}
paste_results <- function(x, result) {
  if (!is.null(x[[result]])) {
    paste(x[[result]], collapse = ",")
  } else {
    NA  
  }
}
wheat_line_finder <- function(out_biomark, reference){
  out <- list()
  for (sample in unique(out_biomark$Name)){
    df <- reference
    sample_df <- out_biomark %>% filter(Name == sample)
    het_snps <- vector()
    hom_snps <- vector()
    for (probe in unique(sample_df$Assay)){
      probe_df <- sample_df %>% filter(Assay == probe)
      if (length(probe_df$Name) > 1){
        stop('Duplicate samples found. Please, rename or remove duplicates')
      }
      allele <- probe_df$Final
      if (allele %in% c('XX', 'YY', 'XY')){
        if (allele == 'XY'){
          het_snps <- append(het_snps, probe)
        } else {
          df <- df %>% filter(.data[[probe]] == allele | is.na(.data[[probe]]))
          hom_snps <- append(hom_snps, probe)
        }
      } else {
        stop('Unrecognized allele', ' "', allele, '"')
      }
    }
    invalid_snps <- setdiff(colnames(reference), c(hom_snps, het_snps))
    out[[sample]] <- list(vars = rownames(df), 
                           hom_snps = hom_snps,
                           het_snps = het_snps, 
                           invalid_snps = invalid_snps)
  }
  names <- names(out)
  vars <- lapply(out, paste_results, "vars")
  hom_snps <- lapply(out, paste_results, "hom_snps")
  het_snps <- lapply(out, paste_results, "het_snps")
  invalid_snps <- lapply(out, paste_results, "invalid_snps")
  hom_ratio <- sapply(out, homozigosity)
  invalids <- sapply(out, invalid_ratio)
  # Crea il dataframe con i nomi delle liste e gli elementi vars, hom_snps, het_snps e invalid_snps
  df_wlf <- data.frame(
    Sample = names,
    Varieties = unlist(vars),
    Hom_SNPs = unlist(hom_snps),
    Het_SNPs = unlist(het_snps),
    Invalid_SNPs = unlist(invalid_snps),
    Homozigosity = hom_ratio,
    Invalid_SNPs_ratio = invalids,
    stringsAsFactors = FALSE, row.names = NULL
  )
  return(df_wlf)
}



df <- read.csv(file = 'cursa_genotyping/df_snp_10_ramirez.txt', row.names = 1, sep = ',', check.names = F)

snp_finder(df)

res <- import_biomark_results('cursa_genotyping/260107_finale.xlsx')


ref <- read.table('cursa_genotyping/reference.txt', check.names = F)

res <- import_biomark_results('cursa_genotyping/example_biomark.xlsx')

wlf <- wheat_line_finder(res, ref)

