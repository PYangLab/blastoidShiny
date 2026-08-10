# Blastoid benchmarking app - helper functions and reference data loading.

suppressPackageStartupMessages({
  library(dbplyr)
  library(SingleCellExperiment)
  
  library(Cepo)
  
  library(ggpubr)
  library(corrplot)
  
  
  library(funkyheatmap)
  library(dplyr, warn.conflicts = FALSE)
  library(tibble, warn.conflicts = FALSE)
  
})

#meanMat，propMat，cepoRes
load("./data/npn_cross_species_data.RData", verbose = TRUE) # Y
cepoResSpecies = cepoRes

load("./data/blastoid_cepo_major_data.RData", verbose = TRUE) # Y

load("./data/blastoid_proptoplot_major.RData", verbose = TRUE) # Y
proptoplot_major = proptoplot

load("./data/blastoid_cepo_minor_data.RData", verbose = TRUE) # Y

load("./data/blastoid_lineage2lineage.RData", verbose = TRUE) # Y

load("./data/blastoid_proptoplot_minor.RData", verbose = TRUE) # Y
proptoplot_minor = proptoplot

load(file = "./data/invivo_cepo.RData", verbose = TRUE) # Y
load("./data/npn_cross_species_data.RData", verbose = TRUE) # Y

load("./data/query_data.RData", verbose = T) # Y

validate_query_sce <- function(sce) {
  if (!methods::is(sce, "SingleCellExperiment"))
    stop("Uploaded file is a '", class(sce)[1],
         "', not a SingleCellExperiment.", call. = FALSE)
  if (!"logcounts" %in% SummarizedExperiment::assayNames(sce))
    stop("SingleCellExperiment has no 'logcounts' assay. Found: ",
         paste(SummarizedExperiment::assayNames(sce), collapse = ", "), call. = FALSE)
  missing <- setdiff(c("major_label", "minor_label"), colnames(SummarizedExperiment::colData(sce)))
  if (length(missing))
    stop("colData is missing required column(s): ", paste(missing, collapse = ", "),
         call. = FALSE)
  if (is.null(colnames(sce)))
    stop("Object has no cell names (colnames). Please set colnames(sce) before uploading.",
         call. = FALSE)
  if (anyDuplicated(colnames(sce)))
    stop("Cell names (colnames) must be unique; found ",
         sum(duplicated(colnames(sce))), " duplicate(s).", call. = FALSE)
  ml <- as.character(sce$minor_label)
  ml <- ml[!is.na(ml) & ml != "NA"]
  if (!length(ml))
    stop("minor_label is entirely NA - no cells left to analyse.", call. = FALSE)
  if (!any(grepl("_E[0-9.]+$", ml)))
    stop("No minor_label value matches the required '<Lineage>_E<day>' format ",
         "(e.g. 'Epiblast_E7'). Found for example: ",
         paste(utils::head(unique(ml), 3), collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

compute_query_lineage2lineage <- function(query_cepo_minor, cepoRes_minor_ref, n_genes = 500) {

  fix <- function(v) gsub("Primitive.Endoderm", "Primitive Endoderm",
                          gsub("Early.blastocyst", "Early blastocyst", v))

  iv <- cepoRes_scReClassified
  gi <- Reduce(intersect, lapply(iv, function(x) rownames(x$stats)))
  cepoMat_iv <- do.call(cbind, lapply(iv, function(x) x$stats[gi, ]))
  grp <- colnames(cepoMat_iv)
  grp <- gsub(paste0(paste(unique(sapply(strsplit(colnames(cepoMat_iv), "[.]"), "[[", 1)),
                           collapse = ".|"), "."), "", grp)
  cepoMatAve <- do.call(cbind, lapply(unique(grp), function(g) {
    tmp <- cepoMat_iv[, grp == g]
    if (is.null(dim(tmp))) tmp else rowMeans(as.matrix(tmp))
  }))
  colnames(cepoMatAve) <- fix(paste0("invivo.", unique(grp)))
  colnames(cepoMat_iv) <- fix(colnames(cepoMat_iv))

  topGenes <- unique(unlist(lapply(seq_len(ncol(cepoMatAve)), function(i)
    names(sort(cepoMatAve[, i], decreasing = TRUE))[1:n_genes])))
  cepoMatAve_subset <- cepoMatAve[topGenes, ]

  x <- query_cepo_minor$stats
  colnames(x) <- paste0("Query.", fix(colnames(x)))

  gi_invitro <- Reduce(intersect, lapply(cepoRes_minor_ref, function(z) rownames(z$stats)))
  o_ref <- intersect(gi_invitro, rownames(cepoMatAve_subset))
  o_ref <- intersect(o_ref, rownames(cepoMat_iv))
  o <- intersect(o_ref, rownames(x))
  if (length(o) < 100)
    stop("Only ", length(o), " of the reference panel's ", length(o_ref),
         " genes are present in the uploaded data - too few to compute ",
         "lineage similarity.", call. = FALSE)
  message("compute_query_lineage2lineage: ", length(o), "/", length(o_ref),
          " reference genes present in the query")

  corMat <- cor(as.matrix(cbind(x[o, ], cepoMatAve_subset[o, ])), method = "pearson")

  ci <- corMat[grepl("invivo", colnames(corMat)), grepl("invivo", colnames(corMat))]
  rownames(ci) <- gsub("invivo.", "", rownames(ci))
  cq <- corMat[!grepl("invivo", colnames(corMat)), grepl("invivo", colnames(corMat)),
               drop = FALSE]

  d <- do.call(rbind, lapply(seq_len(nrow(cq)), function(k) {
    corRes <- cq[k, ]
    cty_k <- sub("^Query\\.", "", rownames(cq)[[k]])
    do.call(rbind, lapply(seq_len(nrow(ci)), function(i) data.frame(
      cor   = cor.test(ci[i, ], corRes, method = "pearson")$estimate,
      query = rownames(cq)[[k]],
      coi   = rownames(ci)[[i]] %in% cty_k,
      cty   = rownames(ci)[[i]]
    )))
  }))
  d$query_dataset <- "Query"
  d$query_cty     <- sub("^Query\\.", "", d$query)
  d$cty_major     <- sapply(strsplit(d$cty, "_"), "[[", 1)
  d
}

prep_sce <- function(sce){
  validate_query_sce(sce)
  sce$major_label = sub('Primitive Endoderm', 'Hypoblast', sce$major_label)
  sce$minor_label = sub('Primitive Endoderm', 'Hypoblast', sce$minor_label)

  keep_cty = names(which(table(sce$minor_label) > 5))
  idx_cty = sce$minor_label %in% keep_cty

  query_cepo_minor = Cepo::Cepo(logcounts(sce)[, idx_cty],
                                sce$minor_label[idx_cty],
                                exprsPct = 0.1, minCells = 5)

  keep_cty = names(which(table(sce$major_label) > 5))
  idx_cty = sce$major_label %in% keep_cty

  query_cepo_major = Cepo::Cepo(logcounts(sce)[, idx_cty],
                                sce$major_label[idx_cty],
                                exprsPct = 0.1, minCells = 5)
  
  
  proptoplot_query = data.frame(
    class = !is.na(sce$minor_label),
    lineage = sce$major_label,
    dataset = "Query",
    protocol= "Query"
  )
  rownames(proptoplot_query) <- paste0("Q", colnames(sce))
  
  proptoplot_major <- rbind(proptoplot_major, proptoplot_query)
  
  original_names <- names(cepoRes_major)
  cepoRes_major<- append(cepoRes_major, list(query_cepo_major))
  names(cepoRes_major) <- c(original_names, "Query")
  
  
  proptoplot_query = data.frame(
    lineage = sce$minor_label,
    dataset = "Query"
  )
  rownames(proptoplot_query) <- paste0("Q", colnames(sce))
  proptoplot_query = proptoplot_query[!is.na(proptoplot_query$lineage),]
  proptoplot_query$lineage <- as.character(proptoplot_query$lineage)
  parts = strsplit(proptoplot_query$lineage, "_")
  proptoplot_query$time = vapply(parts, function(p)
    if (length(p) >= 2) p[[2]] else NA_character_, character(1))
  proptoplot_query = proptoplot_query[!is.na(proptoplot_query$time) &
                                        proptoplot_query$time != "NA", ]
  proptoplot_query$time = suppressWarnings(as.numeric(gsub("E", "", proptoplot_query$time)))
  proptoplot_query = proptoplot_query[!is.na(proptoplot_query$time), ]
  
  proptoplot_query$protocol = 'Query'
  proptoplot_minor <- rbind(proptoplot_minor, proptoplot_query)
  
  original_names <- names(cepoRes_minor)
  cepoRes_minor <- append(cepoRes_minor, list(query_cepo_minor))
  names(cepoRes_minor) <- c(original_names, "Query")
  
  
  
  
  cepo_invivo_list = cepoRes_scReClassified_major
  geneIndex = Reduce(intersect, lapply(cepo_invivo_list, function(x) {
    rownames(x$stats)
  }))
  length(geneIndex)
  counter <- 0
  cepoMat = do.call(cbind, lapply(cepo_invivo_list, function(x) {
    counter <<- counter + 1
    mat = x$stats[geneIndex,]
    return(mat)
  }))
  
  group = colnames(cepoMat)
  group = gsub(paste0(paste(unique(sapply(strsplit(colnames(cepoMat), "[.]"), "[[", 1)), collapse = ".|"), "."), "", group)
  
  
  cepoMatAve = do.call(cbind, lapply(unique(group), function(x) {
    
    tmp = cepoMat[, group == x]
    if (is.null(dim(tmp))) {
      return(tmp)
    } else {
      return(rowMeans(as.matrix(tmp)))
    }
    
  }))
  colnames(cepoMatAve) = unique(group)
  colnames(cepoMatAve) = paste0("invivo.", colnames(cepoMatAve))
  colnames(cepoMatAve) = gsub("Early.blastocyst", "Early blastocyst", colnames(cepoMatAve))
  #colnames(cepoMatAve) = gsub("Primitive.Endoderm", "Primitive Endoderm", colnames(cepoMatAve))
  
  topGenes = unique(unlist(lapply(1:ncol(cepoMatAve), function(x) {
    names(sort(cepoMatAve[,x], decreasing = TRUE))[1:500]
  })))
  length(topGenes)
  cepoMatAve = apply(cepoMatAve, 2, rank)
  cepoMatAve_subset = cepoMatAve[topGenes,]
  nrow(cepoMatAve_subset)
  
  cepoPredList = cepoRes_major
  
  dftoplot = do.call(rbind, lapply(1:length(cepoPredList), function(i) {
    
    dataset = names(cepoPredList)[[i]]
    x = cepoPredList[[i]]$stats
    
    colnames(x) = gsub("Early.blastocyst", "Early blastocyst", colnames(x))
    #colnames(x) = gsub("Primitive.Endoderm", "Primitive Endoderm", colnames(x))
    x= apply(x, 2, rank)
    
    o = intersect(rownames(x), rownames(cepoMatAve_subset))
    length(o)
    combinedMat = cbind(x[o,], cepoMatAve_subset[o,])
    corMat = cor(as.matrix(combinedMat))
    colnames(corMat) = rownames(corMat) = colnames(combinedMat)
    
    corMat2 = corMat[!grepl("invivo", rownames(corMat)),grepl("invivo", rownames(corMat))]
    corMat2 = reshape2::melt(corMat2)
    corMat2$Var1 = as.character(corMat2$Var1)
    corMat2$Var1 = gsub('.*__', '', corMat2$Var1)
    
    
    corMat2$Var2 = as.character(corMat2$Var2)
    corMat2$Var2 = gsub("invivo.", "", corMat2$Var2)
    
    corMat2$dataset = dataset
    
    return(corMat2)
    
  }))
  dftoplot$type = dftoplot$Var1 == dftoplot$Var2
  dftoplot_cepo_major = dftoplot
  
  
  cepo_invivo_list = cepoRes_scReClassified
  geneIndex = Reduce(intersect, lapply(cepo_invivo_list, function(x) {
    rownames(x$stats)
  }))
  length(geneIndex)
  counter <- 0
  cepoMat = do.call(cbind, lapply(cepo_invivo_list, function(x) {
    counter <<- counter + 1
    mat = x$stats[geneIndex,]
    return(mat)
  }))
  
  group = colnames(cepoMat)
  group = gsub(paste0(paste(unique(sapply(strsplit(colnames(cepoMat), "[.]"), "[[", 1)), collapse = ".|"), "."), "", group)
  
  cepoMatAve = do.call(cbind, lapply(unique(group), function(x) {
    
    tmp = cepoMat[, group == x]
    if (is.null(dim(tmp))) {
      return(tmp)
    } else {
      return(rowMeans(as.matrix(tmp)))
    }
    
  }))
  colnames(cepoMatAve) = unique(group)
  colnames(cepoMatAve) = paste0("invivo.", colnames(cepoMatAve))
  colnames(cepoMatAve) = gsub("Early.blastocyst", "Early blastocyst", colnames(cepoMatAve))
  colnames(cepoMatAve) = gsub("Advanced.Mesoderm", "Advanced Mesoderm", colnames(cepoMatAve))
  colnames(cepoMatAve) = gsub("Axial.Mesoderm", "Axial Mesoderm", colnames(cepoMatAve))
  colnames(cepoMatAve) = gsub("Definitive.Endoderm", "Definitive Endoderm", colnames(cepoMatAve))
  colnames(cepoMatAve) = gsub("ExE.Endoderm", "ExE Endoderm", colnames(cepoMatAve))
  colnames(cepoMatAve) = gsub("ExE.Mesoderm", "ExE Mesoderm", colnames(cepoMatAve))
  colnames(cepoMatAve) = gsub("Nascent.Emergent.Mesoderm", "Nascent/Emergent Mesoderm", colnames(cepoMatAve))
  colnames(cepoMatAve) = gsub("Primitive.Streak", "Primitive Streak", colnames(cepoMatAve))
  
  topGenes = unique(unlist(lapply(1:ncol(cepoMatAve), function(x) {
    names(sort(cepoMatAve[,x], decreasing = TRUE))[1:500]
  })))
  length(topGenes)
  cepoMatAve2 = apply(cepoMatAve, 2, rank)
  cepoMatAve_subset = cepoMatAve2[topGenes,]
  
  nrow(cepoMatAve_subset)
  
  cepoPredList = cepoRes_minor
  
  dftoplot = do.call(rbind, lapply(1:length(cepoPredList), function(i) {
    
    dataset = names(cepoPredList)[[i]]
    x = cepoPredList[[i]]$stats
    
    colnames(x) = gsub("Early.blastocyst", "Early blastocyst", colnames(x))
    #colnames(x) = gsub("Primitive.Endoderm", "Primitive Endoderm", colnames(x))
    
    x= apply(x, 2, rank)
    o = intersect(rownames(x), rownames(cepoMatAve_subset))
    length(o)
    combinedMat = cbind(x[o,], cepoMatAve_subset[o,])
    corMat = cor(as.matrix(combinedMat))
    colnames(corMat) = rownames(corMat) = colnames(combinedMat)
    
    corMat2 = corMat[!grepl("invivo", rownames(corMat)),grepl("invivo", rownames(corMat))]
    corMat2 = reshape2::melt(corMat2)
    corMat2$Var2 = as.character(corMat2$Var2)
    corMat2$Var2 = gsub("invivo.", "", corMat2$Var2)
    corMat2$dataset = dataset
    
    return(corMat2)
    
  }))
  dftoplot$type = dftoplot$Var1 == dftoplot$Var2
  dftoplot_cepo_minor = dftoplot
  
  l2l_query <- compute_query_lineage2lineage(
    query_cepo_minor,
    cepoRes_minor_ref = cepoRes_minor[names(cepoRes_minor) != "Query"])
  
  l2l_combined <- rbind(lineage2lineage, l2l_query)
  rownames(l2l_combined) <- NULL

  return(list("cepoRes_minor" = cepoRes_minor, "cepoRes_major" = cepoRes_major, "proptoplot_minor" = proptoplot_minor, "proptoplot_major" = proptoplot_major, "dftoplot_cepo_minor" = dftoplot_cepo_minor, "dftoplot_cepo_major" = dftoplot_cepo_major, "lineage2lineage" = l2l_combined))
}


#benchmark_function(data$proptoplot_major, data$proptoplot_minor, data$dftoplot_cepo_major, data$dftoplot_cepo_minor, data$lineage2lineage, data$cepoRes_major)
benchmark_function <- function(proptoplot_major, proptoplot_minor, dftoplot_cepo_major, dftoplot_cepo_minor, lineage2lineage, cepoRes_major){
  display_order_dataset = c("GSE150578-Day9" , "GSE171820-Day4", "GSE177689-96h", "GSE158971-Day6",   "Query")
  
  ### Blastocyst-stage developmental correspondence - Lineage coverage
  proptoplot_minor$major_lineage = sub('_.*','',proptoplot_minor$lineage)
  stats1 = proptoplot_minor %>% dplyr::filter(time %in% c(6,7,8,9)) %>%
    dplyr::group_by(dataset, major_lineage) %>%
    dplyr::summarise(count = n()) %>%
    as.data.frame()
  
  stats1$count = stats1$count >= 3
  stats1 = stats1 %>%
    group_by(dataset) %>%
    summarise(coverage = sum(count))
  stats1 = as.data.frame(stats1)
  rownames(stats1) = stats1$dataset
  stats1 = stats1[, -1, drop = FALSE]
  rownames(stats1)=sub('GSE150578-LW60', 'GSE150578-Day9', rownames(stats1))
  stats1 <- stats1[display_order_dataset, , drop = FALSE]
  
  ### Blastocyst-stage developmental correspondence - Temporal fidelity
  tmp_df = proptoplot_minor[!proptoplot_minor$lineage %in% c('unassigned', 'unknown', 'NA'),]
  tmp_df$delta <- with(tmp_df,
       ifelse(time >= 6 & time <= 9, 0, # target window: no penalty
       time - 9) # later than E9: delta = day - 9
  )
  # Cell-wise score: 1 / (1 + delta)
  tmp_df$cell_score <- 1 / (1 + tmp_df$delta)
  
  blastoid_scores <- tmp_df %>%
    dplyr::group_by(dataset) %>%
    dplyr::summarise(
      temporal_fidelity = mean(cell_score)
    )
  blastoid_scores= as.data.frame(blastoid_scores)
  rownames(blastoid_scores) = blastoid_scores$dataset
  rownames(blastoid_scores)=sub('GSE150578-LW60', 'GSE150578-Day9', rownames(blastoid_scores))
  stats13 = blastoid_scores[display_order_dataset, 2, drop=FALSE]
  
  ### Blastocyst-stage developmental correspondence - Lineage synchrony
  tmp_df = proptoplot_minor[!proptoplot_minor$lineage %in% c('unassigned', 'unknown', 'NA'),]
  tmp_df$minor = tmp_df$lineage
  sync_df_compare <- tmp_df %>%
    dplyr::mutate(
      lineage = stringr::str_extract(minor, "^[^_]+"),
      stage   = stringr::str_extract(minor, "E\\d+$"),
      on_target = stage %in% c("E6", "E7", "E8", "E9")
    ) %>%
    dplyr::group_by(dataset, lineage) %>%
    dplyr::summarise(
      n_total = dplyr::n(),
      n_on_target = sum(on_target),
      .groups = "drop"
    ) %>%
    tidyr::complete(
      dataset,
      lineage = c("Epiblast", "Hypoblast", "Trophectoderm"),
      fill = list(n_total = 0, n_on_target = 0)
    ) %>%
    dplyr::mutate(
      frac_on_target = ifelse(
        n_total >= 3,
        n_on_target / n_total,
        0
      )
    ) %>%
    dplyr::select(dataset, lineage, n_total, n_on_target, frac_on_target) %>%
    tidyr::pivot_wider(
      names_from = lineage,
      values_from = c(n_total, n_on_target, frac_on_target),
      names_sep = "_"
    ) %>%
    dplyr::mutate(
      synchrony_score_min = pmin(
        frac_on_target_Epiblast,
        frac_on_target_Hypoblast,
        frac_on_target_Trophectoderm
      ),
      synchrony_score_mean = rowMeans(
        dplyr::across(
          c(
            frac_on_target_Epiblast,
            frac_on_target_Hypoblast,
            frac_on_target_Trophectoderm
          )
        ),
        na.rm = TRUE
      )
    )
  
  sync_score_only <- sync_df_compare %>%
    dplyr::select(
      dataset,
      frac_on_target_Epiblast,
      frac_on_target_Hypoblast,
      frac_on_target_Trophectoderm,
      synchrony_score_min,
      synchrony_score_mean
    )
  sync_score_only$lineage_synchrony = sync_score_only$synchrony_score_min
  synchrony_scores= as.data.frame(sync_score_only[,c('dataset', 'lineage_synchrony')])
  
  synchrony_scores = as.data.frame(synchrony_scores)
  rownames(synchrony_scores) = synchrony_scores$dataset
  rownames(synchrony_scores)=sub('GSE150578-LW60', 'GSE150578-Day9', rownames(synchrony_scores))
  stats2 <- synchrony_scores[display_order_dataset, , drop = FALSE]
  
  
  
  #stats2 = proptoplot_minor %>%
  #  group_by(dataset, lineage) %>%
  #  summarise(count = n()) %>%
  #  as.data.frame()
  #stats2$count = stats2$count >= 5
  #stats2 = stats2 %>%
  #  group_by(dataset) %>%
  #  summarise(heterogeneity = sum(count))
  #rownames(stats2) = stats2$dataset
  #stats2 = stats2[, -1, drop = FALSE]
  
  ### Proportion of condifently assigned cells to embryo reference states
  stats4 = proptoplot_major %>% 
    group_by(dataset, lineage) %>%
    summarise(propHigh = sum(class)/length(class))
  stats4 = stats4 %>%
    tidyr::pivot_wider(names_from = lineage, values_from = propHigh) %>%
    as.data.frame()
  stats4 = stats4[,1:4]
  rownames(stats4) = stats4$dataset
  colnames(stats4) = c("dataset", "highConfidence-Epi", "highConfidence-Hypo", "highConfidence-Troph")
  rownames(stats4)=sub('GSE150578-LW60', 'GSE150578-Day9', rownames(stats4))
  stats4 = stats4[display_order_dataset, -1, drop = FALSE]
  
  stats3 = rowMeans(stats4)
  stats3 = data.frame(
    highconfidence = stats3
  )
  
  ### Lineage and developmental stage fidelity - major
  stats6 = dftoplot_cepo_major %>%
    filter(type == TRUE) %>%
    group_by(dataset, Var2) %>%
    summarise(cepo_major = mean(value)) %>%
    as.data.frame()
  stats6 = stats6 %>%
    tidyr::pivot_wider(names_from = Var2, values_from = cepo_major) %>%
    as.data.frame()
  rownames(stats6) = stats6$dataset
  colnames(stats6) = c("dataset", "cepoMajor-Epi", "cepoMajor-Hypo", "cepoMajor-Troph")
  rownames(stats6)=sub('GSE150578-LW60', 'GSE150578-Day9', rownames(stats6))
  stats6 = stats6[display_order_dataset, -1, drop = FALSE]
  stats6[is.na(stats6)]=0
  
  stats5 = rowMeans(stats6)
  stats5 = data.frame(
    cepo_major = stats5
  )
  
  
  
  ### Lineage and developmental stage fidelity - minor
  tmp_df = dftoplot_cepo_minor
  tmp_df$lineage = sub('_.*','',tmp_df$Var1)
  tmp_df$stage = sub('.*_','',tmp_df$Var1)
  stats8 = tmp_df %>%
    filter(type == TRUE)  %>% dplyr::filter(stage %in% c('E6','E7','E8','E9')) 
  
  stats8 = stats8 %>%
    group_by(dataset, lineage) %>%
    summarise(cepo_minor = mean(value)) %>%
    as.data.frame()
  stats8 = stats8 %>%
    tidyr::pivot_wider(names_from = lineage, values_from = cepo_minor) %>%
    as.data.frame()
  rownames(stats8) = stats8$dataset
  colnames(stats8) = c("dataset", "cepoMinor-Epi", "cepoMinor-Hypo", "cepoMinor-Troph")
  rownames(stats8)=sub('GSE150578-LW60', 'GSE150578-Day9', rownames(stats8))
  stats8 = stats8[display_order_dataset, -1, drop = FALSE]
  stats8[is.na(stats8)] = 0
  
  stats7 = rowMeans(stats8)
  stats7 = data.frame(
    cepo_minor = stats7
  )
  
  
  ### Preservation of between-lineage structure
  tmp_df = lineage2lineage
  tmp_df$query_stage = sub('.*_','',tmp_df$query_cty)
  stats10 = tmp_df %>%
    filter(coi == TRUE) %>% dplyr::filter(query_stage %in% c('E6','E7','E8','E9')) %>% 
    group_by(query_dataset, cty_major) %>%
    summarise(lineage = mean(cor)) %>% 
    as.data.frame()
  stats10  = stats10 %>%
    tidyr::pivot_wider(names_from = cty_major, values_from = lineage) %>%
    as.data.frame()
  rownames(stats10) = stats10$query_dataset
  colnames(stats10) = c("dataset", "lineage-Epi", "lineage-Hypo", "lineage-Troph")
  rownames(stats10)=sub('GSE150578-HTDM', 'GSE150578-Day9', rownames(stats10))
  rownames(stats10)=sub('GSE158971-EPSC', 'GSE158971-Day6', rownames(stats10))
  rownames(stats10)=sub('GSE171820-N2B', 'GSE171820-Day4', rownames(stats10))
  rownames(stats10)=sub('GSE177689-PALLY', 'GSE177689-96h', rownames(stats10))
  stats10 = stats10[display_order_dataset,-1, drop = FALSE]
  stats10[is.na(stats10)]=0
  
  stats9= rowMeans(stats10)
  stats9 = data.frame(
    lineage = stats9
  )
  
  ### Similarity to non-human primate embryos
  n_genes_npn = 500
  topGenes_npn = Reduce(intersect, lapply(cepoResSpecies, function(x) {
    tmp = unlist(lapply(1:ncol(x$stats), function(y) {
      names(sort(x$stats[,y], decreasing = TRUE))[1:n_genes_npn]
    }))
    return(unique(tmp))
  }))
  length(topGenes_npn)
  
  n_genes = 10000
  topGenes = Reduce(intersect, lapply(cepoRes_major, function(x) {
    tmp = unlist(lapply(1:ncol(x$stats), function(y) {
      names(sort(x$stats[,y], decreasing = TRUE))[1:n_genes]
    }))
    return(unique(tmp))
  }))
  length(topGenes)
  
  o = intersect(topGenes, topGenes_npn)
  length(o)
  
  cepoMat_invitro = do.call(cbind, lapply(cepoRes_major, function(x) x$stats[o,]))
  x = cepoMat_invitro
  colnames(x) = gsub("Early.blastocyst", "Early blastocyst", colnames(x))
  #colnames(x) = gsub("Primitive.Endoderm", "Primitive Endoderm", colnames(x))
  x = apply(x, 2, rank)
  speciesMat = do.call(cbind, lapply(cepoResSpecies, function(x) {
    x$stats[o,]
  }))
  speciesMat = apply(speciesMat, 2, rank)
  
  combinedMat = cbind(x[o,], speciesMat[o,])
  colnames(combinedMat) = gsub("2) Cynomolgous.X2..|2) Marmoset in vivo.X2..", "npn.", colnames(combinedMat))
  colnames(combinedMat) = gsub("Marmoset.in.vivo", "Marmoset", colnames(combinedMat))
  
  corMat = cor(as.matrix(combinedMat))
  colnames(corMat) = rownames(corMat) = colnames(combinedMat)
  
  corMat2 = corMat[!grepl("npn", rownames(corMat)),grepl("npn", rownames(corMat))]
  corMat2 = reshape2::melt(corMat2)
  
  
  corMat2$Var1 = as.character(corMat2$Var1)
  corMat2$dataset = sapply(strsplit(corMat2$Var1, "[.]"), "[[", 1)
  #corMat2$celltype = sapply(strsplit(corMat2$Var1, "[.]"), "[[", 2)
  corMat2$celltype <- ifelse(
    grepl("__", corMat2$Var1),
    sub("^.*__", "", corMat2$Var1),
    sub("^Query\\.", "", corMat2$Var1)
  )
  corMat2$Var2 = gsub("npn.", "", corMat2$Var2)
  
  corMat2$species = sapply(strsplit(corMat2$Var2, "_"), "[[", 1)
  corMat2$celltype_species = sapply(strsplit(corMat2$Var2, "_"), "[[", 2)
  corMat2$celltype_species[corMat2$celltype_species == "Epi"] = "Epiblast"
  corMat2$celltype_species[corMat2$celltype_species == "Tb"] = "Trophectoderm"
  corMat2$celltype_species[corMat2$celltype_species == "Hyp"] = "Hypoblast"
  
  corMat2$celltype2 = sapply(strsplit(corMat2$celltype, "_"), "[[", 1)
  
  dftoplot = corMat2
  dftoplot$type = dftoplot$celltype_species == dftoplot$celltype2
  dftoplot = dftoplot[, c("species", "dataset", "celltype_species", "celltype", "value")]
  dftoplot = dftoplot[dftoplot$celltype_species == dftoplot$celltype,]
  
  
  stats12 = dftoplot %>%
    group_by(dataset, species, celltype) %>%
    summarise(species = mean(value))
  stats12 = stats12 %>%
    group_by(dataset, celltype) %>%
    summarise(corSpecies = mean(species))
  stats12  = stats12 %>%
    tidyr::pivot_wider(names_from = celltype, values_from = corSpecies) %>%
    as.data.frame()
  rownames(stats12) = stats12$dataset
  colnames(stats12) = c("dataset", "corSpecies-Epi", "corSpecies-Hypo", "corSpecies-Troph")
  rownames(stats12)=sub('GSE150578-LW60', 'GSE150578-Day9', rownames(stats12))
  stats12 = stats12[display_order_dataset,-1, drop = FALSE]
  stats12[is.na(stats12)]=0
  
  stats11= rowMeans(stats12)
  stats11 = data.frame(
    corSpecies = stats11
  )
  
  
  
  if (nrow(stats10) != nrow(stats4)) {
    stop("lineage2lineage has ", nrow(stats10), " datasets but ", nrow(stats4),
         " were expected - was it augmented with the query by prep_sce()?",
         call. = FALSE)
  }

  df = cbind(stats1, stats2, stats3, stats4, 
             stats5, stats6, stats7, stats8,
             stats9,stats10, stats11, stats12,stats13)
  df[is.na(df)] = 0
  df = df[, !grepl("dataset", colnames(df))]
  
  df_std_scaled <- as.data.frame(
    apply(df, 2, function(x) x / max(x))
  )
  df_std_scaled = df_std_scaled[, c(1:6,11:23)]
  df_std_scaled$overall = rowMeans(apply(df_std_scaled, 2, rank))
  df_std_scaled = df_std_scaled %>%
    arrange(desc(overall))
  df_std_scaled$overall <- df_std_scaled$overall / max(df_std_scaled$overall)
  
  
  df_std_scaled <- df_std_scaled %>%
    rownames_to_column("id") %>%
    arrange(desc(overall))
  
  column_info <- tribble(
    ~id,     ~group,         ~name,                      ~geom,        ~palette,    ~options,
    "id",    "",             "",                         "text",       NA,          list(hjust = 0, width = 6),
    "overall",   "Overall",      "Overall",           "funkyrect",        "palette1",  lst(),
    
    "highconfidence",    "% of confidently assigned cells to embryo reference states",       "Overall",         "funkyrect",  "palette2",  lst(),
    "highConfidence-Epi",  "% of confidently assigned cells to embryo reference states",       "Epiblast",          "funkyrect",  "palette2",  lst(),
    "highConfidence-Hypo",    "% of confidently assigned cells to embryo reference states",       "Hypoblast",        "funkyrect",  "palette2",  lst(),
    "highConfidence-Troph",  "% of confidently assigned cells to embryo reference states",       "Trophoblast",          "funkyrect",  "palette2",  lst(),
    
    "temporal_fidelity",  "Blastocyst-stage developmental correspondence",       "Temporal fidelity",    "funkyrect",  "palette3",  lst(),
    "coverage",   "Blastocyst-stage developmental correspondence",      "Lineage coverage",      "funkyrect",        "palette3",  list(),
    "lineage_synchrony",  "Blastocyst-stage developmental correspondence",       "Lineage synchrony",    "funkyrect",  "palette3",  lst(),
    
    
    #"cepo_major",  "Cell identity",       "Cell identity (major, all)",            "funkyrect",     "palette4",  lst(),
    #"cepoMajor-Epi",    "Cell identity",       "Cell identity (major, Epi)",                   "funkyrect",     "palette4",  lst(),
    #"cepoMajor-Hypo",    "Cell identity",       "Cell identity (major, Hypo)",             "funkyrect",     "palette4",  lst(),
    #"cepoMajor-Troph",  "Cell identity",       "Cell identity (major, Troph)",          "funkyrect",     "palette4",  lst(),
    
    "cepo_minor",  "Lineage and developmental stage fidelity",       "Overall",            "funkyrect",     "palette4",  lst(),
    "cepoMinor-Epi",  "Lineage and developmental stage fidelity",       "Epiblast",            "funkyrect",     "palette4",  lst(),
    "cepoMinor-Hypo",  "Lineage and developmental stage fidelity",       "Hypoblast",            "funkyrect",     "palette4",  lst(),
    "cepoMinor-Troph",  "Lineage and developmental stage fidelity",       "Trophoblast",            "funkyrect",     "palette4",  lst(),
    
    "lineage",  "Preservation of between-lineage structure",       "Overall",            "funkyrect",     "palette5",  lst(),
    "lineage-Epi",  "Preservation of between-lineage structure",       "Epiblast",            "funkyrect",     "palette5",  lst(),
    "lineage-Hypo",  "Preservation of between-lineage structure",       "Hypoblast",            "funkyrect",     "palette5",  lst(),
    "lineage-Troph",  "Preservation of between-lineage structure",       "Trophoblast",            "funkyrect",     "palette5",  lst(),
    
    "corSpecies",  "Similarity to non-humnan primate embryos",       "Overall",            "funkyrect",     "palette6",  lst(),
    "corSpecies-Epi",  "Similarity to non-humnan primate embryos",       "Epiblast",            "funkyrect",     "palette6",  lst(),
    "corSpecies-Hypo",  "Similarity to non-humnan primate embryos",       "Hypoblast",            "funkyrect",     "palette6",  lst(),
    "corSpecies-Troph",  "Similarity to non-humnan primate embryos",       "Trophoblast",            "funkyrect",     "palette6",  lst()
  )
  
  wrap_label <- function(label, width = 16) {
    if (is.na(label) || label == "") {
      return(label)
    }
    
    paste(
      strwrap(label, width = width),
      collapse = "\n"
    )
  }
  
  funky_rows <- column_info$geom == "funkyrect"
  score_columns <- column_info$id[funky_rows]
  
  # Adjust this value: 0.25–0.40 is a sensible range
  minimum_shape_size <- 0.50
  
  for (score_column in score_columns) {
    
    color_column <- paste0(score_column, "_color")
    size_column  <- paste0(score_column, "_rank_size")
    
    scores <- df_std_scaled[[score_column]]
    
    # Color remains scaled from 0 to 1
    df_std_scaled[[color_column]] <- scores
    
    ranks <- rank(
      scores,
      ties.method = "average",
      na.last = "keep"
    )
    
    # Size now ranges from 0.30 to 1 instead of 0 to 1
    df_std_scaled[[size_column]] <- scales::rescale(
      ranks,
      to = c(minimum_shape_size, 1)
    )
  }
  
  column_info$id_color <- NA_character_
  column_info$id_size  <- NA_character_
  column_info$scale    <- TRUE
  
  column_info$id_color[funky_rows] <- paste0(
    score_columns,
    "_color"
  )
  
  column_info$id_size[funky_rows] <- paste0(
    score_columns,
    "_rank_size"
  )
  
  # Prevent funkyheatmap from rescaling the size back to 0–1
  column_info$scale[funky_rows] <- FALSE
  
  
  n = 9
  
  my_pal = list(
    palette1 = (RColorBrewer::brewer.pal(n, "Greys")),
    palette3 = (RColorBrewer::brewer.pal(n, "Blues")),
    palette2 = (RColorBrewer::brewer.pal(n, "Purples")),
    palette4 = (RColorBrewer::brewer.pal(n, "YlOrBr")),
    palette5 = (RColorBrewer::brewer.pal(n, "Reds")),
    palette6 = (RColorBrewer::brewer.pal(n, "Greens"))
  )
  
  # Suppress the automatically generated legend for every palette
  disabled_palette_legends <- lapply(
    names(my_pal),
    function(palette_name) {
      list(
        palette = palette_name,
        enabled = FALSE
      )
    }
  )
  
  # Colors for the score legend: 0 = light, 1 = dark
  score_legend_colors <- colorRampPalette(
    c("white", "#2166AC")
  )(5)
  
  custom_legends <- c(
    disabled_palette_legends,
    list(
      # Rank legend
      list(
        title = "Rank",
        geom = "funkyrect",
        labels = c("Bottom", "", "", "Top"),
        size = seq(
          minimum_shape_size,
          1,
          length.out = 4
        ),
        color = rep("white", 4)
      ),
      
      # Scaled-score legend
      list(
        title = "Scaled metric score",
        geom = "bar",
        labels = c("0", "", "", "", "1"),
        size = 1,
        color = colorRampPalette(
          c("white", "black")
        )(5)
      )
    )
  )
  
  column_info$group <- vapply(
    column_info$group,
    wrap_label,
    character(1),
    width = 12
  )
  
  p = funky_heatmap(df_std_scaled, column_info = column_info, expand = list(xmax = 4), scale_column = F, palettes = my_pal, legends = custom_legends)
  return(p)
}

