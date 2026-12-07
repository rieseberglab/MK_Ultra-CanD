#!/usr/bin/env Rscript
# Pairwise ancestry-adjusted kinship using KING, PC-AiR, and PC-Relate.
#
# Usage:
#   Rscript calculate_kinship.R input.vcf.gz results
#   Rscript calculate_kinship.R input.seqarray.gds results 2 4
#
# Optional positional arguments: PCs (2), threads (1), kinship cutoff
# (2^(-7/2)), and variant block size (60000).
# Use a separate output directory for each input dataset. Existing GDS,
# LD-pruned variant lists, and KING matrices in that directory are reused.
#
# Required Bioconductor packages:
#   SeqArray, GENESIS, Biobase, SeqVarTools, SNPRelate, BiocParallel
# Install once in R with:
#   install.packages("BiocManager")
#   BiocManager::install(c("SeqArray", "GENESIS", "Biobase", "SeqVarTools",
#                          "SNPRelate", "BiocParallel"))
#
# Outputs include the full kinship matrix, pairwise and self-kinship tables,
# iteration-specific PCs and sample subsets, retained variant IDs, run summary,
# log, and R session information. All chromosomes are included.

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  usage <- paste(
    "Usage:",
    "Rscript calculate_kinship.R input.vcf.gz output_dir [num_pcs] [threads] [kinship_threshold] [variant_block]",
    "Rscript calculate_kinship.R input.seqarray.gds output_dir [num_pcs] [threads] [kinship_threshold] [variant_block]",
    sep = "\n  "
  )
  
  if (length(args) == 1 && args[1] %in% c("-h", "--help")) {
    cat(usage, "\n")
    return(invisible(NULL))
  }
  
  if (length(args) < 2 || length(args) > 6) {
    stop(usage, call. = FALSE)
  }
  
  suppressPackageStartupMessages({
    library(SeqArray)
    library(GENESIS)
    library(Biobase)
    library(SeqVarTools)
    library(SNPRelate)
    library(BiocParallel)
  })
  
  input_file <- args[1]
  outdir <- args[2]
  num_pcs <- if (length(args) >= 3) as.integer(args[3]) else 2
  threads <- if (length(args) >= 4) as.integer(args[4]) else 1
  kin.thresh <- if (length(args) >= 5) as.numeric(args[5]) else 2^(-7 / 2)
  variant_block <- if (length(args) >= 6) as.integer(args[6]) else 60000
  div.thresh <- -kin.thresh
  
  if (!file.exists(input_file)) {
    stop("Input file does not exist: ", input_file, call. = FALSE)
  }
  if (is.na(num_pcs) || num_pcs < 1) {
    stop("num_pcs must be a positive integer", call. = FALSE)
  }
  if (is.na(threads) || threads < 1) {
    stop("threads must be a positive integer", call. = FALSE)
  }
  if (!is.finite(kin.thresh) || kin.thresh <= 0) {
    stop("kinship_threshold must be a positive number", call. = FALSE)
  }
  if (is.na(variant_block) || variant_block < 1) {
    stop("variant_block must be a positive integer", call. = FALSE)
  }
  
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  sample_name <- basename(input_file)
  sample_name <- sub("\\.vcf\\.gz$", "", sample_name, ignore.case = TRUE)
  sample_name <- sub("\\.vcf\\.bgz$", "", sample_name, ignore.case = TRUE)
  sample_name <- sub("\\.vcf$", "", sample_name, ignore.case = TRUE)
  sample_name <- sub("\\.seqarray\\.gds$", "", sample_name, ignore.case = TRUE)
  sample_name <- sub("\\.gds$", "", sample_name, ignore.case = TRUE)
  
  input_lower <- tolower(input_file)
  input_is_gds <- grepl("\\.gds$", input_lower)
  input_is_vcf <- grepl("\\.vcf$|\\.vcf\\.gz$|\\.vcf\\.bgz$", input_lower)
  
  if (!input_is_gds && !input_is_vcf) {
    stop(
      "Input must end in .vcf, .vcf.gz, .vcf.bgz, or .gds: ",
      input_file,
      call. = FALSE
    )
  }
  
  gdsfile <- if (input_is_gds) input_file else file.path(outdir, paste0(sample_name, ".seqarray.gds"))
  logfile <- file.path(outdir, "kinship_run.log")
  
  log_connection <- file(logfile, open = "wt")
  sink(log_connection, split = TRUE)
  sink(log_connection, type = "message")
  on.exit({
    sink(type = "message")
    sink()
    close(log_connection)
  }, add = TRUE)
  
  message("Input file: ", input_file)
  message("Input type: ", ifelse(input_is_gds, "SeqArray GDS", "VCF"))
  message("Output directory: ", outdir)
  message("GDS file used for analysis: ", gdsfile)
  message("PCs used for PC-Relate: ", num_pcs)
  message("Threads: ", threads)
  message("PC-AiR kinship threshold: ", kin.thresh)
  message("PC-AiR divergence threshold: ", div.thresh)
  message("PC-Relate variant block size: ", variant_block)
  
  bp_param <- if (threads > 1) MulticoreParam(workers = threads) else SerialParam()
  
  if (input_is_gds) {
    message("Opening existing SeqArray GDS file directly...")
  } else if (!file.exists(gdsfile)) {
    message("Converting VCF to SeqArray GDS...")
    seqVCF2GDS(input_file, gdsfile, verbose = TRUE)
  } else {
    message("Using existing GDS file: ", gdsfile)
  }
  
  gds <- seqOpen(gdsfile)
  on.exit({
    seqClose(gds)
  }, add = TRUE)
  
  sample.id <- seqGetData(gds, "sample.id")
  sample.annotation <- data.frame(
    sample.id = sample.id,
    row.names = sample.id,
    stringsAsFactors = FALSE
  )
  sample.metadata <- data.frame(
    labelDescription = "unique sample identifier",
    row.names = "sample.id",
    stringsAsFactors = FALSE
  )
  sample.data <- AnnotatedDataFrame(sample.annotation, sample.metadata)
  seqData <- SeqVarData(gds, sampleData = sample.data)
  
  message("Number of samples: ", length(sample.id))
  message("Number of variants before pruning: ", length(seqGetData(gds, "variant.id")))
  
  # Cannabis chromosomes are not human autosomes, so autosome.only must be FALSE.
  pruned_file <- file.path(outdir, "LD_pruned_variant_ids.csv")
  if (file.exists(pruned_file)) {
    message("Using existing LD-pruned variant list: ", pruned_file)
    pruned <- read.csv(pruned_file, stringsAsFactors = FALSE)$variant.id
  } else {
    message("LD pruning variants for KING, PC-AiR, and PC-Relate...")
    snpset <- snpgdsLDpruning(
      gds,
      method = "corr",
      slide.max.bp = 10e6,
      ld.threshold = sqrt(0.1),
      autosome.only = FALSE,
      num.thread = threads,
      verbose = TRUE
    )
    pruned <- unlist(snpset, use.names = FALSE)
    write.csv(
      data.frame(variant.id = pruned),
      file = pruned_file,
      row.names = FALSE
    )
  }
  message("Number of LD-pruned variants: ", length(pruned))
  
  if (length(pruned) == 0) {
    stop("No variants remained after LD pruning. Check chromosome names and VCF quality.", call. = FALSE)
  }
  
  king_file <- file.path(outdir, "SNPRelate_KING_kinship_matrix.csv")
  if (file.exists(king_file)) {
    message("Using existing KING kinship matrix: ", king_file)
    kingMat <- as.matrix(read.csv(king_file, row.names = 1, check.names = FALSE))
    storage.mode(kingMat) <- "numeric"
    if (!setequal(rownames(kingMat), sample.id) || !setequal(colnames(kingMat), sample.id)) {
      stop("Existing KING matrix sample IDs do not match the GDS sample IDs.", call. = FALSE)
    }
    kingMat <- kingMat[sample.id, sample.id]
  } else {
    message("Calculating initial KING kinship with SNPRelate...")
    king <- snpgdsIBDKING(
      gds,
      snp.id = pruned,
      autosome.only = FALSE,
      num.thread = threads,
      verbose = TRUE
    )
    kingMat <- king$kinship
    dimnames(kingMat) <- list(king$sample.id, king$sample.id)
    write.csv(kingMat, file = king_file)
  }
  
  write_pcair_outputs <- function(pca, prefix) {
    pcs <- as.data.frame(pca$vectors)
    names(pcs) <- paste0("PC", seq_len(ncol(pcs)))
    pcs$sample.id <- row.names(pca$vectors)
    
    varprop <- data.frame(
      PC = paste0("PC", seq_along(pca$varprop)),
      variance_proportion = pca$varprop
    )
    
    write.csv(pcs, file = file.path(outdir, paste0(prefix, "_PCs.csv")), row.names = FALSE)
    write.csv(varprop, file = file.path(outdir, paste0(prefix, "_varprop.csv")), row.names = FALSE)
    write.csv(data.frame(sample.id = pca$rels), file = file.path(outdir, paste0(prefix, "_related_samples.csv")), row.names = FALSE)
    write.csv(data.frame(sample.id = pca$unrels), file = file.path(outdir, paste0(prefix, "_unrelated_samples.csv")), row.names = FALSE)
  }
  
  run_pcrelate <- function(seqData, pca, prefix) {
    available_pcs <- min(num_pcs, ncol(pca$vectors))
    message("Running PC-Relate for ", prefix, " using ", available_pcs, " PC(s)...")
    
    if (length(pca$unrels) < 2) {
      stop(
        "PC-AiR returned fewer than two unrelated samples. Try a higher kinship threshold or inspect the KING matrix.",
        call. = FALSE
      )
    }
    
    seqSetFilter(seqData, variant.id = pruned, verbose = FALSE)
    on.exit(seqResetFilter(seqData, verbose = FALSE), add = TRUE)
    
    iterator <- SeqVarBlockIterator(seqData, variantBlock = variant_block, verbose = FALSE)
    pcrel <- pcrelate(
      iterator,
      pcs = pca$vectors[, seq_len(available_pcs), drop = FALSE],
      training.set = pca$unrels,
      BPPARAM = bp_param
    )
    
    write.csv(pcrel$kinBtwn, file = file.path(outdir, paste0(prefix, "_PCrelate_pairwise_kinship.csv")), row.names = FALSE)
    write.csv(pcrel$kinSelf, file = file.path(outdir, paste0(prefix, "_PCrelate_self_kinship.csv")), row.names = FALSE)
    
    pcrelMat <- pcrelateToMatrix(pcrel, scaleKin = 1)
    pcrelMat.matrix <- as.matrix(pcrelMat)
    write.csv(pcrelMat.matrix, file = file.path(outdir, paste0(prefix, "_PCrelate_kinship_matrix.csv")), row.names = TRUE)
    
    related_only <- pcrelateToMatrix(pcrel, thresh = kin.thresh, scaleKin = 1)
    related_only <- as.matrix(related_only)
    write.csv(
      related_only,
      file = file.path(outdir, paste0(prefix, "_PCrelate_related_only_matrix.csv")),
      row.names = TRUE
    )
    
    pcrel
  }
  
  message("Running PC-AiR iteration 1...")
  pca1 <- pcair(
    seqData,
    kinobj = kingMat,
    kin.thresh = kin.thresh,
    divobj = kingMat,
    div.thresh = div.thresh,
    snp.include = pruned,
    num.cores = threads,
    verbose = TRUE,
    autosome.only = FALSE
  )
  write_pcair_outputs(pca1, "PCA_1")
  
  pcrel1 <- run_pcrelate(seqData, pca1, "iteration_1")
  pcrelMat1 <- pcrelateToMatrix(pcrel1, scaleKin = 1)
  
  message("Running PC-AiR iteration 2...")
  pca2 <- pcair(
    seqData,
    kinobj = pcrelMat1,
    kin.thresh = kin.thresh,
    divobj = kingMat,
    div.thresh = div.thresh,
    snp.include = pruned,
    num.cores = threads,
    verbose = TRUE,
    autosome.only = FALSE
  )
  write_pcair_outputs(pca2, "PCA_2")
  
  pcrel2 <- run_pcrelate(seqData, pca2, "final")
  
  final_matrix <- as.matrix(pcrelateToMatrix(pcrel2, scaleKin = 1))
  write.csv(final_matrix, file = file.path(outdir, "PCrelate_kinship_matrix.csv"), row.names = TRUE)
  write.csv(pcrel2$kinBtwn, file = file.path(outdir, "PCrelate_kinship_pairs.csv"), row.names = FALSE)
  write.csv(pcrel2$kinSelf, file = file.path(outdir, "PCrelate_self_kinship.csv"), row.names = FALSE)
  
  summary_table <- data.frame(
    item = c(
      "input_file",
      "input_type",
      "gds_file",
      "samples",
      "LD_pruned_variants",
      "kinship_threshold",
      "divergence_threshold",
      "PCs_used_for_PCRelate",
      "variant_block",
      "final_matrix"
    ),
    value = c(
      input_file,
      ifelse(input_is_gds, "SeqArray GDS", "VCF"),
      gdsfile,
      length(sample.id),
      length(pruned),
      kin.thresh,
      div.thresh,
      min(num_pcs, ncol(pca2$vectors)),
      variant_block,
      file.path(outdir, "PCrelate_kinship_matrix.csv")
    )
  )
  write.csv(summary_table, file = file.path(outdir, "kinship_run_summary.csv"), row.names = FALSE)
  
  writeLines(capture.output(sessionInfo()), con = file.path(outdir, "R_sessionInfo.txt"))
  
  message("Done.")
  message("Final full kinship matrix: ", file.path(outdir, "PCrelate_kinship_matrix.csv"))
  message("Pairwise kinship table: ", file.path(outdir, "PCrelate_kinship_pairs.csv"))
  message("Run log: ", logfile)
}

main()
