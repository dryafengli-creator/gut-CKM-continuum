#!/usr/bin/env Rscript
# Per-cohort 16S processing (forward-read DADA2) for the L0 observational arm.
# Forward (R1) reads only -> uniform, batch-robust across cohorts with different
# amplicon regions; collapse ASVs to genus/family for cross-cohort direction voting.
suppressMessages({library(dada2); library(ShortRead)})

args <- commandArgs(trailingOnly = TRUE)
ACC  <- args[1]
NT <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8")); if (is.na(NT) || NT < 1L) NT <- 8L
MT <- if (identical(Sys.getenv("L0_SINGLE"), "1")) FALSE else NT
base <- path.expand("~/gutmb")
metaf  <- file.path(base, "01_data/cohort_meta/l0_metadata", paste0(ACC, "_metadata.tsv"))
fqdir  <- file.path(base, "01_data/cohorts_16s", ACC)
outdir <- file.path(base, "03_results/l0_dada2", ACC)
filtdir <- file.path(outdir, "filt")
dir.create(filtdir, recursive = TRUE, showWarnings = FALSE)

meta <- read.delim(metaf, stringsAsFactors = FALSE)
# locate forward fastq per run (paired -> _1; single -> _1 or bare)
cand <- function(run) {
  for (p in c(paste0(run, "_1.fastq.gz"), paste0(run, ".fastq.gz"))) {
    f <- file.path(fqdir, run, p); if (file.exists(f)) return(f)
  }
  NA_character_
}
meta$fwd <- vapply(meta$run, cand, character(1))
keep <- !is.na(meta$fwd) & file.exists(meta$fwd) & file.info(meta$fwd)$size > 1000
# defense in depth: drop any forward file that fails gzip integrity (truncated download)
gz_ok <- function(f) {
  if (is.na(f) || !file.exists(f)) return(FALSE)
  isTRUE(suppressWarnings(system2("gzip", c("-t", shQuote(f)), stdout = FALSE, stderr = FALSE)) == 0L)
}
keep <- keep & vapply(meta$fwd, function(f) if (is.na(f)) FALSE else gz_ok(f), logical(1))
cat(ACC, "runs in meta:", nrow(meta), " usable fastq:", sum(keep), "\n")
meta <- meta[keep, ]
stopifnot(nrow(meta) > 4)

fwd <- meta$fwd; names(fwd) <- meta$run

# adaptive truncLen from read-length distribution
sample_len <- function(f, n = 3000) {
  fq <- tryCatch(ShortRead::readFastq(f), error = function(e) NULL)
  if (is.null(fq) || length(fq) == 0) return(NA_integer_)
  as.integer(quantile(width(fq), 0.5))
}
ls <- na.omit(vapply(head(fwd, 6), sample_len, integer(1)))
medlen <- if (length(ls)) as.integer(median(ls)) else 200L
truncLen <- max(120L, min(medlen - 20L, 200L))
cat(ACC, "median read len:", medlen, " truncLen:", truncLen, "\n")

filt <- file.path(filtdir, paste0(names(fwd), "_filt.fastq.gz")); names(filt) <- names(fwd)
out <- filterAndTrim(fwd, filt, truncLen = truncLen, trimLeft = 19,
                     maxEE = 2, truncQ = 2, maxN = 0, rm.phix = TRUE, multithread = MT)
filt <- filt[file.exists(filt)]
cat(ACC, "samples passing filter:", length(filt), "\n")
stopifnot(length(filt) > 4)

# Some SRA deposits carry constant (placeholder) quality scores, on which
# learnErrors cannot fit the error~quality relationship. In that case borrow an
# error model learned from a comparable cohort given by L0_ERR_FROM.
learn_ok <- function(e) !is.null(e) && !is.null(getErrors(e, enforce = FALSE))
err <- tryCatch(learnErrors(filt, multithread = MT, verbose = 0),
                error = function(e) NULL)
donor <- Sys.getenv("L0_ERR_FROM", "")
if ((!learn_ok(err)) && nzchar(donor)) {
  dfilt <- list.files(file.path(base, "03_results/l0_dada2", donor, "filt"),
                      pattern = "_filt\\.fastq\\.gz$", full.names = TRUE)
  stopifnot(length(dfilt) > 4)
  cat(ACC, "learnErrors failed (constant-quality reads); borrowing error model from", donor, "\n")
  err <- learnErrors(dfilt, multithread = MT, verbose = 0)
}
stopifnot(learn_ok(err))
dd  <- dada(filt, err = err, multithread = MT, verbose = 0)
seqtab <- makeSequenceTable(dd)
seqtab <- removeBimeraDenovo(seqtab, method = "consensus", multithread = MT, verbose = TRUE)
rownames(seqtab) <- sub("_filt\\.fastq\\.gz$", "", basename(rownames(seqtab)))
saveRDS(seqtab, file.path(outdir, "seqtab_nochim.rds"))

silva <- file.path(base, "01_data/ref/silva_nr99_v138.1_train_set.fa.gz")
tax <- assignTaxonomy(seqtab, silva, multithread = MT, minBoot = 50)
saveRDS(tax, file.path(outdir, "taxonomy.rds"))

collapse <- function(rank) {
  g <- tax[, rank]; g <- ifelse(is.na(g), paste0("Unassigned_", rank), g)
  m <- t(rowsum(t(seqtab), group = g))           # samples x taxon
  data.frame(sample = rownames(m), m, check.names = FALSE)
}
write.table(collapse("Genus"),  file.path(outdir, paste0(ACC, "_genus.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(collapse("Family"), file.path(outdir, paste0(ACC, "_family.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("DONE", ACC, "samples:", nrow(seqtab), "ASVs:", ncol(seqtab), "\n")
