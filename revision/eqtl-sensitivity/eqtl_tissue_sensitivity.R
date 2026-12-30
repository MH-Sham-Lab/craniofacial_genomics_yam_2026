# ---- eQTL tissue sensitivity analysis (Reviewer 1, point 7) ----
#
# 1. Read the SNP-gene pairs from the annotation file (eQTL gene located in the same TAD as the SNP).
# 2. Look up the significant eQTLs of the 137 SNPs in GTEx v8 and v10, and see which version matches the file.
# 3. Keep the pairs that are eQTLs in at least one relevant tissue, and count the genes that remain.
#
# No TAD file is needed. The script needs internet access (gtexportal.org).

library(data.table)
library(jsonlite)
library(readxl)
options(width = 200)

# ---- Parameters ----
#
# Edit ANNOT_FILE to the path of the annotation file. Everything else can stay.

ANNOT_FILE <- "data/annotation_V8_20250912.xlsx"
OUT_DIR    <- "revision"
dir.create(OUT_DIR, showWarnings = FALSE)

RELEVANT_TISSUES <- c("Cells_Cultured_fibroblasts",
                      "Skin_Not_Sun_Exposed_Suprapubic",
                      "Skin_Sun_Exposed_Lower_leg",
                      "Nerve_Tibial",
                      "Muscle_Skeletal")

# SNP-gene pairs shown in Fig. 5
KEY_PAIRS <- data.table(SNP  = c("rs1662336", "rs749754", "rs2546027", "rs3820594"),
                        gene = c("MYL12B",    "ADAMTS18", "SCN1B",     "RIT1"))

GTEX_VERSION <- "auto"      # "auto" = the version that matches the file best; or "gtex_v8" / "gtex_v10"
API <- "https://gtexportal.org/api/v2"

# ---- 1. SNP-gene pairs from the annotation file ----

read_sheet <- function(s) as.data.table(suppressMessages(
    read_excel(ANNOT_FILE, sheet = s, col_types = "text", .name_repair = "unique")))
split_genes <- function(x) {
    x <- trimws(unlist(strsplit(ifelse(is.na(x), "", x), "[,;]")))
    unique(x[!x %in% c("", "-")])
}
row_values <- function(d, i) { v <- trimws(unlist(d[i], use.names = FALSE)); unique(v[!is.na(v) & v != ""]) }

near <- read_sheet("Nearest Gene")
tad  <- read_sheet("TAD H1ESC")
cand <- read_sheet("candidate-gene")

# fix a gene-name typo in the annotation file ("VCANAS1" should be "VCAN-AS1")
fix_typo <- function(d) as.data.table(lapply(d, function(x) gsub("\\bVCANAS1\\b", "VCAN-AS1", x)))
near <- fix_typo(near)
tad  <- fix_typo(tad)
cand <- fix_typo(cand)

candidates <- unique(na.omit(trimws(cand[["To Column (Unique)"]])))
nearest    <- unique(unlist(lapply(near[["Nearest Protein Coding Gene"]], split_genes)))

# every eQTL gene listed for a SNP, and whether it lies in the SNP's TAD
tad_genes <- tad[, 7:ncol(tad)]
pairs <- rbindlist(lapply(seq_len(nrow(tad)), function(i) {
    g <- split_genes(tad[["eQTL"]][i])
    if (!length(g)) return(NULL)
    data.table(SNP = tad[["Candidate SNP"]][i], gene = g, in_tad = g %in% row_values(tad_genes, i))
}))
pairs[, distal_target := in_tad & gene %in% candidates]
snps <- unique(tad[["Candidate SNP"]])

cat("SNPs:", length(snps), "\n")
cat("Candidate genes:", length(candidates), "\n")
cat("SNP-eQTL gene pairs:", nrow(pairs), "\n")
cat("Distal target pairs (eQTL + same TAD + candidate):", sum(pairs$distal_target),
    "| genes:", uniqueN(pairs[distal_target == TRUE, gene]), "\n")
cat("eQTL + same TAD but not among the candidates:",
    paste(unique(pairs[in_tad & !distal_target, gene]), collapse = ", "), "\n")

# ---- 2. Significant eQTLs from GTEx (by rsID) ----
#
# The API returns only the significant eQTLs, i.e. GTEx's own list. Results are saved in OUT_DIR, so a re-run does not download them again.

get_api <- function(endpoint, ...) {
    q   <- list(..., itemsPerPage = 10000)
    url <- paste0(API, "/", endpoint, "?", paste(names(q), unlist(q), sep = "=", collapse = "&"))
    for (try in 1:4) {
        r <- tryCatch(fromJSON(url), error = function(e) e)
        if (!inherits(r, "error")) return(if (length(r$data)) as.data.table(r$data) else NULL)
        Sys.sleep(2 * try)
    }
    stop("GTEx request failed: ", url, "\n", conditionMessage(r))
}
cached <- function(name, expr) {
    f <- file.path(OUT_DIR, name)
    if (!file.exists(f)) saveRDS(expr, f)
    readRDS(f)
}

# rsID -> GTEx variant ID (hg38)
variants <- cached("gtex_variants.rds", rbindlist(lapply(snps, function(s) {
    v <- get_api("dataset/variant", snpId = s, datasetId = "gtex_v8")
    if (is.null(v)) NULL else unique(data.table(SNP = s, variantId = v$variantId))
})))
cat("SNPs found in GTEx:", uniqueN(variants$SNP), "of", length(snps), "\n")
cat("Not found:", paste(setdiff(snps, variants$SNP), collapse = ", "), "\n")

get_eqtls <- function(version) cached(paste0("eqtls_", version, ".rds"),
    rbindlist(lapply(seq_len(nrow(variants)), function(i) {
        e <- get_api("association/singleTissueEqtl", variantId = variants$variantId[i], datasetId = version)
        if (is.null(e)) return(NULL)
        data.table(SNP = variants$SNP[i], gene = e$geneSymbol, gene_id = sub("\\..*$", "", e$gencodeId),
                   tissue = e$tissueSiteDetailId, p = e$pValue, nes = e$nes)
    })))
eqtls <- list(gtex_v8 = get_eqtls("gtex_v8"), gtex_v10 = get_eqtls("gtex_v10"))
print(sapply(eqtls, nrow))

# ---- Which GTEx version matches the annotation file? ----
#
# - recovered = share of the SNP-gene pairs in the file that are also in this GTEx version.
# - not_in_file = pairs in this GTEx version that the file does not list.
#
# The version used originally should have recovered close to 100% and few not_in_file. Small differences can come from renamed genes.

# a pair matches by gene symbol or by Ensembl ID
tissues_of <- function(e) {
    e <- unique(rbind(e[, .(SNP, key = toupper(gene), tissue)], e[, .(SNP, key = toupper(gene_id), tissue)]))
    e[, .(tissues = list(sort(unique(tissue)))), by = .(SNP, key)]
}
compare <- rbindlist(lapply(names(eqtls), function(v) {
    e <- eqtls[[v]]
    if (!nrow(e)) return(data.table(version = v, pairs_in_file = nrow(pairs), recovered = 0,
                                    recovered_pct = 0, not_in_file = NA_integer_))
    found  <- paste(pairs$SNP, toupper(pairs$gene)) %in% tissues_of(e)[, paste(SNP, key)]
    listed <- paste(pairs$SNP, toupper(pairs$gene))
    u      <- unique(e[, .(SNP, gene, gene_id)])
    extra  <- !(paste(u$SNP, toupper(u$gene)) %in% listed | paste(u$SNP, toupper(u$gene_id)) %in% listed)
    data.table(version = v, pairs_in_file = nrow(pairs), recovered = sum(found),
               recovered_pct = round(100 * mean(found), 1), not_in_file = sum(extra))
}))
if (all(compare$recovered == 0)) stop("no pair was found in GTEx; check the downloads above")
version <- GTEX_VERSION
if (version == "auto") version <- compare[order(-recovered, not_in_file), version][1]
cat("Using:", version, "\n")
print(compare)
fwrite(compare, file.path(OUT_DIR, "gtex_version_check.txt"), sep = "\t")

# ---- 3. Sensitivity analysis ----
#
# A distal target gene is retained if at least one of its SNPs is an eQTL for it in at least one relevant tissue.

e <- eqtls[[version]]
missing_tissue <- setdiff(RELEVANT_TISSUES, e$tissue)
if (length(missing_tissue)) cat("No eQTL of these SNPs in:", paste(missing_tissue, collapse = ", "), "(check spelling)\n")

lookup <- tissues_of(e)
pairs[, tissues := lookup$tissues[match(paste(SNP, toupper(gene)), paste(lookup$SNP, lookup$key))]]
pairs[, n_tissues := lengths(tissues)]
pairs[, relevant  := sapply(tissues, function(x) paste(intersect(x, RELEVANT_TISSUES), collapse = ", "))]
pairs[, retained  := relevant != ""]
pairs[, all_tissues := sapply(tissues, paste, collapse = ", ")]

distal <- pairs[distal_target == TRUE]
genes  <- distal[, .(SNPs = paste(unique(SNP), collapse = ", "),
                     found_in_gtex = any(n_tissues > 0),
                     retained      = any(retained),
                     relevant_tissues = paste(sort(unique(unlist(strsplit(relevant, ", ")))), collapse = ", ")),
                 by = gene]
genes[, also_nearest_gene := gene %in% nearest]

n_lost <- genes[retained == FALSE & also_nearest_gene == FALSE, .N]   # genes that leave the candidate list
summary_table <- data.table(
    measure  = c("Distal SNP-gene pairs", "Distal target genes", "All candidate genes (proximal + distal)"),
    all_tissues      = c(nrow(distal), nrow(genes), length(candidates)),
    relevant_tissues = c(sum(distal$retained), sum(genes$retained), length(candidates) - n_lost))
summary_table[, retained_pct := round(100 * relevant_tissues / all_tissues, 1)]
print(summary_table)
cat("Distal genes not found in", version, "in any tissue (counted as not retained):",
    paste(genes[found_in_gtex == FALSE, gene], collapse = ", "), "\n")

# ---- The four SNP-gene pairs in Fig. 5 ----

key <- merge(KEY_PAIRS, pairs[, .(SNP, gene, n_tissues, retained, relevant, all_tissues)],
             by = c("SNP", "gene"), all.x = TRUE, sort = FALSE)
print(key)

# ---- 4. Save the tables ----

fwrite(summary_table, file.path(OUT_DIR, "eqtl_sensitivity_summary.txt"), sep = "\t")
fwrite(genes[order(-retained, gene)], file.path(OUT_DIR, "eqtl_sensitivity_genes.txt"), sep = "\t")
fwrite(distal[, .(SNP, gene, n_tissues, retained, relevant, all_tissues)],
       file.path(OUT_DIR, "eqtl_sensitivity_pairs.txt"), sep = "\t")
fwrite(key, file.path(OUT_DIR, "eqtl_sensitivity_fig5.txt"), sep = "\t")

