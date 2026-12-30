###############################################################################################################

# motifbreakR on all 137 prioritized SNPs, with number of tests, FDR and supplementary table (Reviewer 1, point 5)

# Same motifbreakR settings as 20250917_motifbreakr.R, but the SNPs are the 137 in Table 1 of the manuscript.
# Set the working directory to the folder that contains "outputs", then run the whole script.

###############################################################################################################

library(motifbreakR)
library(MotifDb)
library(TFMPvalue)    # installed together with motifbreakR
library(parallel)
library(BiocParallel)
library(SNPlocs.Hsapiens.dbSNP155.GRCh37)
library(BSgenome.Hsapiens.UCSC.hg19)

OLD_RESULT  <- "outputs/motifbreakr-result.rdata"   # earlier saved result, only used for the comparison in section 3
OUT_DIR     <- "revision"   # created if it does not exist
N_WORKERS   <- 4
GRANULARITY <- 1e-4   # precision of the p-value calculation; smaller is slower
FDR_CUTOFF  <- 0.05

dir.create(OUT_DIR, showWarnings = FALSE)


# 1. SNPs and motifs ------------------------------------------------------------------------------------------
# the 137 prioritized SNPs in Table 1

rsid <- c(
    "rs10045126", "rs1006507", "rs10222952", "rs10271385", "rs1052067", "rs10905230", "rs11078697",
    "rs11079028", "rs11085226", "rs11218912", "rs11265601", "rs1136224", "rs11585941", "rs11587213",
    "rs11656323", "rs1165838", "rs116903547", "rs117129463", "rs117774656", "rs11834113", "rs12125079",
    "rs12130219", "rs12386058", "rs12694578", "rs12705437", "rs12770829", "rs13289800", "rs13306513",
    "rs13342232", "rs13419200", "rs141671108", "rs1473711", "rs1662336", "rs16832733", "rs16837386",
    "rs16870282", "rs16958920", "rs17059534", "rs17385169", "rs17409275", "rs17718432", "rs17852402",
    "rs17882626", "rs1870761", "rs1879533", "rs2072208", "rs2073900", "rs2074217", "rs2119788",
    "rs222843", "rs2248273", "rs2249956", "rs2269762", "rs2276812", "rs2288468", "rs2290672",
    "rs2481084", "rs2503997", "rs2528650", "rs2528651", "rs2531716", "rs2546027", "rs2777319",
    "rs281440", "rs28384673", "rs28625968", "rs2908004", "rs2920", "rs2999551", "rs3213654",
    "rs34286592", "rs34654539", "rs35338539", "rs35776863", "rs367395", "rs3738593", "rs3746243",
    "rs3748645", "rs3801936", "rs3811414", "rs3820594", "rs3823183", "rs3830026", "rs384148",
    "rs41286118", "rs4234634", "rs4729676", "rs56323538", "rs5851", "rs62490272", "rs646179",
    "rs6503227", "rs6597996", "rs6608", "rs6752442", "rs6761234", "rs67708190", "rs6877568",
    "rs6942609", "rs6943752", "rs7067698", "rs7091365", "rs7229123", "rs7248468", "rs7257305",
    "rs7342066", "rs73708843", "rs74199090", "rs744193", "rs74426436", "rs74647883", "rs749754",
    "rs75095909", "rs7624", "rs7661281", "rs77280503", "rs77349614", "rs77588186", "rs78396600",
    "rs7907897", "rs7930974", "rs79403246", "rs79530430", "rs80169011", "rs80310989", "rs8069501",
    "rs8480", "rs858520", "rs882803", "rs892596", "rs9050", "rs912784", "rs9369458",
    "rs9399964", "rs9896200", "rs9901673", "rs9986385")
stopifnot(length(unique(rsid)) == 137)

# a SNP with several alternative alleles in dbSNP is tested once per allele
snps.mb <- snps.from.rsid(rsid = rsid,
                          dbSNP = SNPlocs.Hsapiens.dbSNP155.GRCh37,
                          search.genome = BSgenome.Hsapiens.UCSC.hg19)
motifs  <- subset(MotifDb,
                  dataSource %in% c("HOCOMOCOv11-core-A", "HOCOMOCOv11-core-B", "HOCOMOCOv11-core-C"))

n_tests <- length(snps.mb) * length(motifs)
cat("SNPs not found in dbSNP:", setdiff(rsid, snps.mb$SNP_id), "\n")


# 2. Run motifbreakR ------------------------------------------------------------------------------------------
# same settings as the original run

mb <- motifbreakR(snpList = snps.mb, filterp = TRUE,
                  pwmList = motifs,
                  threshold = 1e-4,
                  method = "ic",
                  bkg = c(A=0.25, C=0.25, G=0.25, T=0.25),
                  BPPARAM = MulticoreParam(N_WORKERS))
save(mb, file = file.path(OUT_DIR, "motifbreakr-result-137.rdata"))

score_motifs <- attributes(mb)$scoremotifs                                    # motif matrices used for scoring
motif_index  <- match(mb$providerName, mcols(attributes(mb)$motifs)$providerName)
stopifnot(!is.null(score_motifs), !anyNA(motif_index))


# 3. Compare with the earlier saved result --------------------------------------------------------------------
# if the hits are the same, the earlier result already covered all 137 SNPs

if (file.exists(OLD_RESULT)) {
    saved <- new.env()
    load(OLD_RESULT, envir = saved)
    hit_id <- function(x) paste(x$SNP_id, x$ALT, x$providerName)
    new_hits <- hit_id(mb)
    old_hits <- hit_id(saved$results)
    comparison <- c(old = length(old_hits), new = length(new_hits), shared = length(intersect(old_hits, new_hits)),
                    only_old = length(setdiff(old_hits, new_hits)), only_new = length(setdiff(new_hits, old_hits)))
} else {
    comparison <- c(old = NA)
}


# 4. P-values -------------------------------------------------------------------------------------------------
# p-value of the motif match for each allele
# same calculation as calculatePvalue() in motifbreakR, with a uniform background as in the original run

background <- c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)

match_pvalue <- function(i) {
    pwm <- floor(score_motifs[[motif_index[i]]] / GRANULARITY) * GRANULARITY
    c(ref = TFMsc2pv(pwm, mb$scoreRef[i], bg = background, type = "PWM"),
      alt = TFMsc2pv(pwm, mb$scoreAlt[i], bg = background, type = "PWM"))
}
pvalues <- do.call(rbind, mclapply(seq_along(mb), match_pvalue, mc.cores = N_WORKERS))
stopifnot(is.numeric(pvalues), nrow(pvalues) == length(mb), !anyNA(pvalues))

# rounding gives p = 0 for a perfect match; the smallest possible p-value for a motif of width w is (1/4)^w
motif_width <- sapply(score_motifs, ncol)[motif_index]
pvalues     <- pmax(pvalues, 0.25^motif_width)

# use the allele that matches the motif better
p_match <- pmin(pvalues[, "ref"], pvalues[, "alt"])

# motifbreakR keeps the best match over all motif positions overlapping the SNP, both strands and both alleles,
# so the p-value is corrected for those choices (Bonferroni)
p_corrected <- pmin(1, p_match * motif_width * 2 * 2)


# 5. FDR ------------------------------------------------------------------------------------------------------
# Benjamini-Hochberg over ALL tests, not only the ones motifbreakR reported
# (tests that were not reported count as p = 1)

fdr <- p.adjust(p_corrected, method = "BH", n = n_tests)


# 6. Full output for the supplement ---------------------------------------------------------------------------

df <- as.data.frame(mb, row.names = NULL)
df[] <- lapply(df, function(x) if (is.list(x)) sapply(x, paste, collapse = ";") else x)
if ("seqMatch" %in% names(df)) df$seqMatch <- trimws(df$seqMatch)     # not in every motifbreakR version
df$Refpvalue   <- pvalues[, "ref"]
df$Altpvalue   <- pvalues[, "alt"]
df$P_corrected <- p_corrected
df$FDR         <- fdr
df <- df[, colSums(!is.na(df)) > 0]             # drop columns that are empty in the saved result
df <- df[order(df$FDR, df$P_corrected), ]
write.csv(df, file.path(OUT_DIR, "Table_S4_motifbreakR_137.csv"), row.names = FALSE)


# 7. Numbers for the manuscript -------------------------------------------------------------------------------

# printed on screen and saved to motifbreakr_fdr_summary_137.txt

strong <- df[df$effect == "strong", ]

sink(file.path(OUT_DIR, "motifbreakr_fdr_summary_137.txt"), split = TRUE)

cat("\nSNPs in Table 1:             ", length(rsid),
    "\nSNPs found in dbSNP:         ", length(unique(snps.mb$SNP_id)),
    "\nSNP alleles tested:          ", length(snps.mb),
    "\nMotifs:                      ", length(motifs),
    "\nTotal tests:                 ", n_tests,
    "\nReported (weak or strong):   ", nrow(df), "tests,", length(unique(df$SNP_id)), "SNPs",
    "\nStrong:                      ", nrow(strong), "tests,", length(unique(strong$SNP_id)), "SNPs",
    "\nSmallest strong |alleleDiff|:", min(abs(strong$alleleDiff)),
    "\nReported with FDR <", FDR_CUTOFF, ":    ", sum(df$FDR < FDR_CUTOFF),
    "\nStrong with FDR <", FDR_CUTOFF, ":      ", sum(strong$FDR < FDR_CUTOFF), "\n\n")

# the four SNPs in the paper (all alternative alleles)
highlighted <- c("rs1662336 PRDM1_HUMAN", "rs749754 SRBP2_HUMAN", "rs2546027 GLI3_HUMAN", "rs3820594 BACH2_HUMAN")
is_highlighted <- paste(df$SNP_id, sub("\\..*", "", df$providerName)) %in% highlighted

print(df[is_highlighted, c("SNP_id", "REF", "ALT", "providerName", "effect", "alleleDiff",
                           "Refpvalue", "Altpvalue", "P_corrected", "FDR")],
      row.names = FALSE, digits = 3)

cat("\nHits compared with the earlier saved result:\n")
print(comparison)

sink()

