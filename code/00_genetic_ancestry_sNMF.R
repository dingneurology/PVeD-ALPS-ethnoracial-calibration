# 00_genetic_ancestry_sNMF.R
# HABS-HD genome-wide genetic ancestry (Releases 1-3 genotypes; hg38; IID = MED_ID).
# Pipeline: autosomal SNP/sample QC -> bigsnpr::bed_autoSVD PCA -> LEA::snmf (K = 2-5; K = 3 reported; seed 2026).
# Outputs: $PROJECT_DIR/analysis/ancestry/habs_ancestry.csv and snmf_cross_entropy.csv.
#  QC: autosomes, single-letter ACGT SNPs, unique positions, SNP call rate >= 98%, MAF >= 5%; sample call rate >= 95%
#  PCA: bigsnpr::bed_autoSVD (clumping r2 0.1; long-range-LD regions removed automatically), k = 10
#  Relatedness: NOT filtered (KING needs plink2) -> listed as a limitation
#  Global ancestry: LEA::snmf, K = 2-5 (K = 3 pre-specified: African, European, Indigenous American), 60k pruned SNPs, 5 runs, best by cross-entropy
#  No reference panel: components labelled by their mean in self-identified groups.
#  Output: ancestry/habs_ancestry.csv (MED_ID, PC1-PC10, AFR, EUR, NAT)
suppressMessages({ library(bigsnpr); library(LEA); library(dplyr) })
base <- Sys.getenv("PROJECT_DIR", "."); p <- file.path(base, "analysis"); w <- file.path(p, "ancestry"); dir.create(w, showWarnings = FALSE); setwd(w); set.seed(2026)
bedfile <- normalizePath(file.path(base, "HABS-HDGWAS", "HABSHD_release_1_2_3_OC_YC_FIDsTo1_updateSex.bed"))
obj <- bed(bedfile); map <- obj$map; fam <- obj$fam; n <- nrow(fam)
ok <- map$chromosome %in% 1:22 & map$allele1 %in% c("A","C","G","T") & map$allele2 %in% c("A","C","G","T")
pos <- paste(map$chromosome, map$physical.pos); ok <- ok & !(pos %in% pos[duplicated(pos)])
st <- bed_MAF(obj, ind.col = which(ok), ncores = 8)
ind.col <- which(ok)[st$maf >= 0.05 & st$N / n >= 0.98]
cnt <- bed_counts(obj, ind.col = ind.col, byrow = TRUE, ncores = 8)
ind.row <- which(cnt[4, ] / length(ind.col) <= 0.05)
cat("SNPs: all", nrow(map), "-> QC", length(ind.col), "; samples:", n, "-> QC", length(ind.row), "\n")
svd <- bed_autoSVD(obj, ind.row = ind.row, ind.col = ind.col, k = 10, thr.r2 = 0.1, ncores = 1)   # ncores > 1 hung in the SVD step on macOS
pc <- predict(svd); colnames(pc) <- paste0("PC", 1:10); sub <- attr(svd, "subset"); cat("SNPs used for PCA:", length(sub), "\n")
cat("variance (singular values^2, share of top10):\n"); print(round(svd$d^2 / sum(svd$d^2), 3))
# ---- sNMF input (.geno: one line per SNP, one digit per individual, 9 = missing)
js <- sort(sample(sub, min(60000, length(sub))))
if (!file.exists("snmf_in.geno")) {
  if (!file.exists("snmf_tmp.rds")) snp_readBed2(bedfile, backingfile = file.path(w, "snmf_tmp"), ind.row = ind.row, ind.col = js)
  G <- snp_attach("snmf_tmp.rds")$genotypes; con <- file("snmf_in.geno", "w")
  for (s in split(seq_len(ncol(G)), ceiling(seq_len(ncol(G)) / 2000))) { M <- G[, s]; M[is.na(M)] <- 9L; writeLines(apply(M, 2, paste, collapse = ""), con) }
  close(con) }
pj <- snmf("snmf_in.geno", K = 2:5, entropy = TRUE, repetitions = 5, project = "new", CPU = 8, alpha = 10, seed = 2026)
ce <- sapply(2:5, function(k) min(cross.entropy(pj, K = k))); names(ce) <- 2:5; cat("\ncross-entropy by K:\n"); print(round(ce, 4))
Q3 <- Q(pj, K = 3, run = which.min(cross.entropy(pj, K = 3)))
anc <- data.frame(MED_ID = fam$sample.ID[ind.row], pc, Q3)
d <- readRDS(file.path(p, "revision_v1", "analytic_rev.rds"))$HABS %>% select(ID, eth3)
m <- anc %>% inner_join(d, by = c(MED_ID = "ID")); cm <- sapply(c("White", "Black", "Hispanic"), function(g) colMeans(m[m$eth3 == g, paste0("V", 1:3)]))
cat("\ncomponent means by self-identified group:\n"); print(round(cm, 3))
lab <- c(EUR = unname(which.max(cm[, "White"] - cm[, "Black"] - cm[, "Hispanic"])), AFR = unname(which.max(cm[, "Black"])), NAT = unname(which.max(cm[, "Hispanic"] - cm[, "White"])))
stopifnot(length(unique(lab)) == 3)
names(anc)[match(paste0("V", lab), names(anc))] <- names(lab)
write.csv(anc, "habs_ancestry.csv", row.names = FALSE); write.csv(data.frame(K = 2:5, cross_entropy = ce), "snmf_cross_entropy.csv", row.names = FALSE)
m <- anc %>% inner_join(d, by = c(MED_ID = "ID"))
cat("\nancestry by self-identified group (median [IQR]):\n")
print(as.data.frame(m %>% group_by(eth3) %>% summarise(n = n(), across(c(AFR, EUR, NAT), ~ sprintf("%.2f [%.2f-%.2f]", median(.x), quantile(.x, .25), quantile(.x, .75))))))
cat("\ncorrelation of PCs with ancestry proportions:\n"); print(round(cor(m[, paste0("PC", 1:4)], m[, c("AFR", "EUR", "NAT")]), 2))
unlink(c("snmf_tmp.bk", "snmf_tmp.rds"))
