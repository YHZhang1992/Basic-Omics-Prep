# Compare log intensity, paired NPX and log RFU signals across three platforms.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/proteomics.R
# Requires: limma.

set.seed(1729)
out <- "atlas_proteomics"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

suppressPackageStartupMessages(library(limma))
# Platform-like numeric scales only. P01-P80 are fictitious matched analytes.
p <- 80
n <- 48
arm <- factor(rep(c("control","treated"),each=n/2))
signal <- outer(as.numeric(1:p<=10),as.numeric(arm=="treated"))
noise <- function() matrix(rnorm(p*n,sd=.55),p)
baseline <- 8+noise()
ms <- 2^(20+signal+noise())
rfu <- 2^(12+signal+noise())
npx0 <- baseline+noise()
npx1 <- baseline+signal+noise()
save_table(data.frame(id=1:n,arm),"participants")
design <- model.matrix(~arm)
analyte <- sprintf("P%02d",1:p)
for (v in c("ms","rfu","npx0","npx1"))
  save_table(data.frame(analyte,get(v)),v)
# NPX is already log-scaled. The two-visit paired change is computed per subject.
matrices <- list(MS=log2(ms),SomaLogic=log2(rfu),Olink_change=npx1-npx0)
effects <- sapply(names(matrices),function(platform) {
  fit <- eBayes(lmFit(matrices[[platform]],design))
  tab <- topTable(fit,coef=2,number=Inf,sort.by="none",confint=TRUE)
  save_table(data.frame(analyte,tab),paste0(platform,"_contrasts"))
  tab$logFC
})
stopifnot(all(colMeans(effects[1:10,])>.5))
save_table(data.frame(analyte,effects,all_positive=rowSums(effects>0)==3),"agreement")
print(head(effects))

