# Optional check, independent of the Python and spreadsheet implementations.
# Run from the package root: Rscript --vanilla paper/holm_check.R
readfig <- function(i) {
    a <- read.csv(sprintf("paper/figure_data/Fig_%d.csv",i),check.names=FALSE)
    a$idx <- seq_len(nrow(a))+1L
    a <- a[!is.na(a[["P (two-sided)"]]),]
    a$ph <- p.adjust(a[["P (two-sided)"]],method="holm")
    stopifnot(max(abs(a$ph - a[["Holm within"]]))<1e-13)
    a[, c("Panel","idx","People","Estimate","P (two-sided)","ph","Holm across 39","Figure stars")]
}
f <- rbind(readfig(3),readfig(4))
x <- read.csv("paper/figure_data/Multiplicity.csv",check.names=FALSE)
stopifnot(nrow(f)==39, identical(f$idx,x[["Worksheet row"]]), identical(f$Panel,x$Panel))
stopifnot(identical(f$People,x$People),max(abs(f$Estimate-x$Estimate))<1e-12)
stopifnot(sum(substr(f$Panel,1,1)=="3")==18L,sum(substr(f$Panel,1,1)=="4")==21L)
d <- read.csv("reference/current/aggregate/coverage_changes.csv")
d <- subset(d,pool=="main" & criterion==3)
j <- which(x$Comparison=="Change in coverage gap")
stopifnot(nrow(d)==1L,length(j)==1L, f$Panel[j]=="3e",f$People[j]==d$n,abs(f$Estimate[j]-d$value)<1e-10,f[["P (two-sided)"]][j]==d$p)
x39 <- p.adjust(f[["P (two-sided)"]],method="holm")
stopifnot(max(abs(x39 - f[["Holm across 39"]]))<1e-13)
stopifnot(max(abs(x39 - x[["Holm across 39"]]))<1e-13)
stopifnot(max(abs(f$ph - x[["Holm within"]]))<1e-13)
stopifnot(max(abs(f[["P (two-sided)"]] - x[["Raw P"]]))<1e-13)
stars <- strrep("*",(f$ph<0.05)+(f$ph<0.01)+(f$ph<0.001))
stopifnot(identical(stars,f[["Figure stars"]]),identical(stars,x[["Figure stars"]]))
cat("R reproduced both Holm adjustments and all 39 figure labels.\n")
print(x[,c("Panel","Comparison","Raw P","Holm within","Holm across 39","Figure stars")],digits=9,row.names=FALSE)
