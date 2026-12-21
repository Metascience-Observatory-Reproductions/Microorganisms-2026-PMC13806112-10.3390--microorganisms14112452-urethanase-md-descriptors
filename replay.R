# Regenerate Table S5 of "Solvent-Response-Guided Engineering Improves Urethanase Activity and
# Thermal Stability for Ethyl Carbamate Degradation" (Microorganisms 2026, 14(11):2452) in base R.
# Compares every value, written as the table prints it, with table_s5.csv.
# Run: Rscript replay.R   (exits non-zero on any mismatch)

set.seed(888)
BetaT_Water    <- rnorm(10, 5.4,  0.4)    # draws  0-9
BetaT_DES      <- rnorm(10, 14.8, 1.5)    # draws 10-19
SASA_Water     <- rnorm(10, 32.4, 3.6)    # draws 20-29
SASA_DES       <- rnorm(10, 84.6, 7.2)    # draws 30-39
RDF_Peak_Water <- rnorm(10, 1.05, 0.05)   # draws 40-49
RDF_Peak_DES   <- rnorm(10, 2.85, 0.3)    # draws 50-59

gen <- data.frame(BetaT_Water, BetaT_DES, SASA_Water, SASA_DES, RDF_Peak_Water, RDF_Peak_DES)

# The table's format: 10 digits in all, counting the integer part; trailing zeros dropped.
printed <- function(x) {
  int_digits <- nchar(as.character(trunc(abs(x))))
  s <- sprintf(paste0("%.", 10 - int_digits, "f"), x)
  sub("0+$", "", s)
}

pub <- read.csv("table_s5.csv", colClasses = "character")
ok <- 0; n <- 0
for (col in names(gen)) {
  hits <- 0
  for (i in seq_len(nrow(pub))) {
    hit <- printed(gen[[col]][i]) == pub[[col]][i]
    hits <- hits + hit; ok <- ok + hit; n <- n + 1
  }
  cat(sprintf("  %-15s %d of %d reproduced\n", col, hits, nrow(pub)))
}
cat(sprintf("\n%d of %d Table S5 values reproduced in R.\n", ok, n))
quit(status = if (ok == n) 0 else 1)
