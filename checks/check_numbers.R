# =====================================================================
# checks/check_numbers.R  --  numbers in the prose against the results
# ---------------------------------------------------------------------
# (1) Forward: every entry of results/numbers.csv (written by
#     sim/numbers.R from the summary files) must occur, as printed, in
#     the manuscript section named in its `file` column. Entries holding
#     several values separate them with ";"; each is checked.
# (2) Reverse: every decimal of the form .ddd or .dddd in the prose of
#     ../latex/sections must be one of the numbers in (1) or a design
#     constant listed in CONST. Anything else is printed for review.
# Exit status 1 if (1) finds a missing number.
# Writes checks/check_numbers_results.txt.
# =====================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(here)
NB  <- read.csv("../results/numbers.csv", stringsAsFactors = FALSE)
SEC <- "../../latex/sections"
## prose as one line, without math delimiters and \includegraphics options
txt <- function(f) {
  z <- paste(readLines(file.path(SEC, f), warn = FALSE), collapse = " ")
  z <- gsub("\\\\includegraphics\\[[^]]*\\]", "", z)
  gsub("\\s+", " ", gsub("$", "", z, fixed = TRUE))
}
out <- character(); say <- function(...) { s <- sprintf(...); out <<- c(out, s); cat(s, "\n") }

miss <- 0
for (i in seq_len(nrow(NB))) {
  tx <- txt(NB$file[i])
  for (piece in gsub("$", "", strsplit(NB$text[i], ";", fixed = TRUE)[[1]], fixed = TRUE)) {
    ok <- grepl(piece, tx, fixed = TRUE)
    if (!ok) { miss <- miss + 1; say("MISSING  %-26s %-28s in %s", NB$key[i], piece, NB$file[i]) }
  }
}
say("forward check: %d entries, %d missing", nrow(NB), miss)

## design constants and theoretical values that are not simulation output
CONST <- c(".05", ".01", ".0625", ".125", ".016", ".052", ".045", ".025", ".075", ".5", ".6", ".1", ".2",
           ".9", ".45", ".17", ".06")
known <- unique(unlist(regmatches(NB$text, gregexpr("\\.[0-9]{2,4}", NB$text))))
for (f in list.files(SEC, pattern = "\\.tex$")) {
  tx <- txt(f)
  found <- unique(unlist(regmatches(tx, gregexpr("(?<![0-9])\\.[0-9]{2,4}(?![0-9])", tx, perl = TRUE))))
  un <- setdiff(found, c(known, CONST))
  if (length(un)) say("REVIEW   %-18s %s", f, paste(sort(un), collapse = " "))
}
writeLines(out, "check_numbers_results.txt")
if (miss > 0) quit(status = 1)
