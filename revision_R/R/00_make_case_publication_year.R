# One-off: build data/case_publication_year.csv (publication year of each case report).
# The year is the 4-digit year in ArticleRef. One reference has no year in the source sheet and is
# set by hand from the published article (recorded in the `source` column).
# Run from the package root: Rscript R/00_make_case_publication_year.R
suppressPackageStartupMessages(library(readr))
d <- read_csv("data/analysis_dataset.csv", show_col_types = FALSE, na = c("", "NA"))
has_year <- grepl("(19|20)[0-9]{2}", d$ArticleRef)
yr <- data.frame(CaseID = d$CaseID, ArticleRef = d$ArticleRef,
                 year = NA_integer_, source = "year parsed from ArticleRef")
yr$year[has_year] <- as.integer(sub(".*((19|20)[0-9]{2}).*", "\\1", d$ArticleRef[has_year]))
override <- data.frame(CaseID = "A023", year = 2020L,
                       source = "manual: Erbay & Kamisli, Neurology India 2020;68:478-480 (no year in ArticleRef)")
i <- match(override$CaseID, yr$CaseID)
yr$year[i] <- override$year; yr$source[i] <- override$source
stopifnot(!anyNA(yr$year))
write_csv(yr, "data/case_publication_year.csv")
print(yr)
