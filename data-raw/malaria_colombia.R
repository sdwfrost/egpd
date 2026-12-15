#!/usr/bin/env Rscript
# Build data/malaria_colombia.rda: national malaria counts for Colombia in 4-week
# bins, 2013-2023, used by vignette("degpd-endpoint").
#
# Source: data_final.csv of https://github.com/juandavidgutier/dlnm_INLA_malaria,
# the companion repository of Gutierrez JD (2026), "Lagged effect of temperature and
# rainfall on malaria incidence in Colombia (2013-2023): an approach with Bayesian
# spatiotemporal adjustment", PLOS Global Public Health, doi:10.1371/journal.pgph.0006104
# (CC BY 4.0). The weekly municipal counts originate from Colombia's national public
# health surveillance system (SIVIGILA), as described in the paper.
#
# Usage, from the package root:
#   Rscript data-raw/malaria_colombia.R <path to data_final.csv>
#
# The series is built as in the analysis that motivated degpd_endpoint() (the
# "national" cell of a climate-and-cases comparison): weekly counts are dated by an
# approximate week start (1 January + 7 (week - 1)), summed over municipalities and
# averaged for temperature and precipitation by date; dates are indexed in weeks from
# the first, grouped into 4-week bins, and only bins with exactly four weekly dates are
# kept (so a bin holding a week 53 is dropped). The first six bins are dropped, as they
# lack the six-bin exposure history used by the lagged climate models of that analysis.
# t is time in years from the first bin; season the fraction of the year.

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else
  "../../data/malaria/dlnm_INLA_malaria/data_final.csv"
raw <- utils::read.csv(src, stringsAsFactors = FALSE)
raw$date <- as.Date(paste0(raw$year, "-01-01")) + (raw$week - 1) * 7

## national totals (cases) and means (climate) by date
by_date <- stats::aggregate(cbind(cases = raw$cases), list(date = raw$date), sum)
clim <- stats::aggregate(cbind(temp = raw$t2m, precip = raw$tp), list(date = raw$date),
                         function(v) mean(v, na.rm = TRUE))
u <- merge(by_date, clim, by = "date")
u <- u[order(u$date), ]

## 4-week bins of the week index; complete bins only
idx <- round(as.numeric(u$date - min(u$date)) / 7)
u$bin <- idx %/% 4L
b <- do.call(rbind, lapply(split(u, u$bin), function(g)
  data.frame(bin = g$bin[1], date = min(g$date), cases = sum(g$cases),
             temp = mean(g$temp), precip = mean(g$precip), rows = nrow(g))))
b <- b[b$rows == 4L, ]
b <- b[order(b$bin), ]
b$t <- as.numeric(b$date - min(b$date)) / 365.25
b$season <- (as.numeric(format(b$date, "%j")) - 1) / 366
b$cases <- as.integer(round(b$cases))
## drop the first six retained bins (no six-bin exposure history)
b <- b[-seq_len(6L), ]
malaria_colombia <- data.frame(date = b$date, cases = b$cases, t = b$t, season = b$season,
                               temp = b$temp, precip = b$precip)
rownames(malaria_colombia) <- NULL
stopifnot(nrow(malaria_colombia) == 135L, max(malaria_colombia$cases) == 9240L)
save(malaria_colombia, file = file.path("data", "malaria_colombia.rda"), compress = "xz")
cat("wrote data/malaria_colombia.rda:", nrow(malaria_colombia), "rows\n")
