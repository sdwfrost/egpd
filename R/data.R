#' New York Auto Insurance Complaint Rankings
#'
#' Automobile insurance company complaint data from the New York State
#' Department of Financial Services, covering filing years 2009--2020. Each row
#' represents one insurer in one filing year.
#'
#' @format A data frame with 1942 rows and 4 variables:
#' \describe{
#'   \item{year}{Filing year (2009--2020).}
#'   \item{upheld}{Number of upheld complaints against the insurer.}
#'   \item{total}{Total complaints filed against the insurer.}
#'   \item{premiums}{Premiums written (millions of USD).}
#' }
#'
#' @source New York State Department of Financial Services,
#'   Automobile Insurance Company Complaint Rankings, Beginning 2009.
"ny_complaints"

#' Doctor Visits
#'
#' Number of doctor visits for 1812 individuals from the German
#' Socio-Economic Panel (GSOEP). Originally distributed in the \pkg{zic}
#' package.
#'
#' @format A data frame with 1812 rows and 1 variable:
#' \describe{
#'   \item{visits}{Number of doctor visits (non-negative integer).}
#' }
#'
#' @source Winkelmann, R. (2004). Health care reform and the number of doctor
#'   visits -- an econometric analysis. \emph{Journal of Applied Econometrics},
#'   19(4), 455--472.
"docvisits"

#' Gaming and Betting Offenses in New South Wales
#'
#' Counts of gaming and betting offenses recorded at 342 locations in
#' New South Wales, Australia.
#'
#' @format A data frame with 342 rows and 1 variable:
#' \describe{
#'   \item{offenses}{Number of gaming and betting offenses (non-negative integer).}
#' }
#'
#' @source Australian Bureau of Statistics, New South Wales crime data.
"nsw_offenses"

#' Malaria Cases in Colombia (National, 4-Week Bins)
#'
#' National malaria case counts for Colombia, 2013--2023, aggregated from weekly
#' municipal counts into 4-week bins, with the mean 2 m air temperature and ERA5
#' precipitation of the municipalities. Used in \code{vignette("degpd-endpoint")} as a
#' real series whose bounded-tail DEGPD fits reach degenerate vertices of the
#' likelihood.
#'
#' Weekly counts are dated by an approximate week start (1 January plus 7 days per
#' week), summed over municipalities by date, indexed in weeks from the first date and
#' grouped into 4-week bins. Only bins with four weekly dates are kept, and the first
#' six bins are dropped (they lack the six-bin exposure history of the lagged climate
#' models in the analysis that motivated the vignette). The script is
#' \code{data-raw/malaria_colombia.R} in the package source repository.
#'
#' @format A data frame with 135 rows and 6 variables:
#' \describe{
#'   \item{date}{Start date of the 4-week bin.}
#'   \item{cases}{Malaria cases in the bin (non-negative integer).}
#'   \item{t}{Time in years since the first retained bin of the series (before the
#'     first six were dropped).}
#'   \item{season}{Fraction of the year at the bin start, \code{(day of year - 1)/366}.}
#'   \item{temp}{Mean 2 m air temperature (degrees C) over municipalities and weeks.}
#'   \item{precip}{Mean ERA5 total precipitation (source units, not mm).}
#' }
#'
#' @source File \code{data_final.csv} of the repository
#'   \url{https://github.com/juandavidgutier/dlnm_INLA_malaria}, the companion data of
#'   \enc{Gutiérrez}{Gutierrez}, J. D. (2026). Lagged effect of temperature and rainfall
#'   on malaria incidence in Colombia (2013--2023): an approach with Bayesian
#'   spatiotemporal adjustment. \emph{PLOS Global Public Health}, 6(3), e0006104.
#'   \doi{10.1371/journal.pgph.0006104} (CC BY 4.0). The counts originate from
#'   Colombia's national public health surveillance system (SIVIGILA), as described in
#'   the paper.
"malaria_colombia"
