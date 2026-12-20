\name{MLP}
\alias{MLP}
\alias{MLP,FLBRP-method}
\alias{MLP,FLBRPs-method}
\title{Biomass at the median historical yield}
\usage{
MLP(object, ...)

\S4method{MLP}{FLBRP}(object, rm.neg = TRUE)

\S4method{MLP}{FLBRPs}(object, rm.neg = TRUE)
}
\arguments{
\item{object}{An \code{FLBRP} or \code{FLBRPs}.}

\item{rm.neg}{Drop historical points with non-positive yield before taking the median. Default \code{TRUE}.}

\item{...}{Passed to methods.}
}
\value{
A data frame with \code{ssb} and \code{yield}. \code{yield} is the median historical yield. \code{ssb} is the spawning biomass on the ascending limb of the equilibrium curve at that yield.
}
\description{
Median historical yield, and the spawning biomass that produces that yield on the equilibrium curve below BMSY.
}
\seealso{
\code{\link{prodPts}}, \code{\link{prodFn}}
}
