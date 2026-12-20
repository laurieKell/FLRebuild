\name{prodFn}
\alias{prodFn}
\alias{prodFn,FLBRP-method}
\alias{prodFn,FLBRPs-method}
\title{Equilibrium production curve}
\usage{
prodFn(object, ...)

\S4method{prodFn}{FLBRP}(object)

\S4method{prodFn}{FLBRPs}(object)
}
\arguments{
\item{object}{An \code{FLBRP} or \code{FLBRPs}.}

\item{...}{Unused.}
}
\value{
A data frame with columns \code{harvest}, \code{yield}, \code{rec}, \code{ssb}, \code{biomass} and \code{eb}. For \code{FLBRPs}, the rows of each object are stacked.
}
\description{
Equilibrium yield, recruitment, spawning biomass, biomass and exploitable biomass along the fishing-mortality grid of an \code{FLBRP}. If the grid does not reach the F at which yield returns to zero, that F is found and the grid is rebuilt from 0 to that value.
}
\seealso{
\code{\link{prodPts}}, \code{\link{MLP}}
}
