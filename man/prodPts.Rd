\name{prodPts}
\alias{prodPts}
\alias{prodPts,FLBRP-method}
\alias{prodPts,FLBRPs-method}
\title{Observed surplus-production points}
\usage{
prodPts(object, ...)

\S4method{prodPts}{FLBRP}(object)

\S4method{prodPts}{FLBRPs}(object)
}
\arguments{
\item{object}{An \code{FLBRP} or \code{FLBRPs}.}

\item{...}{Unused.}
}
\value{
For an \code{FLBRP}, the same object as \code{\link{tseries}}. For \code{FLBRPs}, a data frame with one block of rows per object.
}
\description{
Observed biomass, surplus production and yield for the years in an equilibrium object. This is the historical series paired with \code{\link{prodFn}}.
}
\seealso{
\code{\link{prodFn}}, \code{\link{MLP}}, \code{\link{tseries}}
}
