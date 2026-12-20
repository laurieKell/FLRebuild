\name{abiMsy}
\alias{abiMsy}
\alias{abiMsy,FLBRP-method}
\title{Proportion of stock numbers above the reference age}
\usage{
abiMsy(object, ref = "msy", p = 0.9, ...)

\S4method{abiMsy}{FLBRP}(object, ref = "msy", p = 0.9)
}
\arguments{
\item{object}{An \code{FLBRP}.}

\item{ref}{Reference point. Default \code{"msy"}.}

\item{p}{Cumulative proportion used to define the reference age. Default 0.9.}

\item{...}{Passed to methods.}
}
\value{
An \code{FLQuant} of proportions by year and iteration.
}
\description{
Proportion of equilibrium stock numbers at or above the reference age from \code{\link{abiAge}}, with fishing mortality set to the chosen reference point.
}
\seealso{
\code{\link{ABIMSY}}, \code{\link{abi}}, \code{\link{abiAge}}
}
