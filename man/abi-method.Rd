\name{abi}
\alias{abi}
\alias{abi,FLStock,FLBRP-method}
\alias{abi,FLStock,FLQuant-method}
\title{Age-based indicator}
\usage{
abi(object, age, ...)

\S4method{abi}{FLStock,FLBRP}(object, age, ref = "msy", p = 0.9)

\S4method{abi}{FLStock,FLQuant}(object, age)
}
\arguments{
\item{object}{An \code{FLStock}.}

\item{age}{An \code{FLBRP} used to compute the reference age, or an \code{FLQuant} of threshold ages.}

\item{ref}{Reference point used when \code{age} is an \code{FLBRP}. Default \code{"msy"}.}

\item{p}{Cumulative proportion used to define the reference age. Default 0.9.}

\item{...}{Passed to methods.}
}
\value{
An \code{FLQuant} of ABI values by year and iteration.
}
\description{
Ratio of the observed proportion of stock numbers at or above a threshold age to the proportion expected at a reference point. Values above 1 mean more older fish than expected; values below 1 mean fewer.
}
\details{
When \code{age} is an \code{FLBRP}, the reference age comes from \code{\link{abiAge}} and the reference proportion from \code{\link{abiMsy}}. When \code{age} is an \code{FLQuant}, that age is the threshold.
}
\seealso{
\code{\link{ABI}}, \code{\link{abiAge}}, \code{\link{abiMsy}}
}
