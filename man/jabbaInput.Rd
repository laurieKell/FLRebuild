\name{jabbaInput}
\alias{jabbaInput}
\alias{jabbaInput,FLStock-method}
\title{Catch and index tables for JABBA}
\usage{
jabbaInput(object, ...)

\S4method{jabbaInput}{FLStock}(object, index = "ebiomass", catch.fun = FLCore::catch, ...)
}
\arguments{
\item{object}{An \code{FLStock}.}

\item{index}{Name of an index function, an index function, or an index already prepared for JABBA. Default \code{"ebiomass"}.}

\item{catch.fun}{Function that returns the catch series. Default \code{FLCore::catch}.}

\item{...}{Passed to the index function.}
}
\value{
A list with \code{catch} and \code{index} data frames.
}
\description{
Build the catch and abundance-index tables that \code{\link{runJABBA}} passes to JABBA.
}
\seealso{
\code{\link{jabbaPriors}}, \code{\link{runJABBA}}
}
