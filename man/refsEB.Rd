\name{refsEB}
\alias{refsEB}
\alias{refsEB,FLBRP-method}
\title{Reference points in exploitable biomass}
\usage{
refsEB(x, ...)

\S4method{refsEB}{FLBRP}(x, shape = NULL)
}
\arguments{
\item{x}{An \code{FLBRP}.}

\item{shape}{Optional BMSY/B0 ratio. When supplied, virgin exploitable biomass is set to \code{bmsy / shape}.}

\item{...}{Unused.}
}
\value{
An \code{FLPar} with \code{msy}, \code{bmsy}, \code{virgin}, \code{fcrash} and \code{fmsy}, with biomass slots in exploitable-biomass units.
}
\description{
MSY, BMSY, virgin biomass, Fcrash and FMSY read from an \code{FLBRP}, with the biomass reference points expressed as exploitable biomass.
}
\seealso{
\code{\link{refptsEB}}
}
