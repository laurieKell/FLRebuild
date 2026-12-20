\name{jabbaPriors}
\alias{jabbaPriors}
\alias{jabbaPriors,FLStock-method}
\title{JABBA priors from an FLStock}
\usage{
jabbaPriors(object, method = c("ices", "fishlife", "flbrp"), ...)

\S4method{jabbaPriors}{FLStock}(
  object,
  method = c("ices", "fishlife", "flbrp"),
  prior.cv = 0.3,
  initial.yrs = 5,
  current.yrs = 5,
  sr = "bevholtSV",
  b0.mult = 8,
  shape = 0.4,
  ...
)
}
\arguments{
\item{object}{An \code{FLStock}.}

\item{method}{Prior source: \code{"ices"}, \code{"fishlife"} or \code{"flbrp"}.}

\item{prior.cv}{Coefficient of variation of the priors. Default 0.30.}

\item{initial.yrs}{Years at the start of the series used for initial depletion. Default 5.}

\item{current.yrs}{Years at the end of the series used for current depletion. Default 5.}

\item{sr}{Stock-recruit relationship used by the \code{"flbrp"} method. Default \code{"bevholtSV"}.}

\item{b0.mult}{Multiplier used by the \code{"fishlife"} method for virgin biomass. Default 8.}

\item{shape}{Shape used by the \code{"fishlife"} method. Default 0.40.}

\item{...}{Passed to the chosen prior method.}
}
\value{
A list with prior means and standard deviations for JABBA.
}
\description{
Build JABBA priors from an \code{FLStock} using an ICES rule, FishLife, or an FLBRP fit.
}
\seealso{
\code{\link{jabbaInput}}, \code{\link{runJABBA}}
}
