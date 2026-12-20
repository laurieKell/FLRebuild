\name{recoveryPT}
\alias{recoveryPT}
\alias{recoveryPT,PellaTomlinson-method}
\alias{recoveryPT,numeric-method}
\alias{recoveryPT,data.frame-method}
\alias{recoveryPT,FLPar-method}
\alias{recoveryPT,list-method}
\title{Recovery trajectory of a Pella-Tomlinson stock}
\usage{
recoveryPT(object, ...)

\S4method{recoveryPT}{PellaTomlinson}(
  object,
  F_val,
  initial_biomass = NULL,
  target_biomass = NULL,
  max_years = 100,
  tolerance = 0.01,
  ...
)
}
\arguments{
\item{object}{A \code{PellaTomlinson} object, or parameters as a named numeric vector, data frame, \code{FLPar} or list.}

\item{F_val}{Fishing mortality held during recovery.}

\item{initial_biomass}{Starting biomass. Default is 10 percent of virgin biomass.}

\item{target_biomass}{Biomass that ends the recovery. Default is BMSY.}

\item{max_years}{Maximum number of years. Default 100.}

\item{tolerance}{Relative distance from the target that counts as recovered. Default 0.01.}

\item{...}{Passed to methods.}
}
\value{
The recovery trajectory, including the year the target is reached when that happens within \code{max_years}.
}
\description{
Project a Pella-Tomlinson stock forward at a fixed fishing mortality until biomass reaches a target, or until \code{max_years}.
}
