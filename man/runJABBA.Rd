\name{runJABBA}
\alias{runJABBA}
\alias{runJABBA,FLStock-method}
\alias{runJABBA,data.frame-method}
\title{Fit JABBA from an FLStock or a catch table}
\usage{
runJABBA(object, ...)

\S4method{runJABBA}{FLStock}(
  object,
  method = c("ices", "fishlife", "flbrp"),
  priors = NULL,
  index = "ebiomass",
  model = "Pella_m",
  assessment = as.character(FLCore::name(object)),
  scenario = "",
  q_bounds = NULL,
  sigma.est = TRUE,
  fixed.obsE = 0.1,
  sigma.proc = TRUE,
  fixed.procE = 0.3,
  igamma = c(3, 0.1),
  currentDepletion = "",
  initialDepletion = NA,
  quick = TRUE,
  nc = 3,
  ...
)

\S4method{runJABBA}{data.frame}(
  object,
  priors,
  index = NULL,
  model = "Pella_m",
  assessment = "",
  scenario = "",
  q_bounds = NULL,
  sigma.est = TRUE,
  fixed.obsE = 0.1,
  sigma.proc = TRUE,
  fixed.procE = 0.3,
  igamma = c(3, 0.1),
  currentDepletion = "",
  initialDepletion = NA,
  quick = TRUE,
  nc = 3,
  ...
)
}
\arguments{
\item{object}{An \code{FLStock}, or a catch data frame with columns \code{year} and \code{catch}.}

\item{method}{Prior source used when \code{priors} is \code{NULL}.}

\item{priors}{Prior list from \code{\link{jabbaPriors}}. Required for the data-frame method. The \code{FLStock} method builds priors when this is \code{NULL}.}

\item{index}{Index passed to \code{\link{jabbaInput}}, or an index table for the data-frame method.}

\item{model}{JABBA model name. Default \code{"Pella_m"}.}

\item{assessment}{Assessment label.}

\item{scenario}{Scenario label.}

\item{q_bounds}{Optional catchability bounds.}

\item{sigma.est}{Estimate the observation error. Default \code{TRUE}.}

\item{fixed.obsE}{Observation error used when \code{sigma.est} is \code{FALSE}.}

\item{sigma.proc}{Estimate the process error. Default \code{TRUE}.}

\item{fixed.procE}{Process error used when \code{sigma.proc} is \code{FALSE}.}

\item{igamma}{Inverse-gamma parameters for the variance priors.}

\item{currentDepletion}{Optional current-depletion prior.}

\item{initialDepletion}{Optional initial-depletion prior.}

\item{quick}{Use the quick MCMC settings. Default \code{TRUE}.}

\item{nc}{Number of MCMC chains. Default 3.}

\item{...}{Passed to \code{\link{jabbaInput}} and \code{\link{jabbaPriors}}.}
}
\value{
A list with the JABBA input, the fit, and the priors. If the fit fails, the input and priors are still returned.
}
\description{
Fit a JABBA assessment. The \code{FLStock} method builds the catch, index and priors first. The data-frame method expects those tables directly.
}
\seealso{
\code{\link{jabbaInput}}, \code{\link{jabbaPriors}}
}
