\name{[<-,FLBRP,priors,missing,FLPar-method}
\alias{[<-,FLBRP,priors,missing,FLPar-method}
\alias{[<-}
\title{Assign priors to an FLBRP}
\usage{
\S4method{[}{FLBRP,priors,missing,FLPar}(x, i, j) <- value
}
\arguments{
\item{x}{An \code{FLBRP}.}

\item{i}{The attribute name. Use \code{"priors"}.}

\item{j}{Missing.}

\item{value}{An \code{FLPar} of prior values.}
}
\value{
The \code{FLBRP}, with \code{value} stored as the \code{priors} attribute.
}
\description{
Assign an \code{FLPar} of priors to an \code{FLBRP} with \code{x["priors"] <- value}.
}
\examples{
\dontrun{
eql["priors"] <- FLPar()
}
}
