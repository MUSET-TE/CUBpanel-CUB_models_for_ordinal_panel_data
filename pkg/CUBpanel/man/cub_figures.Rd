%  
% Please edit documentation in R/figures.R
\name{cub_figures}
\alias{cub_figures}
\alias{cub_png}
\alias{cub_plot_waves}
\alias{cub_plot_waves_pair}
\alias{cub_plot_within}
\alias{cub_plot_dispersion}
\alias{cub_plot_weights}
\alias{cub_plot_profiles}
\alias{cub_plot_diagnostics}
\alias{cub_plot_memory}
\alias{cub_plot_ladder}
\alias{cub_figure_list}
\alias{cub_draw}
\title{Figures}
\usage{
cub_png(expr, file, width = 2200, height = 1100, res = 180)

cub_plot_waves(D, R = NA_real_, main = NULL)

cub_plot_waves_pair(D1, R1, lab1, D2, R2, lab2)

cub_plot_within(D)

cub_plot_dispersion(series, m = NULL, k = 8L)

cub_plot_weights(D, post, main = NULL)

cub_plot_profiles(rho = NULL, s1_grid = NULL, s1 = NULL)

cub_plot_diagnostics(D, g, label = "")

cub_plot_memory(MP, m, rho_f = NA_real_, rho_u = NA_real_)

cub_plot_ladder(ladder)

cub_figure_list()

cub_draw(an, which = "waves")
}
\arguments{
\item{expr}{a plotting expression.}

\item{file, width, height, res}{PNG file and geometry.}

\item{D, D1, D2}{prepared data.}

\item{R, R1, R2}{dispersion ratios.}

\item{main, lab1, lab2}{titles.}

\item{series}{list of panels for the dispersion figure.}

\item{m, k}{scale size and number of bins.}

\item{post}{posterior quantities of the pooled rung.}

\item{rho, s1_grid, s1}{correlation audit and profiles.}

\item{g}{fit statistics of a rung.}

\item{label}{rung label.}

\item{MP}{memory profile.}

\item{rho_f, rho_u}{lag coefficients.}

\item{ladder}{ladder object.}

\item{an}{an object returned by \code{\link{cubpanel_analyse}}.}

\item{which}{one of \code{names(cub_figure_list())}.}
}
\value{
\code{NULL} invisibly (\code{cub_png}: the file name).
}
\description{
\code{cub_draw} draws any figure an analysis object can produce;
\code{cub_png} writes a figure to PNG.  The \code{cub_plot_*}
functions take explicit arguments and are used by the replication
script.
}
