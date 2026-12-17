ARG INTERNAL_GITLAB_REPO

FROM ${INTERNAL_GITLAB_REPO}/ctek/docker/r-lang/r-base:4.6

# Necessary R libraries
RUN apt-get update -qq && apt-get -y --no-install-recommends install \
  pandoc-citeproc \
  r-cran-devtools \
  r-cran-tidyverse \
  r-cran-checkmate \
  r-cran-openxlsx \
  r-cran-here \
  r-cran-shinydashboard \
  r-cran-shiny \
  r-cran-readxl \
  r-cran-rcolorbrewer \
  r-cran-shinyace \
  r-cran-rmarkdown \
  r-cran-knitr \
  r-cran-connectapi \
  r-cran-dt \
  r-cran-leaflet \
  r-cran-rmarkdown \
  r-cran-shinycssloaders \
  r-cran-covr \
  r-cran-tcpl \
  r-cran-rsconnect \
  && rm -rf /var/lib/apt/lists/*



