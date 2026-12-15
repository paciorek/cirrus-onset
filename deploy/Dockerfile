# Image for the onset Shiny app: R, Shiny and the R packages the code uses.
#
# The app's code is NOT in the image: the Kubernetes pod clones the GitHub
# repository at startup (see k8s/onset-shiny.yaml), so app changes only need
# a push and `kubectl rollout restart`.  Rebuild this image only when the R
# version or the set of packages changes.
#
# Build and push (from the repository root)
#   docker build -t paciorek/onset-shiny:r4.6.0-1 deploy/
#   docker push paciorek/onset-shiny:r4.6.0-1

ARG R_VERSION=4.6.0
FROM rocker/r-ver:${R_VERSION}

# System libraries: git (to clone the app), NetCDF (ncdf4), GDAL/GEOS/PROJ/
# udunits (sf, for the shapefile overlay), and font/graphics libraries (ragg).
RUN apt-get update && apt-get install -y --no-install-recommends \
        git ca-certificates \
        libnetcdf-dev \
        libgdal-dev libgeos-dev libproj-dev libudunits2-dev libssl-dev \
        libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev libwebp-dev \
        libharfbuzz-dev libfribidi-dev libfontconfig1-dev \
    && rm -rf /var/lib/apt/lists/*

# R packages (mgcv ships with R).  rocker/r-ver installs binaries from Posit
# Package Manager pinned to the R release date, so versions are reproducible.
RUN install2.r --error --skipinstalled --ncpus -1 \
        shiny fields maps ncdf4 sf future future.apply ragg \
    && rm -rf /tmp/downloaded_packages

# Fail the build if any package does not load
RUN Rscript -e 'for (p in c("shiny","mgcv","fields","maps","ncdf4","sf","future","future.apply","ragg")) suppressPackageStartupMessages(library(p, character.only = TRUE))'

# Unprivileged user (uid 1000); the pod runs as this user
RUN useradd --uid 1000 --create-home --shell /bin/bash shiny
USER shiny
WORKDIR /home/shiny

EXPOSE 3838

# Overridden by the Deployment; useful for `docker run` with the repository
# mounted at /srv/onset/app.
ENV ONSET_DIR=/srv/onset/app
CMD ["R", "--no-save", "-e", "shiny::runApp('/srv/onset/app/shiny', host = '0.0.0.0', port = 3838, launch.browser = FALSE)"]
