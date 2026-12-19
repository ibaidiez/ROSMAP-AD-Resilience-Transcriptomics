# syntax=docker/dockerfile:1

# R 4.5.2 and Bioconductor 3.22
FROM bioconductor/bioconductor_docker:3.22-r-4.5.2

USER root
WORKDIR /project

# Linux system libraries for scientific R packages
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    cmake \
    gfortran \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libhdf5-dev \
    libgsl-dev \
    libglpk-dev \
    libudunits2-dev \
    libgdal-dev \
    libgeos-dev \
    libproj-dev \
    libmagick++-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    && rm -rf /var/lib/apt/lists/*

# Avoid installing optional packages from Remotes fields
ENV RENV_CONFIG_INSTALL_REMOTES=FALSE
ENV RENV_CONFIG_CACHE_SYMLINKS=FALSE
ENV RENV_PATHS_CACHE=/renv/cache

# Copy reproducibility metadata
COPY renv.lock .Rprofile ./
COPY renv/activate.R renv/activate.R
COPY renv/settings.json renv/settings.json

# Override legacy C++11 flags for compatibility with RcppArmadillo
RUN printf '%s\n' 'CXX11STD = -std=gnu++17' > /tmp/rosmap-Makevars
ENV R_MAKEVARS_USER=/tmp/rosmap-Makevars

# Restore exactly the versions recorded in renv.lock
RUN --mount=type=cache,target=/renv/cache \
    Rscript -e 'options(renv.config.install.remotes = FALSE); renv::restore(prompt = FALSE)'

# Copy manuscript analysis scripts (not controlled-access data)
COPY snRNAseq_exp12_*.R ./
COPY RNAseq_bulk_*.R ./
COPY README.md ./

CMD ["R"]
