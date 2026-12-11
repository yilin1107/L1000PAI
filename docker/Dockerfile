# L1000PAI browser interface: pai_app() on port 3838.
#
#   docker build -f docker/Dockerfile -t l1000pai .          (from the repository root)
#   docker run --rm -p 3838:3838 -v l1000pai-cache:/cache l1000pai
#
# Then open http://localhost:3838. Give Docker at least 8 GB of memory: one report needs about 6 GB.
# The L1000 libraries and the gene-set collections are not part of the image. They are downloaded and
# verified at the first run into /cache; keep the named volume so that later runs work offline.
# On a server shared with people you do not know, add -e PAI_APP_ALLOW_RDS=false.

FROM rocker/r-ver:4.6.1

ENV LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    L1000PAIDATA_CACHE=/cache \
    PAI_APP_ALLOW_RDS=true

RUN apt-get update && apt-get install -y --no-install-recommends \
        libcurl4-openssl-dev libssl-dev libxml2-dev libglpk-dev zlib1g-dev \
        libcairo2-dev libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
        libpng-dev libjpeg-dev libtiff5-dev fonts-liberation fonts-dejavu-core \
    && rm -rf /var/lib/apt/lists/*

# Dependencies first, so that a change in the package code does not reinstall them.
COPY DESCRIPTION /src/L1000PAI/DESCRIPTION
RUN Rscript -e 'install.packages(c("BiocManager", "remotes"))' \
 && Rscript -e 'options(repos = BiocManager::repositories()); remotes::install_deps("/src/L1000PAI", dependencies = c("Depends", "Imports"), upgrade = "never")' \
 && Rscript -e 'install.packages(c("shiny", "bslib", "DT"))' \
 && Rscript -e 'remotes::install_github("yilin1107/L1000PAIdata@v1.0.0", upgrade = "never")'

COPY . /src/L1000PAI
RUN R CMD INSTALL --no-docs --no-multiarch /src/L1000PAI \
 && rm -rf /src \
 && Rscript -e 'stopifnot(requireNamespace("L1000PAI"), requireNamespace("L1000PAIdata"), requireNamespace("shiny"))'

RUN useradd --create-home pai && mkdir -p /cache && chown pai /cache
USER pai
VOLUME /cache
EXPOSE 3838

CMD ["Rscript", "-e", "L1000PAI::pai_app(host = '0.0.0.0', port = 3838, launch.browser = FALSE, allow_rds = tolower(Sys.getenv('PAI_APP_ALLOW_RDS', 'true')) == 'true')"]
