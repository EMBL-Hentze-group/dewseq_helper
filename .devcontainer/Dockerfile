FROM rocker/tidyverse:4.5.1
# Install additional packages if needed
RUN apt-get update &&\
    apt-get clean && \
    Rscript -e "install.packages(c('BioManager','arrow','languageserver','httpgd'), repos='http://cran.r-project.org')" && \
    Rscript -e "BiocManager::install(c('GenomicRanges','rtracklayer'))" && \
    rm -rf /var/lib/apt/lists/*