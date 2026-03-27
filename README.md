# DEWSeq helper

Some helper functions to add specific gene annotation and region intersection to DEWSeq results

## How to install this package

clone this repo and make sure that [BiocManager](https://cran.r-project.org/web/packages/BiocManager/vignettes/BiocManager.html) package is already installed

```bash
cd dewseqhelper
```

```R
# launch R from repo base directory and 
# install devtools and remotes
> install.packages(c("devtools", "remotes"))
# build the package
> library(devtools)
> build(path=".")
# package will be built as DEWSeqHelper_<version>.tar.gz
# install this locally
> options(repos = BiocManager::repositories())
> library(remotes)
> install_local("DEWSeqHelper_<version>.tar.gz")
```
## Functions

Refer the [manual](manual/DEWSeqHelper_0.3.1.pdf)