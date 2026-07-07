# DEWSeq helper

This package contains helper functions to add specific gene annotation and region intersection to [DEWSeq](https://bioconductor.org/packages//release/bioc/html/DEWSeq.html) results

## How to install this package

### Dependencies

```R
> install.packages(c("devtools", "BiocManager"))
```

clone this repo and make sure that [BiocManager](https://cran.r-project.org/web/packages/BiocManager/vignettes/BiocManager.html) package is already installed

```bash
cd /path/to/dewseqhelper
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

### Build manual

**:warning:** This section assumes that you have either [texlive](https://tug.org/texlive/) or an equivalent LaTeX distribution installed in your system, or that you are developing inside a dev container environment defined [here](.devcontainer/).

```R
> library(devtools)
> manual_dir <- "./manual"
> if(!dir.exists(manual_dir)) {dir.create(manual_dir)}
> build_manual(path = manual_dir)
```

## Functions

Refer the [manual](manual/DEWSeqHelper_0.4.1.pdf)