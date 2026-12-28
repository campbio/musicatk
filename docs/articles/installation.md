# 

## Introduction

Mutational signatures are carcinogenic exposures or aberrant cellular
processes that can cause alterations to the genome. We created musicatk
(MUtational SIgnature Comprehensive Analysis ToolKit) to address
shortcomings in versatility and ease of use in other pre-existing
computational tools. Although many different types of mutational data
have been generated, current software packages do not have a flexible
framework to allow users to mix and match different types of mutations
in the mutational signature inference process. Musicatk enables users to
count and combine multiple mutation types, including SBS, DBS, and
indels. Musicatk calculates replication strand, transcription strand and
combinations of these features along with discovery from unique and
proprietary genomic feature associated with any mutation type. Musicatk
also implements several methods for discovery of new signatures as well
as methods to infer exposure given an existing set of signatures.
Musicatk provides functions for visualization and downstream exploratory
analysis including the ability to compare signatures between cohorts and
find matching signatures in COSMIC V2 or COSMIC V3.

## Installation

To install the latest stable release of **musicatk** from
[Bioconductor](http://bioconductor.org/packages/musicatk/):

\
`if`` ``(``!`[`requireNamespace`](https://rdrr.io/r/base/ns-load.html)`(``"BiocManager"``, quietly ``=`` ``TRUE``)``)`` ``{`\
`  `[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"BiocManager"``)`\
`}`\
`BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"musicatk"``)`

The latest stable version of **musicatk** can be installed from GitHub
using `devtools`:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`devtools`](https://devtools.r-lib.org/)`)`\
[`install_github`](https://devtools.r-lib.org/reference/install-deprecated.html)`(``"campbio/musicatk"``)`

The development version of **musicatk** can also be installed from
GitHub using `devtools`:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`devtools`](https://devtools.r-lib.org/)`)`\
[`install_github`](https://devtools.r-lib.org/reference/install-deprecated.html)`(``"campbio/musicatk@devel"``)`
