# Mutational processes shared by several modalities with MOTET

*Computed with musicatk 2.7.47 on 2026-12-31. The code below downloads
approximately 120 MB of data from the Genomic Data Commons and fits a
Bayesian model. Fitting the model takes approximately an hour when the
chains are run one after another, and considerably less when they are
run in parallel.*

## Introduction

A single mutational process can produce more than one type of mutation.
Tobacco smoke, for example, produces a characteristic pattern of single
base substitutions (COSMIC SBS4), a pattern of double base substitutions
(DBS2), and a pattern of small insertions and deletions (ID3). In the
standard workflow, each of these modalities is deconvoluted separately,
and the three patterns are therefore reported as three unrelated
signatures in three unrelated results.

The `motet` function estimates the mutational process itself. Each
process has one signature in every modality, a single activity in each
sample, and a set of proportions that describe how its mutations are
divided between the modalities. Tobacco smoke is therefore estimated as
one process with an SBS96 signature, a DBS78 signature and an IND83
signature, instead of three signatures that have to be matched up
afterward. The model is described in [Sun et
al. (2026)](https://doi.org/10.64898/2026.11.12.765471).

The *[musicatk](https://bioconductor.org/packages/3.23/musicatk)*
package contains a second multimodal model, which is fit by the `motive`
function. MOTIVE estimates a separate set of signatures within each
modality, as in the standard workflow, and additionally estimates the
correlation between the exposures of every pair of signatures. The two
models answer different questions, and the final section of this
tutorial describes when each one is appropriate. For an introduction to
the rest of the package, see the [console
tutorial](https://campbio.github.io/musicatk/articles/tutorial_tcga_cnsl.md),
and for MOTIVE, see the [MOTIVE
tutorial](https://campbio.github.io/musicatk/articles/tutorial_motive.md).

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`musicatk`](https://campbio.github.io/musicatk/)`)`

## Importing mutational data

The data for this tutorial are masked somatic mutations from the lung
adenocarcinoma (TCGA-LUAD) and lung squamous cell carcinoma (TCGA-LUSC)
projects of TCGA. These data will be retrieved from the Genomic Data
Commons using the `GDCquery` function from the
*[TCGAbiolinks](https://bioconductor.org/packages/3.23/TCGAbiolinks)*
package. Note that the files are downloaded in chunks by setting the
`files.per.chunk` parameter, as the GDC will occasionally return a
corrupt archive when all of the files for a project are requested at
once.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`TCGAbiolinks`](https://github.com/BioinformaticsFMRP/TCGAbiolinks)`)`\
\
`# Find the masked somatic mutation files of both lung projects`\
`query`` ``<-`` `[`GDCquery`](https://rdrr.io/pkg/TCGAbiolinks/man/GDCquery.html)`(`\
`  project ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"TCGA-LUAD"``, ``"TCGA-LUSC"``)``,`\
`  data.category ``=`` ``"Simple Nucleotide Variation"``,`\
`  data.type ``=`` ``"Masked Somatic Mutation"``,`\
`  workflow.type ``=`` ``"Aliquot Ensemble Somatic Variant Merging and Masking"``,`\
`  experimental.strategy ``=`` ``"WXS"``,`\
`  data.format ``=`` ``"maf"`\
`)`\
\
`# Download the files and read them into a single table`\
[`GDCdownload`](https://rdrr.io/pkg/TCGAbiolinks/man/GDCdownload.html)`(``query``, files.per.chunk ``=`` ``100``)`\
`maf`` ``<-`` `[`GDCprepare`](https://rdrr.io/pkg/TCGAbiolinks/man/GDCprepare.html)`(``query``)`\
\
`# Extract the variants from the table`\
`variants`` ``<-`` `[`extract_variants_from_matrix`](https://campbio.github.io/musicatk/reference/extract_variants_from_matrix.md)`(``maf``)`

This tutorial uses the same curated set of 100 samples as the MOTIVE
tutorial, in which several mutational processes are clearly active and
in which each of those processes is expected to produce mutations in
more than one modality. The set contains the tumors with the highest
levels of mismatch repair deficiency, the tumors with the highest levels
of ultraviolet light damage, and smoking-related tumors with high
numbers of mutations. The list of samples is included with musicatk and
the script that was used to select them is
`inst/script/tcga_lung_100.R`.

\
`# Read the list of samples that is included with musicatk`\
`sample_file`` ``<-`` `[`system.file`](https://rdrr.io/r/base/system.file.html)`(``"extdata"``, ``"tcga_lung_100.txt"``,`\
`  package ``=`` ``"musicatk"`\
`)`\
`selected`` ``<-`` `[`read.table`](https://rdrr.io/r/utils/read.table.html)`(``sample_file``, header ``=`` ``TRUE``)``$``sample`\
\
`# Keep the variants that belong to those samples`\
`variants`` ``<-`` ``variants``[``variants``$``sample`` `[`%in%`](https://rdrr.io/pkg/BiocGenerics/man/match.html)` ``selected``, ``]`

These tumors were aligned to the hg38 genome build, so that build must
be selected before the `musica` object can be created.

\
`# Select the genome that the variants were called against`\
`g`` ``<-`` `[`select_genome`](https://campbio.github.io/musicatk/reference/select_genome.md)`(``"hg38"``)`\
\
`# Create the musica object that holds the variants`\
`musica`` ``<-`` `[`create_musica_from_variants`](https://campbio.github.io/musicatk/reference/create_musica_from_variants.md)`(``variants``, ``g``)`

## Creating mutation count tables

A count table must be created for each modality that will be included in
the model. The `build_standard_table` function creates one table at a
time and adds it to the `musica` object:

\
`# Single base substitutions in their trinucleotide context`\
[`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md)`(``musica``, ``g``, ``"SBS96"``)`\
\
`# Double base substitutions`\
[`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md)`(``musica``, ``g``, ``"DBS78"``)`\
\
`# Small insertions and deletions`\
[`build_standard_table`](https://campbio.github.io/musicatk/reference/build_standard_table.md)`(``musica``, ``g``, ``"IND83"``)`

## Fitting the model

The names of the count tables are supplied to the `modality` parameter
of the `motet` function and the number of processes to estimate is
supplied to the `num_processes` parameter. Unlike `motive`, which
estimates a number of signatures within each modality, `motet` estimates
a single set of processes that is shared by all of the modalities, so
only one number is required.

\
`# Fit the three modalities jointly`\
`musica`` ``<-`` `[`motet`](https://campbio.github.io/musicatk/reference/motet.md)`(``musica``,`\
`  modality ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"SBS96"``, ``"DBS78"``, ``"IND83"``)``,`\
`  num_processes ``=`` ``6``,`\
`  cores ``=`` ``1`\
`)`\
`#> Warning: There were 8 transitions after warmup that exceeded the maximum treedepth. Increase max_treedepth above 10. See`\
`#> https://mc-stan.org/misc/warnings.html#maximum-treedepth-exceeded`\
`#> Warning: 4 divergent transitions in the kept chains. Consider raising`\
`#> control$adapt_delta.`

The `num_processes` parameter can be set somewhat higher than the number
of processes that are expected to be present. The model does not shrink
the processes that are not needed to zero, but those that account for
little of any modality are removed after the model has been fit, which
is described in the section on pruning below. Note that this parameter
should still be chosen with care rather than set as high as possible. A
model with far more processes than the data contain will divide a real
process into several near-duplicates instead of leaving the extra
processes empty, and pruning narrows this problem without curing it. Six
processes were used here because larger numbers divided the
smoking-related process into two or three parts in these samples.

The `cores` parameter sets the number of sampling chains that are run at
the same time, and is set to one here so that the code will run on any
machine. Fitting is by far the slowest step of this tutorial, so on a
machine with several cores it is worth raising `cores` to the number of
chains, which will reduce the run time considerably.

By default, the activities of each sample are modeled relative to the
total number of mutations in that sample, which is referred to as the
offset. The average activity of a process is then the proportion of a
sample’s mutations that it accounts for rather than a number of
mutations, and the average activities of all processes sum to
approximately one. This prevents the samples with the highest mutational
burden from dominating the fit, and it has consequences for the
interpretation of the correlations that are described in the section on
correlations below. The stored activities and exposures are numbers of
mutations in either case.

Each model is stored under an ID, which is the name that the plotting
and comparison functions use to refer to it. When an ID is not supplied,
`motet` derives one from the number of processes. The `model_ids`
function can be used to list the models that an object contains:

\
`# The models that have been stored for the SBS96 modality`\
[`model_ids`](https://campbio.github.io/musicatk/reference/model_ids.md)`(``musica``, ``"result"``, ``"SBS96"``)`\
`#> [1] "motet_6"`\
\
`# This tutorial uses the model that was just fitted`\
`model`` ``<-`` ``"motet_6"`

## Assessing convergence

The parameters of the model are estimated by sampling, and several
independent chains are run. The order in which the processes are
numbered is not fixed by the model, so two chains may estimate the same
processes in a different order. These are matched to one another by
`motet`, the chains are then ranked, and by default the single best
chain is retained. The `plot_diagnostics` function can be used to
examine the chains before any of the results are interpreted:

\
[`plot_diagnostics`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md)`(``musica``, ``model``, type ``=`` ``"chains"``)`

![Summary of each MOTET
chain](tutorial_motet-figures/diagnostics_chains-1.png)

The chain that was retained is indicated in the legend. The top two
panels show how well each chain fit the data, and the bottom two panels
show the diagnostics that indicate a problem with the sampling. The
split R-hat, which is described below, is calculated for every parameter
within a chain, and the 99th percentile of these values should fall
below the dashed threshold. The number of divergent transitions should
be zero or close to zero. The chains that were not retained are still
informative, because several chains that arrive at similar estimates
indicate that the fit is reproducible.

Note that Stan reported a small number of divergent transitions and
treedepth warnings for this fit, which are printed above. A handful of
divergent transitions out of several thousand draws, in a model whose
R-hat values are well below the threshold, is common and is usually not
worth acting on. Setting
`control = list(adapt_delta = 0.95, max_treedepth = 12)` makes the
sampler take smaller and longer steps and can be used to check whether
they clear.

The log posterior density of each iteration can be displayed by setting
`type = "trace"`. A chain that has converged will fluctuate around a
single level without drifting, as all four chains do here. Only the
draws that were kept are shown; the warmup iterations, during which the
log posterior rises steeply, can be added by setting `warmup = TRUE`:

\
[`plot_diagnostics`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md)`(``musica``, ``model``, type ``=`` ``"trace"``)`

![Log posterior trace of each
chain](tutorial_motet-figures/diagnostics_trace-1.png)

Diagnostics for the individual parameters can be displayed by setting
`type = "parameters"`. Two quantities are shown for each parameter:

- **Split R-hat** compares the variance of the draws between several
  segments of the chains to the variance within them. A value near one
  indicates that the segments agree with one another and that the chain
  has converged, while a larger value indicates that it has not. Values
  below 1.05 are generally considered acceptable.
- **Effective sample size (ESS)** is the number of independent draws
  that the chain is worth, which is smaller than the number of
  iterations because consecutive draws are correlated. The bulk ESS
  describes the center of the distribution of a parameter and the tail
  ESS describes its extremes, which matter for the credible intervals.

Both are described in more detail in the [Stan reference
manual](https://mc-stan.org/docs/reference-manual/analysis.html) and in
[Vehtari et al. (2021)](https://doi.org/10.1214/20-BA1221), which
introduced the versions of these statistics that are used here. A small
number of parameters with a low effective sample size is common, whereas
an entire group of parameters with low values would indicate a problem:

\
[`plot_diagnostics`](https://campbio.github.io/musicatk/reference/plot_diagnostics.md)`(``musica``, ``model``, type ``=`` ``"parameters"``)`

![R-hat and effective sample size by parameter
group](tutorial_motet-figures/diagnostics_parameters-1.png)

## Pruning

Every process is estimated in every modality, including the modalities
that it has nothing to do with. A process that is produced by
ultraviolet light, for instance, will still be given an IND83 signature,
which will be estimated almost entirely from the prior because no indels
support it. After the model has been fit, `motet` therefore determines
which modalities each process contributes to, and keeps the process only
in those modalities. A process that contributes to none of them is
dropped from the model entirely.

The decision is made from the exposures, and the table that records it
is returned by the `diagnostics` function. The joint portion of a
multimodal model is retrieved with `get_multimodal`:

\
`# The joint portion of the model`\
`joint`` ``<-`` `[`get_multimodal`](https://campbio.github.io/musicatk/reference/get_multimodal.md)`(``musica``, ``"result"``, ``model``)`\
\
`# How each process fared in each modality`\
[`diagnostics`](https://campbio.github.io/musicatk/reference/diagnostics.md)`(``joint``)``$``pruning``[``, `[`c`](https://rdrr.io/r/base/c.html)`(`\
`  ``"label"``, ``"modality"``, ``"mean_share"``, ``"peak_share"``, ``"peak_samples"``, ``"kept"`\
`)``]`\
`#>    label modality  mean_share peak_share peak_samples  kept`\
`#> 1    MP1    SBS96 0.041619312  0.3461321            4  TRUE`\
`#> 2    MP1    DBS78 0.015268345  0.0000000            0 FALSE`\
`#> 3    MP1    IND83 0.038856603  0.0000000            0 FALSE`\
`#> 4    MP2    SBS96 0.092675851  0.4652334            2  TRUE`\
`#> 5    MP2    DBS78 0.015158594  0.0000000            0 FALSE`\
`#> 6    MP2    IND83 0.103749113  0.2520550            0  TRUE`\
`#> 7    MP3    SBS96 0.038894985  0.9688378            3  TRUE`\
`#> 8    MP3    DBS78 0.066025900  0.9919400            3  TRUE`\
`#> 9    MP3    IND83 0.014587253  0.0000000            0 FALSE`\
`#> 10   MP4    SBS96 0.128336254  0.3735975            5  TRUE`\
`#> 11   MP4    DBS78 0.042063216  0.0000000            0 FALSE`\
`#> 12   MP4    IND83 0.032371736  0.0000000            0 FALSE`\
`#> 13   MP5    SBS96 0.036697966  0.8841875            3  TRUE`\
`#> 14   MP5    DBS78 0.008900602  0.0000000            0 FALSE`\
`#> 15   MP5    IND83 0.106765452  0.9834209            6  TRUE`\
`#> 16   MP6    SBS96 0.661775634  0.8760094           93  TRUE`\
`#> 17   MP6    DBS78 0.852583343  0.9655989           72  TRUE`\
`#> 18   MP6    IND83 0.703669843  0.9044201           91  TRUE`

The `mean_share` column is the average proportion of a modality’s
mutations in a sample that the process accounts for, and `peak_share` is
the largest such proportion in any single sample that contains at least
`min_count` mutations of the process. The `peak_samples` column counts
the samples in which the process reaches `peak_contribution`, which is
0.3 by default. A process is kept in a modality when its `mean_share`
reaches `min_contribution`, or when `peak_samples` reaches
`min_samples`, so that a process present at a low level in most samples
and a process confined to a few samples are both retained. Note that a
`peak_share` below `peak_contribution` leaves `peak_samples` at zero, as
it does for MP2 in IND83, which was kept on its mean share alone. The
thresholds are set with the `motet_pruning` function and are documented
on its help page.

In this fit, all six processes were retained, but only 11 of the 18
combinations of process and modality were: 6 in SBS96, 2 in DBS78 and 3
in IND83. This is the usual result for exome data, in which the great
majority of mutations are single base substitutions, and it means that
the DBS78 and IND83 signatures that are shown below belong only to the
processes for which there is evidence in those modalities.

Pruning does not require the model to be fit again. The `motet_reprune`
function applies a different set of thresholds to a model that has
already been fit, which takes seconds rather than minutes, and it can
both remove processes that the model contains and restore processes that
were dropped. Supplying `new_model_id` stores the result alongside the
original model so that the two can be compared:

\
`# Require a larger share of a modality before a process is kept`\
`musica`` ``<-`` `[`motet_reprune`](https://campbio.github.io/musicatk/reference/motet_reprune.md)`(``musica``, ``model``,`\
`  pruning ``=`` `[`motet_pruning`](https://campbio.github.io/musicatk/reference/motet_pruning.md)`(``min_contribution ``=`` ``0.1``, peak_contribution ``=`` ``0.5``)``,`\
`  new_model_id ``=`` ``"motet_6_strict"`\
`)`\
`#> Re-pruned 'motet_6': 5 of 6 fitted processes are stored; dropped MP1; removed from a modality: MP2 in SBS96. See diagnostics()$pruning.`

The remainder of this tutorial uses the original model.

## The signatures of each process

The signatures of each modality are stored as an ordinary musicatk
result, so the standard plotting functions can be used on each of them.
The `plot_signatures` function displays the probability of each mutation
type within each process, and only the processes that were kept in a
modality are shown:

\
[`plot_signatures`](https://campbio.github.io/musicatk/reference/plot_signatures.md)`(``musica``, ``model``, modality ``=`` ``"SBS96"``)`

![The SBS96 signature of each
process](tutorial_motet-figures/signatures_sbs-1.png)

\
[`plot_signatures`](https://campbio.github.io/musicatk/reference/plot_signatures.md)`(``musica``, ``model``, modality ``=`` ``"DBS78"``)`

![The DBS78 signature of each
process](tutorial_motet-figures/signatures_dbs-1.png)

\
[`plot_signatures`](https://campbio.github.io/musicatk/reference/plot_signatures.md)`(``musica``, ``model``, modality ``=`` ``"IND83"``)`

![The IND83 signature of each
process](tutorial_motet-figures/signatures_ind-1.png)

The `compare_cosmic_v3` function can be used to determine which known
signatures these correspond to. Each signature is plotted beside every
COSMIC signature that it is at least `threshold` similar to, and the
similarities are returned. A signature that is not similar to any COSMIC
signature at that threshold will not be displayed.

These are whole-exome data, so the SBS96 signatures are compared against
the COSMIC catalogue that has been normalized to the trinucleotide
frequencies of the exome, which is selected by setting `sample_type` to
`"exome"`:

\
`# The catalogue version is specified so that this tutorial continues to`\
`# compare against the version that the text below was written from`\
`sbs_matches`` ``<-`` `[`compare_cosmic_v3`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)`(``musica``, ``model``, ``"exome"``,`\
`  modality ``=`` ``"SBS96"``, threshold ``=`` ``0.8``, result_rename ``=`` ``"MOTET"``,`\
`  cosmic_version ``=`` ``"3.6"`\
`)`

![The SBS96 signatures beside their COSMIC
matches](tutorial_motet-figures/cosmic_sbs-1.png)

COSMIC publishes exome-normalized signatures for single base
substitutions only, so the double base substitutions and the indels are
compared against the genome catalogues:

\
`dbs_matches`` ``<-`` `[`compare_cosmic_v3`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)`(``musica``, ``model``, ``"genome"``,`\
`  modality ``=`` ``"DBS78"``, threshold ``=`` ``0.8``, result_rename ``=`` ``"MOTET"``,`\
`  cosmic_version ``=`` ``"3.6"`\
`)`

![The DBS78 signatures beside their COSMIC
matches](tutorial_motet-figures/cosmic_dbs-1.png)

\
`ind_matches`` ``<-`` `[`compare_cosmic_v3`](https://campbio.github.io/musicatk/reference/compare_cosmic_v3.md)`(``musica``, ``model``, ``"genome"``,`\
`  modality ``=`` ``"IND83"``, threshold ``=`` ``0.8``, result_rename ``=`` ``"MOTET"``,`\
`  cosmic_version ``=`` ``"3.6"`\
`)`

![The IND83 signatures beside their COSMIC
matches](tutorial_motet-figures/cosmic_ind-1.png)

A process is named `MP` followed by a number, and the same name is used
in every modality, so the SBS96, DBS78 and IND83 signatures that carry
one name are three views of one process. Note that `name_signatures`
renames the signatures of a single modality and is therefore not used in
this tutorial: a process that produced SBS4, DBS2 and ID3 would acquire
three different names, and the plots of the joint model would continue
to use the original one.

The three signatures of each process are summarized in the table below,
along with the three COSMIC signatures that each one is most similar to.
The average activity of each process, which is its average proportion of
a sample’s mutations, is shown in the `activity` column:

    #>   process activity SBS96                              
    #> 1 MP1     0.045    SBS10c 0.70, SBS4 0.69, SBS100 0.68
    #> 2 MP2     0.099    SBS26 0.87, SBS12 0.81, SBS108 0.78
    #> 3 MP3     0.025    SBS7b 0.94, SBS7a 0.92, SBS30 0.82 
    #> 4 MP4     0.134    SBS2 0.73, SBS13 0.68, SBS103 0.56 
    #> 5 MP5     0.032    SBS15 0.97, SBS6 0.92, SBS107 0.88 
    #> 6 MP6     0.723    SBS4 0.97, SBS100 0.97, SBS95 0.89 
    #>   DBS78                             IND83                         
    #> 1 not kept                          not kept                      
    #> 2 not kept                          ID23 0.46, ID5 0.45, ID4 0.43 
    #> 3 DBS1 1.00, DBS11 0.91, DBS19 0.41 not kept                      
    #> 4 not kept                          not kept                      
    #> 5 not kept                          ID2 0.65, ID7 0.58, ID25 0.43 
    #> 6 DBS2 0.99, DBS16 0.22, DBS18 0.20 ID3 0.98, ID15 0.68, ID23 0.57

Three of the processes match well-known etiologies:

**MP6 is the tobacco smoking process.** Its SBS96 signature is similar
to COSMIC SBS4 (0.97), its DBS78 signature to DBS2 (0.99) and its IND83
signature to ID3 (0.98). All three of these COSMIC signatures are
attributed to tobacco smoke, and the model has estimated them as one
process instead of three separate signatures that happen to occur in the
same tumors. This process accounts for an average of 0.72 of the
mutations in a sample, which is more than all of the other processes
combined, as would be expected in a cohort of lung tumors dominated by
smokers.

**MP3 is the ultraviolet light process.** Its SBS96 signature is similar
to SBS7b (0.94) and its DBS78 signature to DBS1 (1.00), both of which
are attributed to ultraviolet light. It was not kept in IND83, which is
consistent with the small number of indels that ultraviolet damage
produces. Tissue in the lung is not exposed to ultraviolet light, so the
few samples that carry this process may be metastases to the lung from a
primary tumor of the skin.

**MP5 is a mismatch repair process.** Its SBS96 signature is similar to
SBS15 (0.97) and its IND83 signature is most similar to ID2 (0.65).
Tumors that are unable to repair mismatches accumulate both the
substitutions and the short insertions and deletions that result from
slippage at repetitive sequences, so these two patterns are expected to
occur together. Note that the similarity to ID2 is moderate rather than
high. A process that is well resolved in one modality may be poorly
resolved in another, and the indel counts are far smaller than the
substitution counts in exome data.

The remaining three processes do not match a single COSMIC signature as
closely, which is why the table above shows the three closest matches
instead of only the best one:

- **MP4** is the activity of the APOBEC family of cytidine deaminases.
  These enzymes deaminate cytosines in a TpC context and produce both
  C\>T and C\>G substitutions there, which the catalogue splits into
  SBS2 and SBS13. This process contains both: 65% of its probability
  falls on C\>T and C\>G mutations at TpC, which is why its similarity
  to SBS2 (0.73) and to SBS13 (0.68) is approximately 0.7 for each
  rather than high for one of them.
- **MP2** is the flat background that most tumors carry, and is best
  described as SBS5 and SBS40 activity. Its signature is comparatively
  flat and enriched in T\>C substitutions, and it is moderately similar
  to both SBS5 (0.71) and SBS40c (0.75), which is the usual result for a
  process of this kind. SBS5 is the clock-like signature that is found
  in most tumor types, and SBS40 was divided in recent releases of the
  catalogue into SBS40a, SBS40b and SBS40c, none of which has an
  established etiology. Note that the closest single match in the table
  above is the mismatch repair signature SBS26 (0.87). That should not
  be read as evidence of mismatch repair, because flat signatures
  resemble one another, and because a process caused by defective
  mismatch repair would be expected to carry the ID1 and ID2 indels that
  result from slippage, which this one does not.
- **MP1** is enriched in C\>A substitutions, and its three closest
  matches, one of which is SBS4 (0.69), are within a few hundredths of
  one another and none of them is high, so the catalogue does not
  identify it. It accounts for little of an average sample (a mean share
  of 0.04 of the SBS96 mutations) but reaches 0.35 in individual tumors,
  which is why pruning kept it. It is best interpreted as a part of the
  smoking-related damage that the model was unable to combine with MP6.

## How each process divides between the modalities

The proportions that describe how a process divides its mutations
between the modalities are stored as `epsilon` and are retrieved from
the joint model with the `other_parameters` function. The rows sum to
one:

\
`# The proportion of each process in each modality`\
`epsilon`` ``<-`` `[`other_parameters`](https://campbio.github.io/musicatk/reference/other_parameters.md)`(``joint``)``$``epsilon`\
[`round`](https://rdrr.io/r/base/Round.html)`(``epsilon``, ``3``)`\
`#>     SBS96 DBS78 IND83`\
`#> MP1 0.966 0.006 0.028`\
`#> MP2 0.963 0.002 0.035`\
`#> MP3 0.950 0.048 0.002`\
`#> MP4 0.988 0.005 0.007`\
`#> MP5 0.831 0.001 0.167`\
`#> MP6 0.949 0.021 0.030`

Single base substitutions are the great majority of every one of these
proportions, because they are approximately 95% of the mutations in
exome data. A plot in which the three modalities share an axis would
therefore show little, and the comparison worth making is between
processes within a modality. The proportions are drawn below with one
panel per modality and a separate scale in each, together with the
credible interval of each proportion, which is returned by the
`credible_intervals` function. A function for this plot will be added to
musicatk in a future release; for now it can be drawn directly with
*[ggplot2](https://CRAN.R-project.org/package=ggplot2)*:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`ggplot2`](https://ggplot2.tidyverse.org)`)`\
\
`# Convert the proportions and their credible intervals into one row per`\
`# process and modality. Modality is a factor so that the panels follow the`\
`# order of the modalities in the model instead of the alphabet.`\
`interval`` ``<-`` `[`credible_intervals`](https://campbio.github.io/musicatk/reference/credible_intervals.md)`(``joint``)``$``epsilon`\
`split`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  Process ``=`` `[`rownames`](https://rdrr.io/pkg/BiocGenerics/man/row_colnames.html)`(``epsilon``)``[`[`row`](https://rdrr.io/r/base/row.html)`(``epsilon``)``]``,`\
`  Modality ``=`` `[`factor`](https://rdrr.io/r/base/factor.html)`(`[`colnames`](https://rdrr.io/pkg/BiocGenerics/man/row_colnames.html)`(``epsilon``)``[`[`col`](https://rdrr.io/r/base/col.html)`(``epsilon``)``]``,`\
`                    levels ``=`` `[`colnames`](https://rdrr.io/pkg/BiocGenerics/man/row_colnames.html)`(``epsilon``)``)``,`\
`  Proportion ``=`` `[`as.vector`](https://rdrr.io/pkg/BiocGenerics/man/as.vector.html)`(``epsilon``)``,`\
`  Lower ``=`` `[`as.vector`](https://rdrr.io/pkg/BiocGenerics/man/as.vector.html)`(``interval``$``lower``)``,`\
`  Upper ``=`` `[`as.vector`](https://rdrr.io/pkg/BiocGenerics/man/as.vector.html)`(``interval``$``upper``)`\
`)`\
\
[`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)`(``split``, `[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``x ``=`` ``Process``, y ``=`` ``Proportion``)``)`` ``+`\
`  `[`geom_col`](https://ggplot2.tidyverse.org/reference/geom_bar.html)`(``fill ``=`` ``"steelblue"``)`` ``+`\
`  `[`geom_errorbar`](https://ggplot2.tidyverse.org/reference/geom_linerange.html)`(`[`aes`](https://ggplot2.tidyverse.org/reference/aes.html)`(``ymin ``=`` ``Lower``, ymax ``=`` ``Upper``)``, width ``=`` ``0.3``)`` ``+`\
`  `[`facet_wrap`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)`(``~``Modality``, scales ``=`` ``"free_y"``)`` ``+`\
`  `[`theme_bw`](https://ggplot2.tidyverse.org/reference/ggtheme.html)`(``)`

![The proportion of each process in each modality, one panel per
modality](tutorial_motet-figures/epsilon_plot-1.png)

Note that each panel has its own scale. The mismatch repair process MP5
devotes 0.17 of its mutations to indels, several times the proportion of
any other process, and the ultraviolet process MP3 devotes 0.05 of its
mutations to double base substitutions, the largest proportion in that
modality. These proportions are estimated for every modality, including
those in which the process was pruned, so they should be read together
with the pruning table above.

## Activities and exposures

The exposures are the estimated number of mutations that each process
contributed to each sample in a given modality, and they are the product
of the activity of the process in that sample and its proportion in that
modality. They can be displayed for each modality with the
`plot_exposures` function:

\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``model``, modality ``=`` ``"SBS96"``)`

![SBS96 exposures of each
sample](tutorial_motet-figures/exposures_sbs-1.png)

\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``model``, modality ``=`` ``"DBS78"``)`

![DBS78 exposures of each
sample](tutorial_motet-figures/exposures_dbs-1.png)

\
[`plot_exposures`](https://campbio.github.io/musicatk/reference/plot_exposures.md)`(``musica``, ``model``, modality ``=`` ``"IND83"``)`

![IND83 exposures of each
sample](tutorial_motet-figures/exposures_ind-1.png)

The average activity of each process across the samples is stored as
`mu`, on the proportion scale because `offset = TRUE`, and is shown
below with its credible interval:

\
`# The average activity of each process`\
`mu`` ``<-`` `[`other_parameters`](https://campbio.github.io/musicatk/reference/other_parameters.md)`(``joint``)``$``mu`\
`mu_interval`` ``<-`` `[`credible_intervals`](https://campbio.github.io/musicatk/reference/credible_intervals.md)`(``joint``)``$``mu`

    #>   process average lower upper
    #> 1     MP1   0.045 0.027 0.071
    #> 2     MP2   0.099 0.078 0.125
    #> 3     MP3   0.025 0.017 0.036
    #> 4     MP4   0.134 0.106 0.171
    #> 5     MP5   0.032 0.021 0.049
    #> 6     MP6   0.723 0.620 0.857

## Correlations between processes

The correlations between the log activities of every pair of processes
are estimated by the model and can be displayed with the
`plot_correlation` function. Because a MOTET process spans the
modalities, the result is a single matrix of processes instead of one
block for each pair of modalities. The matrix is symmetric, and its
diagonal is one by construction, so `triangle = TRUE` draws only the
half below the diagonal:

\
[`plot_correlation`](https://campbio.github.io/musicatk/reference/plot_correlation.md)`(``musica``, ``model``, triangle ``=`` ``TRUE``)`

![Correlation between the activities of every pair of
processes](tutorial_motet-figures/correlation-1.png)

Red indicates that samples with a high activity of one process tend to
have a high activity of the other, while blue indicates the opposite.
The pairs whose credible interval excludes zero are marked with a dot,
and these are the correlations that are supported by the data. The
correlations that are not supported can be shown in grey by setting
`credible_only = TRUE`:

\
[`plot_correlation`](https://campbio.github.io/musicatk/reference/plot_correlation.md)`(``musica``, ``model``, credible_only ``=`` ``TRUE``, triangle ``=`` ``TRUE``)`

![Only the correlations whose credible interval excludes
zero](tutorial_motet-figures/correlation_credible-1.png)

Note that these correlations must be interpreted in light of the offset.
Because each sample’s activities are modeled relative to its total
number of mutations, the correlations are between log shares, and the
shares of a sample sum to approximately one, so a process can take a
larger share only if the others take a smaller one. This pulls the
correlations toward negative values, particularly when the number of
processes is small. A negative correlation in this model is therefore
not by itself evidence that two processes exclude one another, while a
positive correlation, which has to overcome the same pull, is the more
informative of the two. Only the positive correlations are discussed
below.

The pairs of processes with a positive correlation whose credible
interval excludes zero are shown below. The supported negative
correlations are left out for the reason given above:

    #>   first second correlation lower upper
    #> 1   MP4    MP6        0.50  0.29  0.67
    #> 2   MP1    MP6        0.48  0.22  0.69
    #> 3   MP2    MP5        0.46  0.24  0.64
    #> 4   MP2    MP4        0.42  0.21  0.60
    #> 5   MP2    MP6        0.31  0.10  0.54

The strongest correlation in the table is between the APOBEC process MP4
and the smoking process MP6, at 0.50 (0.29 to 0.67). APOBEC activity is
common in lung tumors, and both processes are higher in the samples with
the most mutations, which the offset reduces but does not remove. The
C\>A process MP1, which the catalogue does not identify, is correlated
with MP6 at 0.48 (0.22 to 0.69), which supports reading it as a part of
the same smoking-related damage. The flat process MP2 is correlated with
the mismatch repair process MP5 at 0.46 (0.24 to 0.64); flat mutations
accumulate in every tumor, and the samples here with the most mismatch
repair activity also carry the most of this background. A pair whose
credible interval includes zero is absent from the table and is not
evidence of a relationship.

## Choosing between MOTET and MOTIVE

`motive` estimates a separate set of signatures within each modality,
exactly as the standard workflow does, and adds a correlation between
the exposures of every pair of signatures. The signatures of one
modality are therefore not constrained by the others, and a relationship
between modalities appears as a correlation between two signatures that
remain distinct. This is the appropriate model when the signatures of
each modality are themselves the object of interest, or when it is not
known whether the modalities share any processes at all.

`motet` instead requires each process to have one signature in every
modality and one activity in each sample, and it estimates how the
mutations of the process divide between the modalities. This is a
stronger assumption. When it holds, the answer is more direct: tobacco
smoking was estimated here as one process carrying an SBS4-like, a
DBS2-like and an ID3-like signature. The assumption also makes the model
more sensitive to the number of processes requested, because a process
whose modalities do not in fact scale together will be divided into
parts, which is what happened in these samples when more than six
processes were requested. Fitting both models to the same data is a
reasonable approach, and the [MOTIVE
tutorial](https://campbio.github.io/musicatk/articles/tutorial_motive.md)
analyzes the same 100 samples.

## Session Information

Click to view the session information

\
[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`\
`#> R version 4.6.1 (2026-06-24)`\
`#> Platform: aarch64-apple-darwin23`\
`#> Running under: macOS Sequoia 15.6`\
`#> `\
`#> Matrix products: default`\
`#> BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib `\
`#> LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1`\
`#> `\
`#> locale:`\
`#> [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8`\
`#> `\
`#> time zone: America/Indiana/Indianapolis`\
`#> tzcode source: internal`\
`#> `\
`#> attached base packages:`\
`#> [1] stats     graphics  grDevices utils     datasets  methods   base     `\
`#> `\
`#> other attached packages:`\
`#>  [1] ggplot2_4.0.3       TCGAbiolinks_2.40.0 musicatk_2.7.47    `\
`#>  [4] NMF_0.28            Biobase_2.72.0      BiocGenerics_0.58.1`\
`#>  [7] generics_0.1.4      cluster_2.1.8.2     rngtools_1.5.2     `\
`#> [10] registry_0.5-1     `\
`#> `\
`#> loaded via a namespace (and not attached):`\
`#>   [1] later_1.4.8                             `\
`#>   [2] BiocIO_1.22.0                           `\
`#>   [3] bitops_1.1-0                            `\
`#>   [4] filelock_1.0.3                          `\
`#>   [5] matrixTests_0.2.3.1                     `\
`#>   [6] tibble_3.3.1                            `\
`#>   [7] XML_3.99-0.24                           `\
`#>   [8] lifecycle_1.0.5                         `\
`#>   [9] httr2_1.3.0                             `\
`#>  [10] rstatix_1.1.0                           `\
`#>  [11] doParallel_1.0.17                       `\
`#>  [12] StanHeaders_2.39.1                      `\
`#>  [13] processx_3.9.0                          `\
`#>  [14] lattice_0.22-9                          `\
`#>  [15] vroom_1.7.1                             `\
`#>  [16] MASS_7.3-65                             `\
`#>  [17] backports_1.5.1                         `\
`#>  [18] magrittr_2.0.5                          `\
`#>  [19] rmarkdown_2.32                          `\
`#>  [20] yaml_2.3.12                             `\
`#>  [21] BSgenome.Hsapiens.UCSC.hg38_1.4.5       `\
`#>  [22] otel_0.2.0                              `\
`#>  [23] pkgbuild_1.4.8                          `\
`#>  [24] cowplot_1.2.0                           `\
`#>  [25] chromote_0.5.1                          `\
`#>  [26] DBI_1.3.0                               `\
`#>  [27] RColorBrewer_1.1-3                      `\
`#>  [28] abind_1.4-8                             `\
`#>  [29] rvest_1.0.5                             `\
`#>  [30] GenomicRanges_1.64.0                    `\
`#>  [31] purrr_1.2.2                             `\
`#>  [32] RCurl_1.98-1.20                         `\
`#>  [33] lsei_1.3-1                              `\
`#>  [34] tensorA_0.36.2.1                        `\
`#>  [35] VariantAnnotation_1.58.0                `\
`#>  [36] circlize_0.4.18                         `\
`#>  [37] IRanges_2.46.0                          `\
`#>  [38] S4Vectors_0.50.3                        `\
`#>  [39] inline_0.3.21                           `\
`#>  [40] BiocStyle_2.40.0                        `\
`#>  [41] codetools_0.2-20                        `\
`#>  [42] DelayedArray_0.38.2                     `\
`#>  [43] xml2_1.6.0                              `\
`#>  [44] tidyselect_1.2.1                        `\
`#>  [45] shape_1.4.6.1                           `\
`#>  [46] UCSC.utils_1.8.0                        `\
`#>  [47] farver_2.1.2                            `\
`#>  [48] TCGAbiolinksGUI.data_1.32.0             `\
`#>  [49] matrixStats_1.5.0                       `\
`#>  [50] stats4_4.6.1                            `\
`#>  [51] BiocFileCache_3.2.0                     `\
`#>  [52] Seqinfo_1.2.0                           `\
`#>  [53] GenomicAlignments_1.48.0                `\
`#>  [54] jsonlite_2.0.0                          `\
`#>  [55] GetoptLong_1.1.1                        `\
`#>  [56] Formula_1.2-6                           `\
`#>  [57] iterators_1.0.14                        `\
`#>  [58] foreach_1.5.2                           `\
`#>  [59] tools_4.6.1                             `\
`#>  [60] progress_1.2.3                          `\
`#>  [61] TxDb.Hsapiens.UCSC.hg19.knownGene_3.22.1`\
`#>  [62] Rcpp_1.1.2                              `\
`#>  [63] glue_1.8.1                              `\
`#>  [64] gridExtra_2.3.1                         `\
`#>  [65] SparseArray_1.12.3                      `\
`#>  [66] xfun_0.61                               `\
`#>  [67] MatrixGenerics_1.24.0                   `\
`#>  [68] distributional_0.9.0                    `\
`#>  [69] GenomeInfoDb_1.48.0                     `\
`#>  [70] websocket_1.4.4                         `\
`#>  [71] dplyr_1.2.1                             `\
`#>  [72] loo_2.10.1                              `\
`#>  [73] withr_3.0.3                             `\
`#>  [74] BiocManager_1.30.27                     `\
`#>  [75] fastmap_1.2.0                           `\
`#>  [76] digest_0.6.39                           `\
`#>  [77] R6_2.6.1                                `\
`#>  [78] colorspace_2.1-3                        `\
`#>  [79] gtools_3.9.5                            `\
`#>  [80] biomaRt_2.68.0                          `\
`#>  [81] RSQLite_3.53.3                          `\
`#>  [82] cigarillo_1.2.1                         `\
`#>  [83] tidyr_1.3.2                             `\
`#>  [84] data.table_1.18.6.1                     `\
`#>  [85] rtracklayer_1.72.0                      `\
`#>  [86] prettyunits_1.2.0                       `\
`#>  [87] httr_1.4.9                              `\
`#>  [88] S4Arrays_1.12.1                         `\
`#>  [89] pkgconfig_2.0.3                         `\
`#>  [90] gtable_0.3.6                            `\
`#>  [91] blob_1.3.0                              `\
`#>  [92] ComplexHeatmap_2.28.0                   `\
`#>  [93] S7_0.2.2                                `\
`#>  [94] XVector_0.52.0                          `\
`#>  [95] htmltools_0.5.9                         `\
`#>  [96] carData_3.0-6                           `\
`#>  [97] clue_0.3-68                             `\
`#>  [98] scales_1.4.0                            `\
`#>  [99] tidyverse_2.0.0                         `\
`#> [100] TxDb.Hsapiens.UCSC.hg38.knownGene_3.22.0`\
`#> [101] png_0.1-9                               `\
`#> [102] posterior_1.7.0                         `\
`#> [103] knitr_1.52                              `\
`#> [104] tzdb_0.5.0                              `\
`#> [105] reshape2_1.4.5                          `\
`#> [106] rjson_0.2.23                            `\
`#> [107] checkmate_2.3.4                         `\
`#> [108] curl_8.0.0                              `\
`#> [109] cachem_1.1.0                            `\
`#> [110] GlobalOptions_0.1.4                     `\
`#> [111] stringr_1.6.0                           `\
`#> [112] parallel_4.6.1                          `\
`#> [113] AnnotationDbi_1.74.0                    `\
`#> [114] restfulr_0.0.17                         `\
`#> [115] pillar_1.11.1                           `\
`#> [116] grid_4.6.1                              `\
`#> [117] vctrs_0.7.3                             `\
`#> [118] promises_1.5.0                          `\
`#> [119] ggpubr_1.0.0                            `\
`#> [120] car_3.1-5                               `\
`#> [121] dbplyr_2.6.0                            `\
`#> [122] evaluate_1.0.5                          `\
`#> [123] readr_2.2.0                             `\
`#> [124] GenomicFeatures_1.64.0                  `\
`#> [125] cli_3.6.6                               `\
`#> [126] compiler_4.6.1                          `\
`#> [127] Rsamtools_2.28.0                        `\
`#> [128] rlang_1.3.0                             `\
`#> [129] crayon_1.5.3                            `\
`#> [130] rstantools_2.7.1                        `\
`#> [131] ggsignif_0.6.4                          `\
`#> [132] labeling_0.4.3                          `\
`#> [133] plyr_1.8.9                              `\
`#> [134] stringi_1.8.9                           `\
`#> [135] rstan_2.32.7                            `\
`#> [136] gridBase_0.4-7                          `\
`#> [137] QuickJSR_1.11.0                         `\
`#> [138] BiocParallel_1.46.0                     `\
`#> [139] Biostrings_2.80.2                       `\
`#> [140] V8_8.2.0                                `\
`#> [141] Matrix_1.7-5                            `\
`#> [142] BSgenome_1.80.0                         `\
`#> [143] hms_1.1.4                               `\
`#> [144] bit64_4.8.6                             `\
`#> [145] KEGGREST_1.52.2                         `\
`#> [146] SummarizedExperiment_1.42.0             `\
`#> [147] broom_1.0.13                            `\
`#> [148] memoise_2.0.1                           `\
`#> [149] RcppParallel_6.2.1                      `\
`#> [150] bit_4.6.0                               `\
`#> [151] downloader_0.4.1`
