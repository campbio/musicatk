# Analysis of mutational signatures with the Shiny graphical user interface (GUI)

## Introduction

A variety of exogenous exposures or endogenous biological processes can
contribute to the overall mutational load observed in human tumors. Many
different mutational patterns, or “mutational signatures”, have been
identified across different tumor types. These signatures can provide a
record of environmental exposure and can give clues about the etiology
of carcinogenesis. The Mutational Signature Comprehensive Analysis
Toolkit (musicatk) contains a complete end-to-end workflow for
characterization of mutational signatures in a cohort of samples.
musicatk has utilities for extracting variants from a variety of file
formats, multiple methods for discovery of novel signatures or
prediction of pre-existing signatures, and many types of downstream
visualizations for exploratory analysis. This package has the ability to
parse and combine multiple motif classes in the mutational signature
discovery or prediction processes. Mutation motifs include single base
substitutions (SBS), double base substitutions (DBS), insertions (INS)
and deletions (DEL). To start the app on your local machine, open
RStudio or R in the terminal and type the following in the console:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`musicatk`](https://campbio.github.io/musicatk/)`)`\
[`musicatk`](https://campbio.github.io/musicatk/reference/musicatk.md)`(``)`

## Importing mutational data

Users can upload their datasets through 1 of 3 different methods. -
“Import variants from files” - upload MAF and VCF files containing the
variant data. - “Import variants from TCGA” - easily import all open
access TCGA tumor datasets. - “Import previously generated musica
objects” - upload existing musica objects.\

### Import variants from files

In order to discover or predict mutational signatures, we must first set
up our musica object by 1) extracting variants from files or objects
such as VCFs and MAFs, 2) selecting the appropriate reference genome 3)
creating a musica object, 4) adding sample-level annotations, and 5)
building a count tables for our variants of interest. Variants stored in
VCF or MAF files can be selected from your computation using the
‘browse’ button under the ‘Select Files’ label.

![screenshot of import tab](articles/ui_screenshots/import.jpg)\

Clicking the ‘Add Samples’ button will add the files to the list of
samples to be imported. The delete and undo button next to the file can
be pressed to remove it or revert the change respectively. After adding
the files, the ‘Import’ button can be clicked to start the importing
process.

![screenshot of added files](articles/ui_screenshots/import1.jpg)\

Once the process is completed, a notification in the bottom right will
appear. A variants table from the uploaded files will also appear which
can be downloaded by pressing the ‘Download Variants’ button.

![screenshot of variants table from uploaded
files](articles/ui_screenshots/import2.jpg)\

### Import TCGA Datasets

This tab allows for selection of single or multiple datasets generated
in The Cancer Genome Atlas (TCGA). The original TCGA page for the tumor
name list can be referred to by selecting the ‘Full Tumor List’ link on
the top. Once the desired datasets have been selected, the ‘Import’
button at the bottom can be clicked to download the TCGA data. It may
take some time to download and process all of the selected datasets.
Once finished, a completion notification will appear at the bottom
right.

![screenshot of TCGA import tab](articles/ui_screenshots/TCGA.jpg)\

### Import previously generated musica objects

This tab can be used to import a user’s previously generated musica
variant object in .rda or .rds format. The browse button can be selected
for selecting files. Once selected, a bar saying file upload is
completed will appear. Once finished, a notification message in the
bottom right will appear along with a table of variants. If a musica
variant object was uploaded then the users can skip the Create Musica
tab and move to the build tables tab directly.

![screenshot of import musica
tab](articles/ui_screenshots/upload_musica.jpg)\

## Creating a musica object

In this tab users can process variants and create a musica variant
object which can be used for discovery of signatures or prediction of
exposures. The reference genome can be selected from the drop down menu
labeled “Choose Genome” that matches the genome build of the variants
and the ‘Create Musica Object’ button can then be clicked. Once it’s
done, a completion notification message at the bottom right and a
variant summary table will appear. The musica object can be downloaded
by clicking the ‘Download Musica Object’ button and re-uploaded to save
time in subsequent sessions.

![screenshot of create musica object
tab](articles/ui_screenshots/create_musica.jpg)\
![screenshot of variant summary
table](articles/ui_screenshots/create_musica1.jpg)\

## Importing sample annotations

Sample annotations can be used to store information about each sample
such as tumor type or treatment status. They are optional and can be
used in downstream plotting functions such as
[*plot_exposures*](https://campbio.github.io/docs/reference/plot_exposures.md)
or [*plot_umap*](https://campbio.github.io/docs/reference/plot_umap.md)
to group or color samples by a particular annotation.

![screenshot of adding
annotations](articles/ui_screenshots/AnnotationsTab.jpg)\

Annotations are sample-level variables such as Tumor Type or Age. These
can be provided in a character delimited text file which must include a
column containing the sample IDs.

![screenshot of example
annotations](articles/ui_screenshots/annotation_file.jpg)\

The sample IDs must match the sample names in the musica object. NA
values will be given to any samples not present in the annotation file.

![screenshot of annotation file upload
complete](articles/ui_screenshots/AnnotationOptions.jpg)\
After selecting the correct delimiter, a data table will appear below to
show the annotations that will be added to the musica object. If your
annotation file does not contain a header, unselect the “Header” radio
button. Choose the column that contains the sample names from the
“Sample Name Columns” dropdown and then click “Add Annotation”.

![screenshot of data table containing
annotations](articles/ui_screenshots/AnnotationTable.jpg)\

## Creating mutation count tables

### Create standard tables

The “Build Tables” tab generates count tables for different mutation
schemas. These schemas are the input to the mutational signature
discovery and prediction functions. To build the count tables, the user
must select 1 of the 5 standard motifs in the “Select Count Table”
dropdown.

\

SBS96 - Motifs are the six possible single base pair mutation types
times the four possibilities each for upstream and downstream context
bases (464 = 96 motifs)\
SBS192_Trans - Motifs are an extension of SBS96 multiplied by the
transcriptional strand (transcribed/untranscribed), can be specified
with “Transcript_Strand”.\
SBS192_Rep - Motifs are an extension of SBS96 multiplied by the
replication strand (leading/lagging), can be specified with
“Replication_Strand”.\
DBS - Motifs are the 78 possible double-base-pair substitutions.\
INDEL - Motifs are 83 categories intended to capture different
categories of indels based on base-pair change, repeats, or
microhomology, insertion or deletion, and length.

\

In addition to selecting a motif, the user must also provide the
reference genome.

![screenshot of build tables tab](articles/ui_screenshots/TableTab.jpg)\

### Combine tables

Any two or more tables can be combined into a new table. The option to
build a combined table will only appear after the second table has been
created.

\<img src=“vignettes/ui_screenshots/combine-table.alt =”screenshot of
combining tables” jpg” style=“border: 1px solid rgba(0,0,0,0.2)”\>\

## Estimating signatures and exposures

The user has the option of discovering novel signatures and exposures,
or using previously discovered signatures to predict exposures. To
discover signatures use the “Discover” tab. To predict signature
exposures, use the “Predict” tab.

### Discovery of signatures and exposures

Mutational signatures and exposures are discovered using a Latent
Dirichlet Allocation (LDA) or a Non-Negative Matrix Factorization (NMF)
algorithms. These algorithms will deconvolute the mutation count matrix
into two matrices: 1) a “signature” matrix containing the probability of
each mutation type in each sample and 2) an “exposure” matrix containing
the estimated counts for each signature in each sample. Select a
modality, algorithm, number of signatures, and specify the name of the
result list and model to store the results and then click “Discover
signatures”.

![screenshot of discover tab](articles/ui_screenshots/DiscoverTab.jpg)\

### Predicting exposures from existing signatures

Exposures for samples can be predicted using an existing set of
signatures stored in a result model object. Algorithms available for
prediction include “lda” and “decompTumor2Sig”.

![screenshot of predict tab](articles/ui_screenshots/PredictTab.jpg)\

The “Signatures to Predict” dropdown contains all the signatures in the
result object selected from the “Result to Predict” dropdown. You can
search this dropdown and select multiple signatures. In our example we
use the “lda” algorithm to predict exposures of 6 Cosmic signatures.

![screenshot of signatures to predict
options](articles/ui_screenshots/PredictDropdown.jpg)\

## Visualization of results

The data visualization tab can be used to generate customized plots for
signatures and exposures. Plots will be made interactive if the “plotly”
option is selected.

### Plot signatures

Bar plots can be used to display the probability of each type of
mutation within each signature.

![screenshot of signature section of data visualization
tab](articles/ui_screenshots/visual_sig.jpg)\

Previously, 8 single-base signatures were identified from a cohort of
lung adenocarcinoma, lung squamous cell carcinoma, and skin cutaneous
melanoma samples from TCGA. By default, signatures are named by numbers,
but an option of renaming signatures is provided if you want to rename
them according to their possible etiology (e.g. Smoking) or closest
correlation to COSMIC (e.g. SBS4).

![screenshot of plotted
signatures](articles/ui_screenshots/sig_plot.jpg)\

### Plot exposures

Bar plots, box plots, violin plots and scatter plots can be used to
visualize the exposure levels of each signature in each sample.

![screenshot of exposure section of data visualization
tab](articles/ui_screenshots/visual_exp.jpg)\

By default, a stacked bar plot sorted by the total number of mutations
is used. Each stacked bar shows the proportion of exposure of each
signature.

![screenshot of plotted
exposures](articles/ui_screenshots/exp_plot1.jpg)\

The stacked bar plot can be ordered by signatures. If Signatures is
selected in the Sort By option, a bucket list will show up to allow you
select the signatures you want to use by dragging them from the left box
to the right box. Users can also set a limit on the number of samples to
display.

![screenshot of sorting options](articles/ui_screenshots/sorting.jpg)\

This stacked bar plot is now ordered by the exposure of signature 1 and
only the top 400 samples were included here.

![screenshot of sorted predicted
exposures](articles/ui_screenshots/exp_plot2.jpg)\

Box plot and violin plot can be used to visualize the distribution of
exposures or compare exposures between different groups of samples.

![screenshot of settings](articles/ui_screenshots/exp_box_setting1.jpg)\

By default, a box plot of exposure for each signature will be shown.

![screenshot of boxplot of
exposures](articles/ui_screenshots/exp_plot3.jpg)\

If an annotation file is provided, then you can visually compare the
exposure of signatures among different groups.

![screenshot of settings](articles/ui_screenshots/exp_box_setting2.jpg)\

In this box plot, exposures of each signature were grouped by tumor
types. We can find that signatures 1 and 5 had high activities in lung
cancer samples, while signatures 3 and 8 had high activities in skin
cancer samples.

![screenshot of exposures boxplot, grouped by tumor
type](articles/ui_screenshots/exp_plot4.jpg)\

We can also group samples by signatures and then color by tumor types.

![screenshot of settings](articles/ui_screenshots/exp_box_setting3.jpg)\

This plot can be used to visualize and compare the distribution of
exposure levels for signature across an annotation such as tumor type.

![screenshot of exposures boxplot, grouped by
signature](articles/ui_screenshots/exp_plot5.jpg)\

## Downstream analyses

### Compare Signatures

A common analysis is to compare discovered signatures estimated in a
dataset to those generated in other datasets or to those in the [COSMIC
database](https://cancer.sanger.ac.uk/cosmic/signatures). The threshold
acts as a cutoff similarity score and can be any value between 0 and 1.
Results will populate in a downloadable data table.

![screenshot of compare signatures
tab](articles/ui_screenshots/CompareTab.jpg)\

Using the cosine metric with a threshold of 0.8,7 pairs of similar
signatures from COSMIC. Our Signature1 had a high cosine similarity to
Cosmic SBS4 indicating that some of our tumors have been exposed to
cigarette smoke.

![screenshot of comparison
table](articles/ui_screenshots/CompareTable.jpg)\

### Differential analysis of exposures between groups

The “Exposure Differential Analysis” tab is used to run differential
analysis on the signature exposures of annotated samples. There are 3
methods to perform the differential analysis: Wilcoxon Rank Sum Test,
Kruskal-Wallis Rank Sum Test, and a negative binomial regression (glm).

![screenshot of differential analysis
tab](articles/ui_screenshots/DATab.jpg)\

The Wilcoxon Rank Sum Test can be used to directly compare two groups of
samples. Below we display the Wilcoxon Rank Sum Test results between
LUAD and SKCM. Note that LUSC was ignored since it did not have a
specified pair.

![screenshot of differential analysis
settings](articles/ui_screenshots/DAOptions.jpg)\

From our table, we can see several of our signatures are differentially
exposed across tumor types. From our comparison analysis, we can
hypothesize that signature1 may be related to tobacco smoke, and
exposure to tobacco smoke occurs in lung cancers but not skin cancers.

![screenshot of differential analysis
table](articles/ui_screenshots/WilcoxonTable.jpg)\

### Clustering samples based on exposures

The “Clustering” subtab provides several algorithms from the
[factoextra](https://cran.r-project.org/web/packages/factoextra/index.html)
and
[cluster](https://cran.r-project.org/web/packages/cluster/index.html)
packages to cluster samples based on exposure levels. After selecting
the musica result object, it is recommended to use the “Explore Number
of Clusters” box to help find the potential number of clusters in your
data. (Note: gap statistic may take a longer time to calculate.)

![screenshot of clustering tab](articles/ui_screenshots/cluster1.jpg)\

This line plot shows the within cluster sum of squares for each number
of clusters predicted using hierarchical clustering. The “elbow” of the
curve can be used as a starting place for the cluster number.

![screenshot of within cluster sum of squares line
plot](articles/ui_screenshots/wss.jpg)\

The “Clustering” box is where you perform the clustering analysis. In
addition to clustering algorithm, several methods for calculating
dissimilarity matrix, imported from the
[philentropy](https://cran.r-project.org/web/packages/philentropy/index.html)
package, are also provided.

![screenshot of clustering box
settings](articles/ui_screenshots/cluster2.jpg)\

This table is the output of clustering analysis, combined with
annotation.

![screenshot of clustering analysis
output](articles/ui_screenshots/cluster_tbl.jpg)\

In the “Visualization” box, users can make scatter plots to visualize
the clustering results on a UMAP panel. Three types of plots are
provided.

![screenshot of visualization box
settings](articles/ui_screenshots/cluster_visual.jpg)\

If “None” is selected, a single scatter plot will be made with points
colored by cluster label.

![screenshot of scatter plot](articles/ui_screenshots/umap3.jpg)\

If “Signature” is selected, a subplot is made for each combination of
cluster label and signature. Points are colored by the level of the
specific signature.

![screenshot of subplots](articles/ui_screenshots/umap1.jpg)\

If “Annotation” is selected, an additional select box will show up and
let you choose one type of user-supplied annotation of interest. A
subplot is generated for each combination of signature and category in
the annotation. Points are colored by cluster label.

![screenshot of subplots](articles/ui_screenshots/umap2.jpg)\

### Heatmap of exposures

Heatmaps can be used to visualize the relative levels of all signatures
across tumors in a single plot. Select the result object you want to use
for heatmap visualization from the dropdown menu in the start labeled
‘Select Result’. Choose from different settings and press the ‘Plot’
button to visualize the heatmap. Check the ‘Proportional’ option to
normalize the levels of signatures within a sample to sum to one.
Z-score normalization will scale each signature to have a mean of zero
and a standard deviation of one.. You can also show or hide the tumor
and signature names by checking or unchecking the ‘Show column names’
and ‘Show row names’, respectively. If you want to display a subset by
signatures, click the ‘Selected Signatures’ option and select the
signatures to show. You can also select the ‘Samples’ and ‘Annotation’
options to subset by the available samples and annotations.

![screenshot of heatmap tab](articles/ui_screenshots/heatmap.jpg)\
![screenshot of heatmap](articles/ui_screenshots/heatmap1.jpg)\

### Download results

You can download your musica object by using the drop down menu. It will
be saved as .rds files which can be reuploaded back into the app at a
later time. Select the name of the musica object that click the Download
button to save the file to your computer.

![screenshot of download tab](articles/ui_screenshots/download.jpg)\
