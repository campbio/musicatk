# Package index

## Importing and processing

Functions to import, extract, and process variants

- [`extract_variants()`](https://www.camplab.net/musicatk/reference/extract_variants.md)
  : Extract variants from mutliple objects
- [`extract_variants_from_maf()`](https://www.camplab.net/musicatk/reference/extract_variants_from_maf.md)
  : Extract variants from a maf object
- [`extract_variants_from_maf_file()`](https://www.camplab.net/musicatk/reference/extract_variants_from_maf_file.md)
  : Extracts variants from a maf file
- [`extract_variants_from_matrix()`](https://www.camplab.net/musicatk/reference/extract_variants_from_matrix.md)
  : Extract variants from matrix or data.frame like objects
- [`extract_variants_from_vcf()`](https://www.camplab.net/musicatk/reference/extract_variants_from_vcf.md)
  : Extracts variants from a VariantAnnotation VCF object
- [`extract_variants_from_vcf_file()`](https://www.camplab.net/musicatk/reference/extract_variants_from_vcf_file.md)
  : Extracts variants from a vcf file

## musica objects

Functions to create, combine and subset musica objects

- [`select_genome()`](https://www.camplab.net/musicatk/reference/select_genome.md)
  : Helper function to load common human or mouse genomes
- [`supported_genomes()`](https://www.camplab.net/musicatk/reference/supported_genomes.md)
  : Genome builds that can be selected by name
- [`create_musica_from_variants()`](https://www.camplab.net/musicatk/reference/create_musica_from_variants.md)
  : Creates a musica object from a variant table
- [`create_musica_from_counts()`](https://www.camplab.net/musicatk/reference/create_musica_from_counts.md)
  : Creates a musica object from a mutation count table
- [`genome_build()`](https://www.camplab.net/musicatk/reference/genome_build.md)
  [`` `genome_build<-`() ``](https://www.camplab.net/musicatk/reference/genome_build.md)
  [`updateObject(`*`<musica>`*`)`](https://www.camplab.net/musicatk/reference/genome_build.md)
  [`updateObject(`*`<full_benchmark>`*`)`](https://www.camplab.net/musicatk/reference/genome_build.md)
  : Get or set the genome build of each sample
- [`combine_musica()`](https://www.camplab.net/musicatk/reference/combine_musica.md)
  : Combine musica objects
- [`subset_musica_by_annotation()`](https://www.camplab.net/musicatk/reference/subset_musica_by_annotation.md)
  : Creates a new musica object subsetted to only one value of a sample
  annotation
- [`subset_musica_by_counts()`](https://www.camplab.net/musicatk/reference/subset_musica_by_counts.md)
  : Creates a new musica subsetted to only samples with enough variants
- [`subset_variant_by_type()`](https://www.camplab.net/musicatk/reference/subset_variant_by_type.md)
  : Subsets a variant table based on Variant Type
- [`subset_variants_by_samples()`](https://www.camplab.net/musicatk/reference/subset_variants_by_samples.md)
  : Return sample from musica_variant object
- [`variants()`](https://www.camplab.net/musicatk/reference/variants.md)
  [`` `variants<-`() ``](https://www.camplab.net/musicatk/reference/variants.md)
  : Retrieve variants from a musica object

## Creating mutation count tables

Functions to build and combine mutation count tables

- [`build_standard_table()`](https://www.camplab.net/musicatk/reference/build_standard_table.md)
  : Builds count tables using various mutation type schemas
- [`build_custom_table()`](https://www.camplab.net/musicatk/reference/build_custom_table.md)
  : Builds a custom table from specified user variants
- [`add_flank_to_variants()`](https://www.camplab.net/musicatk/reference/add_flank_to_variants.md)
  : Uses a genome object to find context and add it to the variant table
- [`annotate_replication_strand()`](https://www.camplab.net/musicatk/reference/annotate_replication_strand.md)
  : Add replication strand annotation to SBS variants based on bedgraph
  file
- [`annotate_transcript_strand()`](https://www.camplab.net/musicatk/reference/annotate_transcript_strand.md)
  : Add transcript strand annotation to SBS variants (defined in genes
  only)
- [`annotate_variant_length()`](https://www.camplab.net/musicatk/reference/annotate_variant_length.md)
  : Adds an annotation to the input musica's variant table with length
  of each variant
- [`annotate_variant_type()`](https://www.camplab.net/musicatk/reference/annotate_variant_type.md)
  : Annotate variants with variant type ("SBS", "INS", "DEl", "DBS")
- [`combine_count_tables()`](https://www.camplab.net/musicatk/reference/combine_count_tables.md)
  : Combines tables into a single table that can be used for
  discovery/prediction
- [`extract_count_tables()`](https://www.camplab.net/musicatk/reference/extract_count_tables.md)
  : Extract count tables list from a musica object
- [`tables()`](https://www.camplab.net/musicatk/reference/tables.md)
  [`` `tables<-`() ``](https://www.camplab.net/musicatk/reference/tables.md)
  : Retrieve the list of count_tables from a musica object
- [`get_count_table()`](https://www.camplab.net/musicatk/reference/get_count_table.md)
  : Retrieve count_table matrix from count_table object

## Sample annotations

Functions to add and manipulate sample annotations

- [`samp_annot()`](https://www.camplab.net/musicatk/reference/samp_annot.md)
  [`` `samp_annot<-`() ``](https://www.camplab.net/musicatk/reference/samp_annot.md)
  : Get or set sample annotations from a musica object
- [`add_samp_annot()`](https://www.camplab.net/musicatk/reference/add_samp_annot.md)
  : Add sample annotations from a table
- [`sample_names()`](https://www.camplab.net/musicatk/reference/sample_names.md)
  : Retrieve sample names from a musica object
- [`drop_annotation()`](https://www.camplab.net/musicatk/reference/drop_annotation.md)
  : Drops a column from the variant table that the user no longer needs

## K value help

Functions to help determine k value

- [`compare_k_vals()`](https://www.camplab.net/musicatk/reference/compare_k_vals.md)
  : Compare k values
- [`plot_k_comparison()`](https://www.camplab.net/musicatk/reference/plot_k_comparison.md)
  : Plot k comparison

## Discovery and prediction

Functions to identify signatures and exposures from mutation count
tables

- [`discover_signatures()`](https://www.camplab.net/musicatk/reference/discover_signatures.md)
  : Discover mutational signatures
- [`exposures()`](https://www.camplab.net/musicatk/reference/exposures.md)
  [`` `exposures<-`() ``](https://www.camplab.net/musicatk/reference/exposures.md)
  : Retrieve exposures from a result_model, result_collection, or musica
  object
- [`signatures()`](https://www.camplab.net/musicatk/reference/signatures.md)
  [`` `signatures<-`() ``](https://www.camplab.net/musicatk/reference/signatures.md)
  : Retrieve signatures from a result_model, result_collection, or
  musica object
- [`name_signatures()`](https://www.camplab.net/musicatk/reference/name_signatures.md)
  : Rename signatures for a model
- [`auto_predict_grid()`](https://www.camplab.net/musicatk/reference/auto_predict_grid.md)
  : Automatic filtering of signatures for exposure prediction gridded
  across specific annotation
- [`combine_predict_grid()`](https://www.camplab.net/musicatk/reference/combine_predict_grid.md)
  : Combine signatures and exposures of different models. Exposure
  values are zero for samples in an annotation where that signature was
  not predicted
- [`generate_result_grid()`](https://www.camplab.net/musicatk/reference/generate_result_grid.md)
  : Generate result_grid from musica based on annotation and range of k

## Accessing result data in musica objects

Functions to add, extract, and access data within the result_list of a
musica object

- [`add_result()`](https://www.camplab.net/musicatk/reference/add_result.md)
  : Load an external model into a musica object
- [`get_model()`](https://www.camplab.net/musicatk/reference/get_model.md)
  : Retrieve model from a musica or result collection object
- [`get_result_list_entry()`](https://www.camplab.net/musicatk/reference/get_result_list_entry.md)
  : Retrieve result_list entry from a musica object
- [`model_ids()`](https://www.camplab.net/musicatk/reference/model_ids.md)
  : Retrieve the model IDs from a musica or result collection object
- [`get_modality()`](https://www.camplab.net/musicatk/reference/get_modality.md)
  : Retrieve a specific modality entry from a musica or
  result_collection object
- [`result_list()`](https://www.camplab.net/musicatk/reference/result_list.md)
  [`` `result_list<-`() ``](https://www.camplab.net/musicatk/reference/result_list.md)
  : Retrieve result_list from a musica object
- [`hyperparameter()`](https://www.camplab.net/musicatk/reference/hyperparameter.md)
  [`` `hyperparameter<-`() ``](https://www.camplab.net/musicatk/reference/hyperparameter.md)
  : Retrieve hyperparameter from a musica or result_collection object
- [`parameter()`](https://www.camplab.net/musicatk/reference/parameter.md)
  [`` `parameter<-`() ``](https://www.camplab.net/musicatk/reference/parameter.md)
  : Retrieve parameter from a musica or result_collection object
- [`signatures()`](https://www.camplab.net/musicatk/reference/signatures.md)
  [`` `signatures<-`() ``](https://www.camplab.net/musicatk/reference/signatures.md)
  : Retrieve signatures from a result_model, result_collection, or
  musica object
- [`exposures()`](https://www.camplab.net/musicatk/reference/exposures.md)
  [`` `exposures<-`() ``](https://www.camplab.net/musicatk/reference/exposures.md)
  : Retrieve exposures from a result_model, result_collection, or musica
  object
- [`num_signatures()`](https://www.camplab.net/musicatk/reference/num_signatures.md)
  [`` `num_signatures<-`() ``](https://www.camplab.net/musicatk/reference/num_signatures.md)
  : Retrieve num_signatures from a result_model, result_collection, or
  musica object
- [`other_parameters()`](https://www.camplab.net/musicatk/reference/other_parameters.md)
  [`` `other_parameters<-`() ``](https://www.camplab.net/musicatk/reference/other_parameters.md)
  : Retrieve other_parameters from a result_model, result_collection, or
  musica object
- [`credible_intervals()`](https://www.camplab.net/musicatk/reference/credible_intervals.md)
  [`` `credible_intervals<-`() ``](https://www.camplab.net/musicatk/reference/credible_intervals.md)
  : Retrieve credible_intervals from a result_model, result_collection,
  or musica object
- [`metrics()`](https://www.camplab.net/musicatk/reference/metrics.md)
  [`` `metrics<-`() ``](https://www.camplab.net/musicatk/reference/metrics.md)
  : Retrieve metrics from a result_model, result_collection, or musica
  object
- [`model_id()`](https://www.camplab.net/musicatk/reference/model_id.md)
  [`` `model_id<-`() ``](https://www.camplab.net/musicatk/reference/model_id.md)
  : Retrieve model_id from a result_model, result_collection, or musica
  object
- [`modality()`](https://www.camplab.net/musicatk/reference/modality.md)
  [`` `modality<-`() ``](https://www.camplab.net/musicatk/reference/modality.md)
  : Retrieve modality from a result_model, result_collection, or musica
  object

## Multimodal models

Models fitted jointly on several modalities, such as SBS, DBS and indels

- [`multimodal_model-class`](https://www.camplab.net/musicatk/reference/multimodal_model-class.md)
  : Object that contains a model fitted jointly on several modalities
- [`add_multimodal_result()`](https://www.camplab.net/musicatk/reference/add_multimodal_result.md)
  : Add a multimodal model to a musica object
- [`get_multimodal()`](https://www.camplab.net/musicatk/reference/get_multimodal.md)
  : Retrieve a multimodal model from a musica or result_collection
  object
- [`sample_parameters()`](https://www.camplab.net/musicatk/reference/sample_parameters.md)
  : Retrieve the per-sample parameters of a multimodal model
- [`signature_map()`](https://www.camplab.net/musicatk/reference/signature_map.md)
  : Retrieve the signature map of a multimodal model
- [`diagnostics()`](https://www.camplab.net/musicatk/reference/diagnostics.md)
  : Retrieve the fit diagnostics of a multimodal model
- [`fit_settings()`](https://www.camplab.net/musicatk/reference/fit_settings.md)
  : Retrieve the fit settings of a multimodal model
- [`posterior_draws()`](https://www.camplab.net/musicatk/reference/posterior_draws.md)
  : Posterior draws of a multimodal model
- [`motive()`](https://www.camplab.net/musicatk/reference/motive.md) :
  Discover signatures jointly across modalities with MOTIVE
- [`motive_priors()`](https://www.camplab.net/musicatk/reference/motive_priors.md)
  : Set the priors of the MOTIVE model
- [`plot_correlation()`](https://www.camplab.net/musicatk/reference/plot_correlation.md)
  : Plot the correlation between the signatures of a multimodal model
- [`plot_diagnostics()`](https://www.camplab.net/musicatk/reference/plot_diagnostics.md)
  : Plot the fit diagnostics of a multimodal model

## Visualization

Functions to identify signatures and exposures from mutation count
tables

- [`plot_exposures()`](https://www.camplab.net/musicatk/reference/plot_exposures.md)
  : Display sample exposures with bar, box, or violin plots
- [`plot_signatures()`](https://www.camplab.net/musicatk/reference/plot_signatures.md)
  : Plots the mutational signatures
- [`plot_umap()`](https://www.camplab.net/musicatk/reference/plot_umap.md)
  : Plot a UMAP from a musica result
- [`plot_cluster()`](https://www.camplab.net/musicatk/reference/plot_cluster.md)
  : Visualize clustering results
- [`plot_differential_analysis()`](https://www.camplab.net/musicatk/reference/plot_differential_analysis.md)
  : Plot a differential analysis of exposures
- [`plot_heatmap()`](https://www.camplab.net/musicatk/reference/plot_heatmap.md)
  : Plot heatmaps using the exposures matrix
- [`plot_sample_counts()`](https://www.camplab.net/musicatk/reference/plot_sample_counts.md)
  : Plot distribution of sample counts
- [`plot_sample_reconstruction_error()`](https://www.camplab.net/musicatk/reference/plot_sample_reconstruction_error.md)
  : Plot reconstruction error for a sample
- [`predict_exposure()`](https://www.camplab.net/musicatk/reference/predict_exposure.md)
  : Prediction of exposures in new samples using pre-existing signatures

## Downstream analysis

Functions to compare the signatures between two results objects

- [`create_umap()`](https://www.camplab.net/musicatk/reference/create_umap.md)
  : Create a UMAP from a model result
- [`umap()`](https://www.camplab.net/musicatk/reference/umap.md)
  [`` `umap<-`() ``](https://www.camplab.net/musicatk/reference/umap.md)
  : Retrieve umap list from a result_model, result_collection, or musica
  object
- [`cluster_exposure()`](https://www.camplab.net/musicatk/reference/cluster_exposure.md)
  : Perform clustering analysis from a musica result object
- [`k_select()`](https://www.camplab.net/musicatk/reference/k_select.md)
  : Plots for helping decide number of clusters

## Signature comparisons

Functions to compare the signatures between two results objects

- [`compare_cosmic_v2()`](https://www.camplab.net/musicatk/reference/compare_cosmic_v2.md)
  : Compare a result object to COSMIC V2 SBS Signatures (combination
  whole-exome and whole-genome)
- [`compare_cosmic_v3()`](https://www.camplab.net/musicatk/reference/compare_cosmic_v3.md)
  : Compare a result object to COSMIC V3 Signatures; Select exome or
  genome for SBS and only genome for DBS or Indel classes
- [`compare_results()`](https://www.camplab.net/musicatk/reference/compare_results.md)
  : Compare two result files to find similar signatures
- [`exposure_differential_analysis()`](https://www.camplab.net/musicatk/reference/exposure_differential_analysis.md)
  : Compare exposures of annotated samples

## COSMIC signatures

Result objects that contain COSMIC signatures

- [`cosmic_v2_sigs`](https://www.camplab.net/musicatk/reference/cosmic_v2_sigs.md)
  : COSMIC v2 SBS96 Signatures Result Object
- [`cosmic_v3_dbs_sigs`](https://www.camplab.net/musicatk/reference/cosmic_v3_dbs_sigs.md)
  : COSMIC v3.0 DBS Genome Signatures Result Object (GRCh37)
- [`cosmic_v3_indel_sigs`](https://www.camplab.net/musicatk/reference/cosmic_v3_indel_sigs.md)
  : COSMIC v3.0 Indel Genome Signatures Result Object
- [`cosmic_v3_sbs_sigs`](https://www.camplab.net/musicatk/reference/cosmic_v3_sbs_sigs.md)
  : COSMIC v3.0 SBS96 Genome Signatures Result Object (GRCh37)
- [`cosmic_v3_sbs_sigs_exome`](https://www.camplab.net/musicatk/reference/cosmic_v3_sbs_sigs_exome.md)
  : COSMIC v3.0 SBS96 Exome Signatures Result Object (GRCh37)
- [`cosmic_v3_6_sbs_sigs_grch37`](https://www.camplab.net/musicatk/reference/cosmic_v3_6_sbs_sigs_grch37.md)
  : COSMIC v3.6 SBS96 Genome Signatures Result Object (GRCh37)
- [`cosmic_v3_6_sbs_sigs_grch38`](https://www.camplab.net/musicatk/reference/cosmic_v3_6_sbs_sigs_grch38.md)
  : COSMIC v3.6 SBS96 Genome Signatures Result Object (GRCh38)
- [`cosmic_v3_6_sbs_sigs_grch37_exome`](https://www.camplab.net/musicatk/reference/cosmic_v3_6_sbs_sigs_grch37_exome.md)
  : COSMIC v3.6 SBS96 Exome Signatures Result Object (GRCh37)
- [`cosmic_v3_6_sbs_sigs_grch38_exome`](https://www.camplab.net/musicatk/reference/cosmic_v3_6_sbs_sigs_grch38_exome.md)
  : COSMIC v3.6 SBS96 Exome Signatures Result Object (GRCh38)
- [`cosmic_v3_6_dbs_sigs_grch37`](https://www.camplab.net/musicatk/reference/cosmic_v3_6_dbs_sigs_grch37.md)
  : COSMIC v3.6 DBS Genome Signatures Result Object (GRCh37)
- [`cosmic_v3_6_dbs_sigs_grch38`](https://www.camplab.net/musicatk/reference/cosmic_v3_6_dbs_sigs_grch38.md)
  : COSMIC v3.6 DBS Genome Signatures Result Object (GRCh38)
- [`cosmic_v3_6_indel_sigs`](https://www.camplab.net/musicatk/reference/cosmic_v3_6_indel_sigs.md)
  : COSMIC v3.6 Indel Genome Signatures Result Object

## Miscellaneous functions

- [`cosmic_v2_subtype_map()`](https://www.camplab.net/musicatk/reference/cosmic_v2_subtype_map.md)
  : Input a cancer subtype to return a list of related COSMIC signatures

## Benchmarking

Functions to benchmark predicted signatures and exposures against a
ground truth

- [`benchmark()`](https://www.camplab.net/musicatk/reference/benchmark.md)
  : Run the benchmark framework on a prediction
- [`create_benchmark()`](https://www.camplab.net/musicatk/reference/create_benchmark.md)
  : Create a full_benchmark object
- [`predict_and_benchmark()`](https://www.camplab.net/musicatk/reference/predict_and_benchmark.md)
  : Predict and benchmark
- [`benchmark_get_entry()`](https://www.camplab.net/musicatk/reference/benchmark_get_entry.md)
  : Get a single_benchmark object
- [`benchmark_get_prediction()`](https://www.camplab.net/musicatk/reference/benchmark_get_prediction.md)
  : Get a benchmark prediction
- [`benchmark_get_comparison()`](https://www.camplab.net/musicatk/reference/benchmark_get_comparison.md)
  : Get benchmark comparison table
- [`benchmark_plot_comparison()`](https://www.camplab.net/musicatk/reference/benchmark_plot_comparison.md)
  : Plot a signature comparison from a benchmarking analysis
- [`benchmark_plot_signatures()`](https://www.camplab.net/musicatk/reference/benchmark_plot_signatures.md)
  : Plot signatures from a benchmarking analysis
- [`benchmark_plot_exposures()`](https://www.camplab.net/musicatk/reference/benchmark_plot_exposures.md)
  : Plot exposure comparison from a benchmarking analysis
- [`benchmark_plot_composite_exposures()`](https://www.camplab.net/musicatk/reference/benchmark_plot_composite_exposures.md)
  : Plot effect of composite correction
- [`benchmark_plot_duplicate_exposures()`](https://www.camplab.net/musicatk/reference/benchmark_plot_duplicate_exposures.md)
  : Plot effect of duplicate correction

## Accessing benchmark data

Functions to access data within single_benchmark and full_benchmark
objects

- [`indv_benchmarks()`](https://www.camplab.net/musicatk/reference/indv_benchmarks.md)
  [`` `indv_benchmarks<-`() ``](https://www.camplab.net/musicatk/reference/indv_benchmarks.md)
  : Retrieve the indv_benchmarks list from a full_benchmark object
- [`ground_truth()`](https://www.camplab.net/musicatk/reference/ground_truth.md)
  [`` `ground_truth<-`() ``](https://www.camplab.net/musicatk/reference/ground_truth.md)
  : Retrieve the ground_truth from a full_benchmark object
- [`method_id()`](https://www.camplab.net/musicatk/reference/method_id.md)
  [`` `method_id<-`() ``](https://www.camplab.net/musicatk/reference/method_id.md)
  : Retrieve the method id from a single_benchmark object
- [`description()`](https://www.camplab.net/musicatk/reference/description.md)
  [`` `description<-`() ``](https://www.camplab.net/musicatk/reference/description.md)
  : Retrieve the description from a single_benchmark object
- [`threshold()`](https://www.camplab.net/musicatk/reference/threshold.md)
  [`` `threshold<-`() ``](https://www.camplab.net/musicatk/reference/threshold.md)
  : Retrieve the threshold from a single_benchmark object
- [`adjustment_threshold()`](https://www.camplab.net/musicatk/reference/adjustment_threshold.md)
  [`` `adjustment_threshold<-`() ``](https://www.camplab.net/musicatk/reference/adjustment_threshold.md)
  : Retrieve the adjustment_threshold from a single_benchmark object
- [`single_summary()`](https://www.camplab.net/musicatk/reference/single_summary.md)
  [`` `single_summary<-`() ``](https://www.camplab.net/musicatk/reference/single_summary.md)
  : Retrieve the single summary from a single_benchmark object
- [`initial_pred()`](https://www.camplab.net/musicatk/reference/initial_pred.md)
  [`` `initial_pred<-`() ``](https://www.camplab.net/musicatk/reference/initial_pred.md)
  : Retrieve initial prediction from a single_benchmark object
- [`intermediate_pred()`](https://www.camplab.net/musicatk/reference/intermediate_pred.md)
  [`` `intermediate_pred<-`() ``](https://www.camplab.net/musicatk/reference/intermediate_pred.md)
  : Retrieve intermediate prediction from a single_benchmark object
- [`final_pred()`](https://www.camplab.net/musicatk/reference/final_pred.md)
  [`` `final_pred<-`() ``](https://www.camplab.net/musicatk/reference/final_pred.md)
  : Retrieve final prediction from a single_benchmark object
- [`initial_comparison()`](https://www.camplab.net/musicatk/reference/initial_comparison.md)
  [`` `initial_comparison<-`() ``](https://www.camplab.net/musicatk/reference/initial_comparison.md)
  : Retrieve initial comparison between the prediction and the ground
  truth from a single_benchmark object
- [`intermediate_comparison()`](https://www.camplab.net/musicatk/reference/intermediate_comparison.md)
  [`` `intermediate_comparison<-`() ``](https://www.camplab.net/musicatk/reference/intermediate_comparison.md)
  : Retrieve intermediate comparison between the prediction and the
  ground truth from a single_benchmark object
- [`final_comparison()`](https://www.camplab.net/musicatk/reference/final_comparison.md)
  [`` `final_comparison<-`() ``](https://www.camplab.net/musicatk/reference/final_comparison.md)
  : Retrieve final comparison between the prediction and the ground
  truth from a single_benchmark object
- [`method_view_summary()`](https://www.camplab.net/musicatk/reference/method_view_summary.md)
  [`` `method_view_summary<-`() ``](https://www.camplab.net/musicatk/reference/method_view_summary.md)
  : Retrieve the method_view_summary from a full_benchmark object
- [`sig_view_summary()`](https://www.camplab.net/musicatk/reference/sig_view_summary.md)
  [`` `sig_view_summary<-`() ``](https://www.camplab.net/musicatk/reference/sig_view_summary.md)
  : Retrieve the sig_view_summary from a full_benchmark object

## Data objects and classes

- [`musica_sbs96`](https://www.camplab.net/musicatk/reference/musica_sbs96.md)
  : musica_sbs96
- [`musica_sbs96_tiny`](https://www.camplab.net/musicatk/reference/musica_sbs96_tiny.md)
  : musica_sbs96_tiny
- [`dbs_musica`](https://www.camplab.net/musicatk/reference/dbs_musica.md)
  : dbs_musica
- [`indel_musica`](https://www.camplab.net/musicatk/reference/indel_musica.md)
  : indel_musica
- [`musica`](https://www.camplab.net/musicatk/reference/musica.md) :
  musica
- [`musica_annot`](https://www.camplab.net/musicatk/reference/musica_annot.md)
  : musica_annot
- [`res`](https://www.camplab.net/musicatk/reference/res.md) : res
- [`res_annot`](https://www.camplab.net/musicatk/reference/res_annot.md)
  : res_annot
- [`rep_range`](https://www.camplab.net/musicatk/reference/rep_range.md)
  : Replication strand of the hg19 genome as a GRanges object
- [`rep_range_hg38`](https://www.camplab.net/musicatk/reference/rep_range_hg38.md)
  : Replication strand of the hg38 genome as a GRanges object
- [`show(`*`<musica>`*`)`](https://www.camplab.net/musicatk/reference/musica-class.md)
  : The primary object that contains variants, count_tables, and samples
  annotations
- [`count_table-class`](https://www.camplab.net/musicatk/reference/count_table-class.md)
  : Object containing the count table matrices, their names and
  descriptions that we generated by provided and by user functions.
  These are used to discover and infer signatures and exposures.
- [`result_collection-class`](https://www.camplab.net/musicatk/reference/result_collection-class.md)
  : The Result Collection object that contains modality, input
  parameters, prior hyperparameters
- [`result_model-class`](https://www.camplab.net/musicatk/reference/result_model-class.md)
  : Object that contains results for a single model
- [`single_benchmark-class`](https://www.camplab.net/musicatk/reference/single_benchmark-class.md)
  : Object that contains information for an individual benchmark run
- [`full_benchmark-class`](https://www.camplab.net/musicatk/reference/full_benchmark-class.md)
  : Object that contains information for a full benchmarking analysis
  where multiple predictions may be benchmarked
- [`full_benchmark_example`](https://www.camplab.net/musicatk/reference/full_benchmark_example.md)
  : full_benchmark_example
- [`example_predicted_sigs`](https://www.camplab.net/musicatk/reference/example_predicted_sigs.md)
  : example_predicted_sigs
- [`example_predicted_exp`](https://www.camplab.net/musicatk/reference/example_predicted_exp.md)
  : example_predicted_exp
- [`synthetic_breast_counts`](https://www.camplab.net/musicatk/reference/synthetic_breast_counts.md)
  : synthetic_breast_counts
- [`synthetic_breast_true_exposures`](https://www.camplab.net/musicatk/reference/synthetic_breast_true_exposures.md)
  : synthetic_breast_true_exposures
- [`built_tables()`](https://www.camplab.net/musicatk/reference/built_tables.md)
  : Retrieve the names of count_tables from a musica object
- [`musicatk()`](https://www.camplab.net/musicatk/reference/musicatk.md)
  : Starts the musicatk interactive Shiny app
- [`rc()`](https://www.camplab.net/musicatk/reference/rc.md) : Reverse
  complement of a string using biostrings
- [`table_selected()`](https://www.camplab.net/musicatk/reference/table_selected.md)
  : Retrieve table name used for plotting from a result_model object
