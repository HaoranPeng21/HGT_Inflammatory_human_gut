# Private figure inputs

Use a separate subdirectory under `HGT_DATA_DIR` for each figure. CSV and TSV files have headers. The filenames below are aliases for the input exports used to draw the manuscript figures.

The [HGT Atlas](https://fulab.web.rug.nl/HGTatlas/) provides its own public downloads. The figure scripts also require the corresponding study-specific tables and model outputs listed here.

## Figure 2

Directory `figure02/`. Newick tree, isolate ring annotations, COG enrichment, fixed node coordinates and union edges. The network panel draws within-phylum edges, grouped by cohort support.

- `bac120.tree`
- `cog_enrichment.csv`
- `nodes.csv`
- `tree_annotations.csv`
- `union_edges.csv`

## Figure 3

Directory `figure03/`. DAG3 trait screen, US and RISEUP replication results, pooled species-pair curve inputs and joint-effect tests.

- `dag3_species_pairs.csv`
- `discovery.csv`
- `gram_aerotolerance_tests.csv`
- `motility_tests.csv`
- `replication.csv`

## Figure 4

Directory `figure04/`. Species-pair median rates, observed downsampling fits, and the 100 unadjusted duration-model draws for the ≥15-year contrast.

- `duration_draws.csv`
- `duration_rates.csv`
- `long_draws.csv`
- `matched_rates.csv`
- `overall_draws.csv`
- `overall_rates.csv`
- `palette.csv`
- `short_draws.csv`

## Figure 5

Directory `figure05/`. Paired HGT rates by mechanism, permutation results, plasmid plots and the example phage-derived element.

- `118kb_composite_sample_abundance.tsv`
- `cassette_genes.csv`
- `panel_A_within_by_type_plot_data.csv`
- `panel_A_within_directional_permutation_statistics.csv`
- `panel_B_circular_plasmid_gene_annotations.csv`
- `panel_B_circular_plasmid_representatives.csv`
- `panel_B_module_depth_plot_data.csv`
- `panel_B_module_depth_statistics.csv`
- `panel_B_phylogeny_health_IBD_plot_data.csv`
- `panel_C_118kb_phold_gene_annotations.csv`
- `panel_C_phage_fragment_length_phylogeny_by_cohort.csv`

## Figure 6

Directory `figure06/`. HGT and metagenome results, normalized metabolite measurements and adjusted tests. The script selects PhnB, FolP, ThiF and four pathway-related metabolites. Metabolite FDR is taken from the original seven-metabolite family.

- `panel_b_six_COG_candidates.csv`
- `panel_c_CD_vs_healthy.csv`
- `vitamin7_relative_abundance_normalized_values.tsv`
- `vitamin7_relative_abundance_preferred_adjusted.tsv`

## Figure 7

Directory `figure07/`. Pangenome association classes, archived species abundance results for the two cohorts, and gene-family volcano inputs.

- `Figure_1A_horizontal_bar_source_data.tsv`
- `Figure_source_data_all_COGs.tsv`
- `Figure_source_data_cohort_effects.tsv`
- `Figure_source_data_cutoffs.tsv`
- `Figure_source_data_two_cohort_meta.tsv`
- `Table_species_summary.tsv`
- `Table_top20_HGT_overlap_genes.tsv`

## Extended Data Figure 1

Directory `extended01/`. Ribosomal divergence, within/between-person rates, sampled prevalence and relative contig coverage.

- `contig_coverage.tsv`
- `gene_prevalence.csv`
- `ribosomal_snps.tsv`
- `within_between_rates.csv`

## Extended Data Figure 2

Directory `extended02/`. Household transmission estimates and downsampling results.

- `Table_1_headline_results.tsv`
- `Table_S3_downsampling_iterations.tsv`
- `Table_S6_ST_downsampling_iterations.tsv`
- `Table_S7_HGT_composition_summary.tsv`

## Extended Data Figure 3

Directory `extended03/`. Fixed node layout and separate edge tables for DAG3, 1000IBD and US.

- `DAG3_edges.csv`
- `RISEUP_edges.csv`
- `US_edges.csv`
- `nodes.csv`

## Extended Data Figure 4

Directory `extended04/`. Annotation and carrier-comparison tables for the 118-kb example.

- `figure_99pct_carrier_genomad_regions.csv`
- `figure_99pct_carrier_genomad_status.csv`
- `figure_99pct_element_alignment_1kb_windows.csv`
- `figure_99pct_element_plot_rows.csv`
- `reference_cds.csv`

## Extended Data Figure 5

Directory `extended05/`. Complete set of 32 COG permutation results from the C and H categories.

- `supplement_all_32_COG_permutation.csv`

## Extended Data Figure 6

Directory `extended06/`. Core, shell and cloud HGT-linked cluster counts and denominators.

- `partition_counts.tsv`
