# Examples

Each folder is one example: a `README.md` (the question, the commands and what came out) and a `run.sh` that runs it
from inside the folder against the atlas model in `../../outputs/models`. The "Needs" column says
what an example uses: three process reads with inGEST first (`run.sh ingest`), the others use the atlas tables only.

Every example writes into at most two folders, neither tracked by git:

- `ingest/`: everything inGEST writes (its results folder, the downloaded reads, its logs);
- `atlas/`: everything the atlas commands and the example's own scripts write, every file named after its step
  (`axis_*`, `drivers_across_atlas_*`, `drivers_within_study_*`, `responses_*`, `overview_*`, `embed_*`, `extract_*`, `compare_*`,
  `neighbors_*`, `figures_*`, `casestudy_*`, `deseq_*`, `view_atlas.html`; `ecoli_atlas <command> --prefix`).

`MODELS=<bundle>`, `ATLAS_OUT=<folder>` and `INGEST_OUT=<folder>` in front of `bash run.sh` pick another model bundle or
other folders. A folder `before_2026-12-17/` in an example holds its outputs from before this layout (the model bundle
of that time); it can be deleted once the example has been rerun.

| Example | What it shows | Needs |
|---|---|---|
| [GSE147611_greAB_deletion](GSE147611_greAB_deletion/README.md) | the smallest read-based example: wild type against a greA greB deletion, 3 + 3 samples of about 2 million read pairs, from reads to counts, DESeq2 and the atlas | `run.sh ingest`, then `run.sh atlas` |
| [GSE67402_growth_starvation_time_course](GSE67402_growth_starvation_time_course/README.md) | the full path from reads to counts (inGEST) to the embedding, calls and axes, explained step by step | `run.sh ingest`, then `run.sh atlas` |
| [GSE271069_nutrient_stress_time_course](GSE271069_nutrient_stress_time_course/README.md) | a two-factor design (medium × time) from reads to the atlas: a medium the medium call has no class for (casamino acids), and the calls of every seed along each culture | `run.sh ingest`, then `run.sh atlas` |
| [model_figures](model_figures/README.md) | the training data, TEST performance, head scores and study leakage, and the genes and GO terms that move each call | atlas tables |
| [lab_strain_exponential_LB_variation](lab_strain_exponential_LB_variation/README.md) | how LB exponential cultures of the lab strains differ between studies: genes, GO terms, regulons, KEGG, and which follow the growth rate (paper Figure 2) | atlas tables (module table for regulons and KEGG) |
| [lab_strain_exponential_LB_variation_genotype_followup](lab_strain_exponential_LB_variation_genotype_followup/README.md) | the genotypes behind the flagellar on / off split of those LB cultures: an IS1 upstream of flhDC, the two MG1655 stocks, from the samples' reads (breseq) | `run.sh figures`: atlas tables and module table; `run.sh all`: the reads, breseq, a big disk |
| [axis_oxygen](axis_oxygen/README.md) | oxygen, which the model has no call for, as a dimension of the embedding: aerobic against low oxygen, the genes the model uses (`drivers`, over the whole axis and by study) and how every gene changes along it (`responses`) | atlas tables |
| [axis_carbon_source_quality](axis_carbon_source_quality/README.md) | the quality of the carbon source in minimal medium as a dimension of the embedding: from acetate and pyruvate (0) to glucose (1) on wild-type cultures, every other carbon source only scored (they fall in a sensible order), how alike the single compounds are (heat maps), the drivers and the responses | atlas tables (module table for regulons and KEGG) |
| [axis_temperature](axis_temperature/README.md) | the same for growth temperature: 20-30 °C < 37 °C < 42 °C, with 15 °C and 44 °C held out | atlas tables |
| [axis_acid](axis_acid/README.md) | acid against neutral as a dimension of the embedding in six matched pairs of five studies, the genes the model uses to place a sample on it (`drivers`, over the whole axis and by study) and how every gene's expression changes along it (`responses`) | atlas tables (module table for regulons and KEGG) |
| [axis_heat_shock](axis_heat_shock/README.md) | a short heat shock against the unheated culture in four matched pairs of four studies: the axis (weak), the genes the model uses and how every gene's expression changes (`responses`: the RpoH response) | atlas tables (module table for regulons and KEGG) |
| [atlas_vs_single_study](atlas_vs_single_study/README.md) | what the atlas adds to one study's DESeq2 analysis: each study held out and predicted by another study, by a meta-analysis and by the atlas (temperature, growth phase, oxygen) | atlas tables, the axes of `temperature_axis` and `oxygen_axis`, R with DESeq2 (the inGEST environment) |
| [GSE128997_uti](GSE128997_uti/README.md) | infection against urine culture, paired by patient isolate: the calls and the growth-phase and medium dimensions of a study the model never saw | atlas tables |
| [GSE224463_rpoS_stress_time_courses](GSE224463_rpoS_stress_time_courses/README.md) | a study the model never saw: wild type and Δ*rpoS* through stationary-phase entry, cold and high osmolarity; its atlas neighbours, calls over the seeds and growth phase along each time course (`extract`) | the bundle |
| [axis_csrA_knockout](axis_csrA_knockout/README.md) | *csrA* mutants against their wild type in three training studies: a dimension of the embedding, its genes split into what the studies share and what one has alone (`drivers --by-study`, DESeq2 per study), the mutants' atlas neighbours, whether the direction is specific to CsrA, and a 3-D page with the studies highlighted | atlas tables (module table for regulons and KEGG); R with DESeq2 (the inGEST environment) for `run.sh deseq` |

The three read-based examples also write `atlas/view_atlas.html`: one page with an interactive 3-D map of the atlas
and the example's own samples in it (`bash run.sh view` makes the page alone; see
[GSE147611_greAB_deletion](GSE147611_greAB_deletion/README.md), section 3).

"Atlas tables" are the training tables in `../../atlas_data/` (from the training-data release) and the counting
annotation in `../../resources/annotation/`. The studies of the examples are TEST studies of the model (GSE224463 is
withheld), so the model was not fitted on them; the studies of `axis_csrA_knockout`, `axis_acid` and `axis_heat_shock` are training studies.
