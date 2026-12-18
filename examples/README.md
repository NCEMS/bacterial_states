# Examples

Each folder is one example: a `README.md` (the question, the commands and what came out) and a `run.sh` that runs it
from inside the folder against the atlas model in `../../outputs/models`. The name says what an example uses:
`ingest_atlas_*` processes reads with inGEST and then uses the atlas; `atlas_*` uses the atlas tables only.

Every example writes into at most two folders, neither tracked by git:

- `ingest/`: everything inGEST writes (its results folder, the downloaded reads, its logs);
- `atlas/`: everything the atlas commands and the example's own scripts write, every file named after its step
  (`axis_*`, `drivers_whole_*`, `drivers_by_study_*`, `responses_*`, `overview_*`, `embed_*`, `extract_*`, `compare_*`,
  `neighbors_*`, `figures_*`, `casestudy_*`, `deseq_*`, `view_atlas.html`; `ecoli_atlas <command> --prefix`).

`MODELS=<bundle>`, `ATLAS_OUT=<folder>` and `INGEST_OUT=<folder>` in front of `bash run.sh` pick another model bundle or
other folders. A folder `before_2026-12-17/` in an example holds its outputs from before this layout (the model bundle
of that time); it can be deleted once the example has been rerun.

| Example | What it shows | Needs |
|---|---|---|
| [ingest_atlas_GSE147611_greAB_deletion](ingest_atlas_GSE147611_greAB_deletion/README.md) | the smallest read-based example: wild type against a greA greB deletion, 3 + 3 samples of about 2 million read pairs, from reads to counts, DESeq2 and the atlas | `run.sh ingest`, then `run.sh atlas` |
| [ingest_atlas_GSE67402_growth_starvation_time_course](ingest_atlas_GSE67402_growth_starvation_time_course/README.md) | the full path from reads to counts (inGEST) to the embedding, calls and axes, explained step by step | `run.sh ingest`, then `run.sh atlas` |
| [ingest_atlas_GSE271069_nutrient_stress_time_course](ingest_atlas_GSE271069_nutrient_stress_time_course/README.md) | a two-factor design (medium × time) from reads to the atlas: a medium the medium call has no class for (casamino acids), and the calls of every seed along each culture | `run.sh ingest`, then `run.sh atlas` |
| [atlas_model_figures](atlas_model_figures/README.md) | the training data, TEST performance, head scores and study leakage, and the genes and GO terms that move each call | atlas tables |
| [atlas_lab_strain_exponential_LB_variation](atlas_lab_strain_exponential_LB_variation/README.md) | how LB exponential cultures of the lab strains differ between studies: genes, GO terms, regulons, KEGG, and which follow the growth rate (paper Figure 2) | atlas tables (module table for regulons and KEGG) |
| [atlas_lab_strain_exponential_LB_variation_genotype_followup](atlas_lab_strain_exponential_LB_variation_genotype_followup/README.md) | the genotypes behind the flagellar on / off split of those LB cultures: an IS1 upstream of flhDC, the two MG1655 stocks, from the samples' reads (breseq) | `run.sh figures`: atlas tables and module table; `run.sh all`: the reads, breseq, a big disk |
| [atlas_oxygen_axis](atlas_oxygen_axis/README.md) | oxygen, which the model has no call for, as a dimension of the embedding: aerobic against low oxygen, the genes the model uses (`drivers`, over the whole axis and by study) and how every gene changes along it (`responses`) | atlas tables |
| [atlas_carbon_source_axis](atlas_carbon_source_axis/README.md) | the same for the carbon source in minimal medium: sugars against glycerol and organic acids | atlas tables |
| [atlas_glycerol_axis](atlas_glycerol_axis/README.md) | the same for glycerol against the other carbon sources in minimal medium | atlas tables |
| [atlas_temperature_axis](atlas_temperature_axis/README.md) | the same for growth temperature: 20-30 °C < 37 °C < 42 °C, with 15 °C and 44 °C held out | atlas tables |
| [atlas_acid_axis](atlas_acid_axis/README.md) | acid against neutral as a dimension of the embedding in six matched pairs of five studies, the genes the model uses to place a sample on it (`drivers`, over the whole axis and by study) and how every gene's expression changes along it (`responses`) | atlas tables (module table for regulons and KEGG) |
| [atlas_heat_shock](atlas_heat_shock/README.md) | a short heat shock against the unheated culture in four matched pairs of four studies: the axis (weak), the genes the model uses and how every gene's expression changes (`responses`: the RpoH response) | atlas tables (module table for regulons and KEGG) |
| [atlas_vs_single_study](atlas_vs_single_study/README.md) | what the atlas adds to one study's DESeq2 analysis: each study held out and predicted by another study, by a meta-analysis and by the atlas (temperature, growth phase, oxygen) | atlas tables, the axes of `atlas_temperature_axis` and `atlas_oxygen_axis`, R with DESeq2 (the inGEST environment) |
| [atlas_GSE128997_uti](atlas_GSE128997_uti/README.md) | infection against urine culture, paired by patient isolate: the calls and the growth-phase and medium dimensions of a study the model never saw | atlas tables |
| [atlas_GSE224463_rpoS_stress_time_courses](atlas_GSE224463_rpoS_stress_time_courses/README.md) | a study the model never saw: wild type and Δ*rpoS* through stationary-phase entry, cold and high osmolarity; its atlas neighbours, calls over the seeds and growth phase along each time course (`extract`) | the bundle |
| [atlas_csrA_knockout](atlas_csrA_knockout/README.md) | *csrA* mutants against their wild type in three training studies: a dimension of the embedding, its genes split into what the studies share and what one has alone (`drivers --by-study`, DESeq2 per study), the mutants' atlas neighbours, whether the direction is specific to CsrA, and a 3-D page with the studies highlighted | atlas tables (module table for regulons and KEGG); R with DESeq2 (the inGEST environment) for `run.sh deseq` |

The three read-based examples also write `atlas/view_atlas.html`: one page with an interactive 3-D map of the atlas
and the example's own samples in it (`bash run.sh view` makes the page alone; see
[ingest_atlas_GSE147611_greAB_deletion](ingest_atlas_GSE147611_greAB_deletion/README.md), section 3).

"Atlas tables" are the training tables in `../../atlas_data/` (from the training-data release) and the counting
annotation in `../../resources/annotation/`. The studies of the examples are TEST studies of the model (GSE224463 is
withheld), so the model was not fitted on them; the studies of `atlas_csrA_knockout`, `atlas_acid_axis` and `atlas_heat_shock` are training studies.
