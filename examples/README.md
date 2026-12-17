# Examples

Each folder is one example: a `README.md` (the question, the commands and what came out) and a `run.sh` that runs it
from inside the folder against the atlas model in `../../outputs/models` (`MODELS=<bundle> bash run.sh` for another
bundle). Everything a run writes stays in the folder and is not tracked by git.

| Example | What it shows | Needs |
|---|---|---|
| [GSE147611_greAB_deletion](GSE147611_greAB_deletion/README.md) | the smallest read-based example: wild type against a greA greB deletion, 3 + 3 samples of about 2 million read pairs, from reads to counts, DESeq2 and the atlas | `run.sh ingest`, then `run.sh atlas` |
| [GSE67402_growth_starvation_time_course](GSE67402_growth_starvation_time_course/README.md) | the full path from reads to counts (inGEST) to the embedding, calls and axes, explained step by step | `run.sh ingest`, then `run.sh atlas` |
| [GSE271069_nutrient_stress_time_course](GSE271069_nutrient_stress_time_course/README.md) | a two-factor design (medium × time) from reads to the atlas: a medium the medium call has no class for (casamino acids), and the calls of every seed along each culture | `run.sh ingest`, then `run.sh atlas` |
| [atlas_model_figures](atlas_model_figures/README.md) | the training data, TEST performance, head scores and study leakage, and the genes and GO terms that move each call | atlas tables |
| [atlas_lab_strain_exponential_LB_variation](atlas_lab_strain_exponential_LB_variation/README.md) | how LB exponential cultures of the lab strains differ between studies: genes, GO terms, regulons, KEGG, and which follow the growth rate (paper Figure 2) | atlas tables (module table for regulons and KEGG) |
| [atlas_lab_strain_exponential_LB_variation_genotype_followup](atlas_lab_strain_exponential_LB_variation_genotype_followup/README.md) | the genotypes behind the flagellar on / off split of those LB cultures: an IS1 upstream of flhDC, the two MG1655 stocks, from the samples' reads (breseq) | `run.sh figures`: atlas tables and module table; `run.sh all`: the reads, breseq, a big disk |
| [atlas_axes](atlas_axes/README.md) | oxygen, carbon source and temperature, which the model has no call for, as dimensions of the embedding, the genes that move them (`drivers`) and how every gene changes along them (`responses`) | atlas tables |
| [atlas_acid_axis](atlas_acid_axis/README.md) | acid against neutral as a dimension of the embedding in six matched pairs of five studies (checked against a within-study fit), the genes the model uses to place a sample on it (`drivers --within-study --by-study`) and how every gene's expression changes along it (`responses`) | atlas tables (module table for regulons and KEGG) |
| [atlas_heat_shock](atlas_heat_shock/README.md) | a short heat shock against the unheated culture in four matched pairs of four studies: the axis (weak), the genes the model uses and how every gene's expression changes (`responses`: the RpoH response) | atlas tables (module table for regulons and KEGG) |
| [atlas_vs_single_study](atlas_vs_single_study/README.md) | what the atlas adds to one study's DESeq2 analysis: each study held out and predicted by another study, by a meta-analysis and by the atlas (temperature, growth phase, oxygen) | atlas tables, the axes of `atlas_axes`, R with DESeq2 (the inGEST environment) |
| [GSE128997_uti](GSE128997_uti/README.md) | infection against urine culture, paired by patient isolate: the calls and the growth-phase and medium dimensions of a study the model never saw | atlas tables |
| [GSE224463_rpoS_stress_time_courses](GSE224463_rpoS_stress_time_courses/README.md) | a study the model never saw: wild type and Δ*rpoS* through stationary-phase entry, cold and high osmolarity; its atlas neighbours, calls over the seeds and growth phase along each time course (`extract`) | the bundle |
| [csrA_knockout](csrA_knockout/README.md) | *csrA* mutants against their wild type in three training studies: a dimension of the embedding fitted within studies (`axes --within-study`), its genes split into what the studies share and what one has alone (`drivers --by-study`, DESeq2 per study), the mutants' atlas neighbours, whether the direction is specific to CsrA, and a 3-D page with the studies highlighted | atlas tables (module table for regulons and KEGG); R with DESeq2 (the inGEST environment) for `run.sh deseq` |

The three read-based examples also write `atlas/atlas_view.html`: one page with an interactive 3-D map of the atlas
and the example's own samples in it (`bash run.sh view` makes the page alone; see
[GSE147611_greAB_deletion](GSE147611_greAB_deletion/README.md), section 3).

"Atlas tables" are the training tables in `../../atlas_data/` (from the training-data release) and the counting
annotation in `../../resources/annotation/`. The studies of the examples are TEST studies of the model (GSE224463 is
withheld), so the model was not fitted on them; the studies of `csrA_knockout`, `atlas_acid_axis` and `atlas_heat_shock` are training studies.
