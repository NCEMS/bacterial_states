# Genotypes behind the flagellar on / off split of LB lab-strain cultures

> **Status (2026-12-17).** The folders and file names here follow the new layout (tables in `atlas/genotype_tables/`, figures in `atlas/genotype_figures/`, the sample list `atlas/genotype_samples.tsv`,
> the reference for breseq in `breseq/reference/`, every file named after its
> step; `MODELS=`, `ATLAS_OUT=` pick another bundle or folder). The numbers are from runs on the model bundle before
> 2026-12-17 and are replaced when the example is rerun on the current one. This example
> keeps two subfolders in `atlas/` instead of a prefix on every file: its scripts share the two folders.

The [atlas_lab_strain_exponential_LB_variation](../atlas_lab_strain_exponential_LB_variation/README.md) example (fig_batch_tracking) shows that
LB exponential cultures of the lab strains follow the growth rate for most regulons, but the flagellar regulons (FlhDC,
FliA) are on in some studies and off in others. This example takes the reads of those samples (116 when they were sequenced, 8 of them in studies the parent
example has since left out), calls their
genotypes, and tests which genotypes go with each sample's distance from the regulon-vs-ribosome trend lines.

## Run

```bash
conda activate ecoli_atlas
bash run.sh figures                 # quick: minutes, from the atlas tables and sample_states.tsv
SCR=<big disk> bash run.sh all 6    # full: reads -> breseq -> loci -> tables -> figures (rewrites sample_states.tsv)
```

The quick path needs the atlas tables (`../../atlas_data/`), the module table (`ecoli_atlas download modules`) and the
bundle (`MODELS=<bundle>` for another one): `scripts/samples.py` takes each sample's mean log2 expression of the
ribosomal proteins and of nine RegulonDB regulons from the atlas, `scripts/residuals.py` its residual from the line
through the study means (`atlas/genotype_tables/residuals.tsv`), and the figure scripts join them with the tracked per-sample states
in `sample_states.tsv`.

The full path rebuilds `sample_states.tsv` from the reads. Steps (`bash run.sh <step> [N]`, N samples at a time):
`reference` (bowtie2 indexes of NC_000913.3 from the inGEST core bundle, which also holds the GenBank file breseq
uses), `fetch` (up to 20 M reads per sample with sra-tools, ENA as
fallback, fastp), `breseq`, `loci`, `collect`, `figures`. Reads, breseq runs and BAMs go to `$SCR` (default
`scratch/`): several hundred GB. breseq takes 16 threads per run; most runs take under an hour, the largest
libraries 5-8 hours. Size N by the job's memory, not the node's (20 runs at once did not fit in 72 GB). It needs sra-tools, fastp and samtools (the ecoli_ingest
environment), bowtie2, R and breseq 0.40 on PATH.

## Method

- **Samples** (`samples.tsv`, `reads.tsv`): the LB, mid-exponential, untreated wild-type lab-strain samples of
  fig_batch_tracking, plus two controls from the read-based examples (GSE271069 MG1655, GSE147611 W3110).
- **breseq** (`scripts/breseq.sh`): consensus mode, `-t` (RNA-seq coverage does not follow breseq's coverage model),
  `--junction-score-cutoff 0`. Chosen on a test of 11 samples: polymorphism mode added thousands of noise calls per
  sample, and consensus mode agreed best between replicates. Five large libraries (`junction_k50` in `reads.tsv`) cap
  the alignment to junction candidates at 50 hits per read (default 2000), where that step passed 1 TB.
- **Clustered calls**: calls with another call within 1 kb in the same sample (mostly where the genes are silent) are
  left out of the genotypes; their number per sample is `n_clustered`.
- **Mixed libraries** (`scripts/mixed.py`, `atlas/genotype_tables/mixed.tsv`): libraries with the reads of more than one strain are
  dropped from the analysis (kept, with the reason in `excluded`, in `sample_states.tsv`). At every SNP site called in
  any sample, the share of the reads with the new base; a sample's fixed changes (>= 0.95, >= 20 reads) form a panel. A
  library is mixed where >= 50% (and >= 5) of another sample's panel sites are at 0.05-0.95: the reads of two strains
  give the same intermediate fraction at every site where they differ, while a change that rose in part of one culture
  is a single site. On these samples the mixed ones have 0.78-1.0 of a panel intermediate, all others <= 0.10.
- **Lineage** (`scripts/stratify.py`): 13 BW25113-lineage markers (in >= 80% of BW25113 samples, <= 10% of MG1655).
  A sample with too few covered markers takes the call of its study's other samples of the same strain name, and
  likewise the MG1655 stock where it has no informative stock locus.
  Three GSE267531 samples labelled MG1655 are BW25113-lineage.
- **Loci** (`scripts/loci_bam.sh`, `scripts/loci_states.py`): all reads aligned with bowtie2 `--local` to four short
  regions, so reads across IS ends keep their clipped parts, which are then placed on the genome.
  - IS1H, 300 bp upstream of flhD: present (reads through an IS end) or absent (reads joining the two flanks with
    one copy of the 9-bp target site: never inserted).
  - The flhD 5' end and promoter: deleted where the 5' end of flhD and its UTR (1978120-1978390) have no reads while flhC has
    (`flhD5_frac`), with the reads across the deletion junction counted. Where it is deleted, `IS1H_state` is
    `present_flhD5_deleted` (`IS1H_observed` keeps the call from the reads alone) and the sample is in neither
    test group.
  - IS1I inside crl (crl is a pseudogene in the reference because of it) and IS5U between ychE and oppA.
  - The fim switch (4542682-4542995, not annotated in the reference), aligned in both orientations; the reference
    orientation is OFF.
  An IS state needs >= 2 reads; RNA-seq gives no reads across an IS end where the flanks are not transcribed.
- **MG1655 stocks** (Freddolino et al. 2012, J Bacteriol 194:303): CGSC 7740-type (ATCC 700926 / CGSC 7740, and
  the reference NC_000913.3): IS1I, IS5U, glpR and gatC frameshifts; ATCC 47076-type (ATCC 47076 / CGSC 6300, the
  isolate that was sequenced): none of them. BW25113 and MG1693 share the ATCC 47076 states, so those are ancestral.
  IS1H is not a stock marker; it is in the reference and absent from BW25113 and MG1693 (Barker et al. 2004, J
  Bacteriol 186:7529: a poorly motile CGSC MG1655 stock without the IS1 upstream of flhD).
- **rpoS**: codon 33 alleles and deletions (depth inside rpoS against nlpD).
- **Excluded** (`scripts/common.py`, kept and flagged in `sample_states.tsv`): what the parent example does not take
  (`figures.pca`), i.e. GSE224606 (24 °C), GSE262812 (LB with 10 mM CaCl2), GSE211026 (LB with CaCl2 and MgCl2),
  GSE237609 (LB with 2% sodium formate), GSE46232 (not a standard expression library), GSE324174 (one sample, the most
  divergent LB study) and the two controls of GSE271942 taken 5 min after dilution into fresh LB; and the mixed
  libraries. They are left out of the trend lines, the lineage markers, the associations, the tests and the figures.
  No sample is left out for a genotype that its GEO record does not state.
- **Tests** (`scripts/figlib.py`): samples are nested in studies and IS1H hardly varies within a study, so the
  numbers to quote are the Mann-Whitney test over study means and a permutation of the labels between whole studies;
  sample-level and mixed-model p-values are in the tables too.

## Results

| figure | what it shows |
|---|---|
| `fig_regulon_FlhDC`, `fig_regulon_FliA` | each sample's regulon against the ribosomal proteins; fill = genotype group, black ring = IS1H present (with a cross: flhD 5' end and promoter deleted) |
| `fig_is1h_FlhDC`, `fig_is1h_FliA` | residual by IS1H state (`stats_is1h.tsv`: all nine regulons, K-12 and MG1655 only) |
| `fig_genotype_grid` | one row per study and genotype group: IS1H, IS1I, IS5U, glpR, gatC and the FlhDC residual (`genotype_grid.tsv`) |
| `fig_flhDC_locus` | motA, flhDC, IS1H and uspC with the flhDC transcription start seen in the reads, and the GSE328962 deletion |

- Eight libraries of GSE126081 (GSM3591258-3591260, GSM3591271, GSM3591314-3591317) hold the reads of more than one
  strain and are dropped: 78-100% of another sample's fixed sites are at intermediate fractions in them (e.g. MC4100
  sites at 0.77 and 0.84 in two MC4100 libraries, E. coli B sites at 0.14-0.15 in two MG1655 ones); every other sample
  has at most 10%. Without them and what the parent example leaves out, 93 LB samples of 31 studies remain, all K-12.
- IS1H goes with the flagellar regulons: present in 8 samples of 4 studies (median FlhDC residual +2.14), absent in
  16 of 10 (-0.89). FlhDC: study-level p = 0.0020, permutation p = 0.00095, R² = 0.89; FliA: p = 0.0020 and 0.00095,
  R² = 0.96. Within MG1655 alone (4 against 5 studies) p = 0.016 and 0.0080 for both.
- GSE328962 (MG1655, CGSC 7740-type) has IS1H but low FlhDC (-1.31): a deletion of 1978112-1978502, from inside flhD
  to the IS1H left end (probably made by IS1, which deletes DNA next to itself), removes the flhDC P1 promoter, the 5'
  UTR and the first ~29 codons of flhD. None of its three samples has a read there (every other sample with flhC depth >= 5
  has 0.12-1.0 of the flhC depth), GSM9694963 has reads across the junction, its IS1H reads are all at the right end,
  and the study's hsdM-knockout samples (not in this set) show the same gap. It is shown apart and left out of the tests.
- flhD frameshift (an A inserted at 1978083: a stop codon at codon 39 of 116) in the MC4100 samples of GSE126081; the
  clean MC4100 library has the flagellar genes off (the two with high FlhDC are mixed libraries, dropped). Other flagellar-gene variants are rare and private to single studies. The only crp change is a
  W3110 allele (GSE221155 and the W3110 control); no cyaA variant beyond a synonymous one.
- Other changes in regulator and target genes (`target_variants` in `sample_states.tsv`). None is stated in the GEO
  records, and no sample is left out for them: a sample is left out for its genotype only where the submitters note it.
  - Oxygen and iron: an in-frame 18-bp insertion in fnr in all three GSE215300 samples; a 1-bp deletion in cydA
    (cytochrome bd oxidase) in both GSE202549 samples; IS2 in fhuA in 4 of the 8 GSE271942 samples.
  - rpoS: codon 33 is CAG (Gln) in the reference; Leu in the DH1 samples of GSE126081 (CTG) and in W3110 (TTG,
    GSE221155). DH1 also has stop codons in sgrR (Q351*) and, in one clean library, rssB (W143*), with cpdA S70F and
    rpoC S143F; W3110 has ompF T103M and lon A725S beside its crp allele. MC4100 (GSE126081) has IS2 in relA beside
    its flhD frameshift.
  - Flagella and chemotaxis, in single samples of a study: a cheB frameshift (GSE263906, 1 of 2), fliM E330G
    (GSE283264, 1 of 3), fliD S307Y (GSE45443, 1 of 3); tar S55T in 2 of 3 GSE283264 samples. envZ G240V in 1 of 3
    GSE219022 samples.
  - Strain labels: the three GSE267531 samples labelled MG1655 are BW25113-lineage (see Lineage), and the unnamed
    K-12 of GSE133439 is too.
  - GSE224463: the genotype labels of one replicate series are swapped. The LSP_A 0 and 90 min samples titled
    wild-type have no reads inside rpoS (GSM7024640, in this set, and GSM7024641), and the ones titled ΔrpoS have them
    (GSM7024712, GSM7024713).
  - GSE64021 (GSM1562981): an MG1655 clone with the CGSC 7740 alleles at IS5U, glpR and gatC but crl intact, and
    changes of its own: an rpoS frameshift (TA inserted), spoT A26E, and deletions in glpD and cspC.
  The calls are from RNA-seq reads in the target genes only: a weakly expressed gene often has no call, so no call
  is not a wild-type allele, and a change seen in one sample of a study may be part of the culture or a matter of
  coverage.

`atlas/genotype_tables/` also has the mutation calls (`mutations.tsv`, `genotypes.tsv`), the target genes (flagella, flhDC
regulators, cAMP-Crp, stress and growth regulators, lab-stock loci), lineage, loci and the associations of every
variable mutation with the residuals, over all K-12 samples and within each lineage (full path only).
