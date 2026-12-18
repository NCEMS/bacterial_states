# Example: variation between LB studies of the laboratory strains

> **Status (2026-12-17).** The folders and file names here follow the new layout (everything in `atlas/`, every file named after its
> step; `MODELS=`, `ATLAS_OUT=` pick another bundle or folder). The numbers are from runs on the model bundle before
> 2026-12-17 and are replaced when the example is rerun on the current one.

**Question.** Cultures of the same lab strain, grown "mid-exponential" in LB, untreated, in different labs: how much do
they differ, in which genes and gene sets, and why? This is the expression itself (log2 normalised counts of the atlas
tables with the within-gene GC bias taken off, genes a strain lacks left out by the model's calls): no embedding or call
is used, except the phase score in the tracking figure.

```bash
conda activate ecoli_atlas
bash run.sh                  # ecoli_atlas figures ... --only batch_genes,gsea,batch_tracking,batch_clusters --modules ... --out figures
```

The samples are every LB, exponential, untreated wild-type sample of a laboratory strain in the atlas grown at 37 °C or
an unstated temperature (101 samples): MG1655 (63 samples, 24 studies), BW25113 (12, 4) and the other K-12, B, C and W
strains (26 samples, 5 studies: MG1693, DH1, an unnamed K-12, W3110, BW27786). Left out (`figures.pca`): GSE224606
(24 °C); three studies whose GEO text adds something to the LB, GSE262812 (10 mM CaCl2), GSE211026 (B DSM 613; 1 mM CaCl2
and 1 mM MgCl2) and GSE237609 (2% sodium formate); GSE46232 (BW25113, one sample: not a standard expression
library, its reads are the 5' and 3' ends of the transcripts); GSE324174 (one sample, the most divergent of the
LB studies after the others were taken out: the lowest ribosomal protein level, heat-shock and phage-shock genes induced,
sugar catabolism and anaerobic genes off; nothing in its GEO text explains it); and the two controls of GSE271942
taken 5 min after dilution into fresh LB, when the sugar catabolism operons (glp, mal) are shut off (its controls at 0,
30 and 120 min stay). The metadata gives no LB formulation or supplier; the GEO text names Miller (10 g/l NaCl) in four
studies, Lennox (5 g/l) in two, a supplier in one (Oxoid). The batch-gene panel takes MG1655 and BW25113 apart; the
gene-set enrichment and the tracking figure take all of them. Genes the model calls missing from a strain (the K-12
strains at most a few) are left out of that study. The module table
(`ecoli_atlas download modules`, `../../atlas_data/modules/modules.tsv`) gives the RegulonDB and KEGG panels; without
it only the GO terms are tested.

Writes `atlas/figures_*` (one PDF and PNG per figure, the tables beside them, `figures_figure_metrics.json`).

| Figure | What came out (run 2026-12-12) |
|---|---|
| `fig_batch_genes` | log2 normalised counts (GC bias taken off), no embedding or call. Within MG1655 (63 samples, 24 studies) and BW25113 (12 samples, 4 studies), each mid-exponential, untreated wild type in LB (one medium, so that study differences are not differences between rich media), the genes that differ most between studies: `ffs`, `tnaA`, `tnaC`, `ymcF`, `tnaB` (MG1655); `rmf`, `torC`, `tnaC`, `tnaA`, `tdcF` (BW25113) |
| `fig_gsea_batch_go` | GO terms of one pooled between-study ranking (`gsea_batch.tsv`; one-sided: the most study-variable processes): all 101 samples, 33 studies (MG1655 24, BW25113 4, and MG1693, DH1, an unnamed K-12, W3110, BW27786), genes ranked by the SD of their per-study means; a gene is left out of the studies whose strain lacks it. 81 of 839 terms at FDR < 0.05; on top flagellar motility and chemotaxis (NES 8.2-8.0), anaerobic respiration (5.6), translation and the ribosome (5.5), then the type III (flagellar) secretion apparatus |
| `fig_gsea_batch_regulondb`, `_kegg_pathway`, `_kegg_module` | the same test of the module table (`--modules`, `gsea_batch_modules.tsv`), one bar figure per database (the 20 sets with the largest NES). RegulonDB is tested as whole regulons (activated and repressed targets together; the ranking has no direction): 52 of 143 at FDR < 0.05, on top FlhDC, Crp, FliA, Fnr, ArcA, NarL, Fis, RpoS, IHF, then Fur, NarP, H-NS, YdeO, TdcR / TdcA: flagella, growth slowdown and oxygen (the LB cultures of different labs differ in how anaerobic they are), and iron. KEGG pathways (22 of 98): flagellar assembly, chemotaxis, ribosome, TCA cycle, nitrogen cycle; KEGG modules (13 of 68): TCA and methylcitrate cycles, nitrate reduction, cytochrome bd oxidase, phenylacetate and lysine catabolism. The table also has the iModulons (72 of 162: RpoS, FlhDC-2, FlhDC-1, Resistance, FliA, Fnr-1, Fur-2, ...), not drawn |
| `fig_batch_tracking` | one point per LB study (MG1655, BW25113 and, in green, the 5 studies of other lab strains in the same conditions; 33 studies) for each of the 9 RegulonDB regulons at the top of `fig_gsea_batch_regulondb`, in that order: the regulon's mean log2 expression against that of the ribosomal proteins (a growth-rate marker), every panel on the same log2 span, each with the R² of one line for all studies and the residual SD around it (`batch_tracking.tsv`, `batch_tracking_sets.tsv`). Regulons are whole, activated and repressed targets averaged. Growth explains 45-67% of the between-study variance of RpoS, IHF and Crp (r -0.67 to -0.82, residual SD 0.36-0.39 log2), 30-40% of NarL, Fnr, ArcA and Fis (0.47 log2 left; NarL 0.90), and none of the flagellar regulons FlhDC and FliA (R² 0.03 and 0.00, 1.3 and 1.5 log2 left): two bands, on or off in a study whatever its growth rate, a difference between lab stocks (see below). The other lab strains fall among MG1655 and BW25113. `figures --tracking-x phase` puts the study's mean phase ordinal score on x instead; within exponential cultures it explains less. NarL here is mostly its repressed targets, the anaerobic reductases (`frd`, `dms`, `tor`, `ynf`), hydrogenases 1 and 2, `pflB`-`focA` and `adhE`, many of them also Fnr-activated (LB has no nitrate, so this is not NarL at work): the most oxygen-specific readout, nearly off in well-aerated cultures, so it spreads the most and depends on the culture set-up as well as on density. `batch_tracking_regulons.tsv` has the same line for every RegulonDB regulon of the GSEA, with the slope's p and its Benjamini-Hochberg q over the 143 regulons: 84 have a slope (q < 0.05), 59 do not; of the 52 enriched regulons, 11 have no slope: FlhDC and FliA among the nine shown, and CsgD, GlpR, NanR, Cra, RbsR, EcpR, PaaX, GalR / GalS (mostly sugar regulons). Against random sets of the same expression units and expression levels (79 regulons of >= 10 genes), 18 scatter around the line more than chance (q < 0.05): MalT (5.8 times the random median), FliA (5.7), FlhDC (3.7), NarL (3.0), Crp, Fnr, TorR, CsgD, ArcA, NarP, ... These regulons share most of their targets, so they are not nine separate findings: `fig_batch_clusters` |
| `fig_batch_clusters` | the genes themselves, grouped by how they vary together; the databases only name the groups (`batch_clusters.tsv`, `batch_cluster_genes.tsv`, `batch_cluster_overlap.tsv`, `batch_cluster_correlations.tsv`). Of 3,725 features (expressed, no ribosomal proteins; 53 left out whose spread is in one study), the line against the ribosomal proteins takes 25% of the between-study variation; the 400 with the most left give 11 clusters of >= 5 genes (370 genes; tree cut at r 0.41, where no clusters join between r 0.418 and 0.401). RegulonDB names 7 clusters and the iModulons 10 (a set names a cluster with >= 3 shared genes that are >= 20% of the cluster or >= 50% of the set, q < 0.01). **Flagella and chemotaxis** (63 genes; FliA, FlhDC; iModulons FlhDC-1, -2, FliA): study SD 2.4 log2, 4.1 times the SD between a study's own samples, and \|r\| <= 0.36 with every other cluster: the one clearly independent, study-level difference. **Oxygen** (74: anaerobic respiration `frd`, `dms`, `hya`, `hyb`, `nar`, `nap`, `nir`, `nrf` and acid resistance `gad`, `hde`, `cad`, `tdc`; Fnr, NarL; Fnr-1, Fnr-3, FDH-N/NRA; ratio 1.4), with **iron uptake** as its mirror image (8; Fur; r -0.72; ratio 2.6). **Sugar catabolism** under cAMP-Crp: `mal`, `gat`, `srl`, `tna`, `tre`, `dsd`, `nan` (34; Crp, MalT; Maltose, Sorbitol), `mgl`, `sdh`, `acs`, `lld` (18; Crp; iModulon ArcA) and glycerol (8; GlpR; Glycerol), ratios 1.4-1.5: these differ between the cultures of one study nearly as much as between studies, and within a study the first follows the growth slowdown more steeply than between studies (slope -1.7 against -1.2; glycerol -0.8 against -0.15). **RpoS** targets left after the growth line together with the cysteine regulon (17; RpoS, CysB; ratio 2.5; the cysteine genes are up 30- to 80-fold in GSE215300 alone) and a small Crp cluster (8; iModulon Crp-1; ratio 1.2). Three clusters have no regulon: **cold shock** (37: `cspA`, `cspB`, `cspG`, `cspI`; iModulon Cold Shock; ratio 2.6), probably the harvest; **small RNAs and leader peptides** (80 features of a median length of 132 nt; ratio 3.6; no name but the three-gene iModulon ldrD); and a second set of **short leaders and small RNAs** (23, median 75 nt; ratio 3.6), both of which follow how a library keeps short RNAs (r 0.58 between the small RNAs and cold shock). No test: nearly every gene set differs more between studies than between replicates, so the table gives sizes. "Replicate" is every sample of a study and strain group, so a study's time points count |

**Why growth-phase and stress regulons vary between "mid-exponential" LB studies.** Every sample of these subsets is
labelled mid-exponential, but LB supports steady exponential growth only to about OD 0.3 (Sezonov et al. 2007,
*J. Bacteriol.*): its few sugars run out early, the cells turn to amino acids, cAMP-Crp rises, RpoS accumulates and,
in denser cultures, oxygen falls. Labs harvest "mid-log" anywhere along that slowdown, and the study means follow it:
RpoS-activated genes rise with Crp-activated (r 0.79) and ArcA-repressed genes (0.59) and fall with the ribosomal
proteins (-0.82), and the model's phase score tracks the same axis (0.59 with RpoS, -0.51 with the ribosome) while
almost every sample is still called exponential. The ODs stated in GEO (0.25 to 0.8) line up only partly (spectrophotometers
differ, and cells diluted from a stationary overnight culture carry RpoS into early growth). So RpoS, Crp, Fnr/ArcA and
the anaerobic-respiration genes top the study-variable lists because "exponential in LB" spans a range of growth rates,
not because the labels are wrong.

**Why MalT varies.** The MalT regulon (`lamB`, `malEFGKMPQSZ`; 10 genes) spreads over about 8 log2 units between the
33 studies, at the top with FliA against random sets, but as a smooth gradient (MG1655 studies near both ends), with the
Crp regulon (r 0.75), `malT` mRNA (0.45) and `mlc` (0.44) and only weakly with growth (-0.42, p 0.02): maltose genes
induced by the maltodextrins of the LB batch, with cAMP-Crp, which `malT` and its targets need. It is also a fast
state: within studies the maltose genes go with the `glp` genes (r 0.87 over the samples), and in the controls of
GSE271942 both fall 40- to 100-fold within 5 min of a dilution into fresh LB and are back after 30 min (those two
samples are left out here), so part of the spread is when and how a culture was sampled. No sample of the genotype example has
a `malT` or `lamB` mutation, and `malT` is expressed in every study (log2 10.5-14.4).

**Why the flagellar genes vary.** They do not follow the growth rate (`fig_batch_tracking`) and form the one cluster independent of all others (`fig_batch_clusters`): in each strain the studies
fall into two groups (the late flagellar genes about 6 log2 units apart, `fliC` 6.2, the whole FliA regulon about 3.2; on in 8 studies, off in 25), on or off
from `flhDC` (the master regulator) down, and one study that
grew both strains (GSE126081) has flagella on in MG1655 and off in BW25113. That points to the lab stocks rather than the
cultures: K-12 stocks differ in insertion elements upstream of `flhDC`. In the two example runs that kept their
alignments, the MG1655 of GSE271069 lacks the IS1 that the reference MG1655 carries there and the W3110 of GSE147611 has
an IS5 at the same site; the atlas recount did not keep alignments, so the atlas studies themselves are not checked.

The batch-gene panels are those of Figure 2 of the paper; the GO panel here pools all the laboratory strains. The enrichment is one-sided
(fgsea `scoreType = "pos"`): NES near 1 for a term with no enrichment, near 0 for one whose genes are among the least
study-variable; `--gsea-sides two` gives the two-sided test instead.
