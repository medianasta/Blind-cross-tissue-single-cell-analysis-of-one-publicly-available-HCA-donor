# Blind cross-tissue single-cell analysis of one publicly available HCA-donor
A reanalysis of five tissues from a single Tabula Sapiens donor (TSP14), run as a blind benchmark: the published cell-type annotations were sealed before any analysis, the analysis plan and the label mapping were committed before any hypothesis was tested, and the reference labels were unsealed only at the final step.

### 1. The biological problem
A T cell in the gut is not the same as a T cell in fat, even when both are memory CD4 T cells by lineage. The same is true of macrophages, endothelial cells and fibroblasts. Cells are shaped by the tissue they live in. However, how that happens, and how much of it is a shared "tissue environment" versus something each cell type does on its own, is not settled.

Two molecular conversations plausibly drive it: the signals cells send each other, and how antigen is presented locally. This project asks three questions about them in one individual, where genetics, age and medical history are held constant:

1. Do memory T cells group by the kind of tissue they inhabit? Specifically, do cells from barrier tissues (large and small intestine, continuously exposed to gut contents) resemble each other more than they resemble cells from non-barrier tissues (fat, skeletal muscle)?
2. Which cells produce the secreted signals in a tissue, and does the same cell type secrete differently depending on where it lives?
3. Which cells carry the antigen-presentation machinery, and does that vary by tissue?
Running alongside these is a methodological question that turned out to matter more than expected: do the standard thresholds and corrections in a single-cell pipeline survive contact with this data?

Running alongside these is a methodological question that turned out to matter more than expected: do the standard thresholds and corrections in a single-cell pipeline survive contact with this data?

Most single-cell reanalyses apply thresholds inherited from tutorials and validate the result against the labels that shipped with the data. Both habits hide errors. Here:

1. Every threshold is derived from the data and justified in the notebook that sets it. Where no natural cutoff exists, the value is reported per gene rather than applied as a filter.
2. Annotation is blind. The published labels were written to a separate file in the first notebook, and notebooks 2–6 assert they are absent from the object. A mapping from analysis labels to acceptable reference labels was committed before unsealing, so the agreement score could not be tuned afterwards.
3. Statistics match the design. One donor means cells are pseudoreplicates. All differential expression is pseudobulk with 10x channels as replicates; comparisons with a single channel on one side are reported as effect sizes with no p-values.

### 2. The data

| | |
|---|---|
| Source | Tabula Sapiens (Science 376, eabl4896, 2022), donor TSP14 |
| Tissues | Blood, fat, skeletal muscle, large intestine, small intestine |
| Sampling sites | Fat: mesenteric + subcutaneous. Muscle: abdomen + diaphragm (two lanes). Gut: proximal + distal for both intestines. Blood: six libraries, two of them 5′ chemistry |
| Channels | 15 10x libraries |
| Input | 47,923 cells × 43,981 genes, raw counts plus a decontX-corrected layer |
| After QC | 44,847 cells × 37,628 genes |
| Annotated | 44,319 cells → 73 cell types in 34 groups; 528 excluded as probable cell pairs |

Cells per tissue at input: blood 9,962, fat 7,670, large intestine 11,439, muscle 8,394,
small intestine 10,458.

**Used in the analysis:** donor, sex, tissue, sampling site, 10x channel, chemistry.
**Withheld until the final notebook:** all cell-type annotations, the authors' QC flags,
and their per-cell statistics; fifteen metadata columns in total.

No data are stored in this repository.

<img width="1347" height="976" alt="umap_tissue" src="https://github.com/user-attachments/assets/2ed7ec6f-1ee3-4c0c-8ea4-0b450a99e4ee" />

### 3. The pipeline
#### 3.1 Annotation and integrity 
**What it does.** Reads count matrices and metadata exported from R, transposes them into the cells × genes layout, assembles a single annotated object, and separates the published annotations into a sealed file that nothing downstream reads.

**Tools.** scanpy, anndata, scipy (Matrix Market I/O).

**Results.** Three checks that the data is what it claims to be, all passed:
1. The counts are integers, so this  is raw data and not something already normalised.
2. Every row is matched to its own metadata. Recomputing library size and detected genes per cell and correlating them against the supplied statistics gives a correlation of exactly 1.0000, but only against the decontX layer. That revealed something not stated in the original metadata: the authors' per-cell statistics were computed on corrected counts, not raw ones.
3. The donor is male in all five tissues. XIST is detected in at most 1.2% of cells and the Y-linked genes are present everywhere, which also rules out a sample swap between tissues.



#### 3.2 Quality control from the data, not from convention
**What it does.** Computes per-cell quality metrics, inspects their distributions per tissue and per channel, sets every threshold from what those distributions show, scores dissociation stress, detects doublets, and removes cells only after a provisional clustering makes within-cluster comparisons possible.

**Tools.** scanpy, Scrublet, scipy (median absolute deviation), the Leiden algorithm, UMAP.

**Results**
1. The matrix was already pre-filtered at roughly 2,500 UMIs per cell. Every tissue has almost the same floor (1st percentile 2,621–3,188; minima 2,524–2,655), which a natural distribution would not produce. An additional count threshold would therefore do nothing.
2. Red blood cells were found rather than assumed. Blood splits into nucleated cells (≤17% haemoglobin) and a haemoglobin-dominated population (40–97%), with a nearly empty valley between them. The threshold was set in that valley at 30%, flagging 1,639 cells; the choice is robust, since 20%, 30% and 40% differ by only ten cells. Those cells then separated into two groups by sequencing chemistry, not biology. The same cell type measured two ways.
3. No fixed mitochondrial cutoff was applied, and this was the most consequential decision. 43% of large-intestine and 25% of small-intestine cells exceed 20% mitochondrial content. They are not damaged: they have more detected genes than unflagged cells (1,605 vs 1,533 in colon), two to three times more counts, and not one of them has fewer than 1,000 non-mitochondrial counts. Marker genes later identified them as intestinal epithelium. A conventional cutoff would have deleted nearly half of one tissue.
4. Scrublet's automatic thresholds were rejected. The simulated-score distributions were not bimodal, and in four channels the cutoff fell beyond nearly every simulated doublet, calling essentially none. A single threshold of 0.25 was set from the distributions, flagging 1.44% of cells.
5. Dissociation stress is kept as a covariate rather than removed, because it is confounded with tissue: muscle 1.75 > fat 1.09 > large intestine 0.78 > small intestine 0.63 > blood 0.47, with tissue explaining 36% of the score's variance.
6. 3,076 cells removed (6.42%). Blood loses 17.7%, almost entirely red cells; the solid tissues lose 3.0–4.1% each, so their relative composition is preserved.

<img width="4136" height="490" alt="blood_low_complexity_bands" src="https://github.com/user-attachments/assets/50a8aba1-934e-40f0-abb2-301926a64cfa" />


#### 3.3 Clustering and blind annotation 
**What it does.** Rebuilds the embedding from scratch on the cleaned cells, decides which count layer to cluster on, corrects one technical effect in one place, assigns lineages, re-clusters each lineage separately, annotates every cluster from marker genes, and cross-checks the immune annotation against an external classifier.

**Tools.** scanpy, the Leiden algorithm, UMAP, Harmony (chemistry only), CellTypist (Immune_All_Low), scikit-learn (nearest-neighbour reassignment).

**Results**
1. Raw counts were kept over the supplied decontX layer. Clustering on corrected counts dissolved an artefactual cluster, but it changed the global structure more than chance does (agreement of 0.73 against a seed-to-seed baseline of 0.89–0.91), including in tissues where ambient RNA was not a problem. decontX was also run by the original authors using their own cluster assignments, so clustering on it risked importing the annotation under validation.
2. One batch correction, deliberately scoped. Blood myeloid cells were splitting by library chemistry. Because both chemistries were run on the same blood samples, this is technical rather than biological, so Harmony was applied within the immune lineage only. No cross-tissue integration was performed — tissue is the signal here, not a batch. One caveat: 5′ chemistry exists only in blood, so correcting across the whole immune object could in principle pull 5′ blood cells towards tissue clusters of similar cells. Restricting the correction to blood would have been safer.
3. Clustering is hierarchical, because one resolution cannot serve everything. Immune subtypes differ subtly while epithelial and muscle cells differ enormously. Six lineages were assigned from canonical markers, then each was re-clustered with its own variable genes.
4. Three populations turned out not to be what they first appeared. About 460 immune cells had been pulled into the epithelial lineage by the epithelial RNA floating in the gut samples; they were recovered by matching each one to its nearest immune neighbours in a gene space that excludes those contaminating genes, and each was given a confidence score. Nearly 400 further cells carry both an endothelial and a pericyte program in the same droplet — probably pericytes still attached to the capillary they wrap around — which the doublet detector missed because such pairs are common enough to look like a genuine population. A smaller group of probable immune–epithelial pairs was excluded on the same logic. The reassignment and its confidence score are validated.
5. The external classifier agreed on the major populations and was useful where it disagreed, but it disagreed more than a summary suggests: of 22 annotated types, its top call differs or is only partly consistent for nine. It correctly flagged a regulatory T-cell population that had been missed, which marker genes then confirmed and which was split out — recorded as prompted by the classifier, and validated in section 3.7. It called every neutrophil state a classical monocyte with high confidence; that call was rejected on evidence, since those cells carry neutrophil-specific genes in 83–99% of cases and essentially no MHC class II, while the monocyte cluster carries it in 58%. That monocyte figure is diluted: the cluster also expresses the neutrophil-specific FCGR3B in 50% of cells and CD177 in 35%, so it carries neutrophil RNA. One disagreement is unresolved: the classifier called the lipid-associated macrophage cluster a dendritic cell with 67% confidence, and no dendritic-cell population was annotated anywhere. The cluster's markers favour macrophages, but the disagreement was not adjudicated.
6. The outcome is 73 cell types in 34 groups, every one with its marker evidence recorded.

<img width="498" height="520" alt="umap_final_cell_groups" src="https://github.com/user-attachments/assets/04e2a90e-9161-4a13-bbf5-e5aafa8ee9e9" />

<img width="1742" height="1182" alt="dotplot__lineage_markers" src="https://github.com/user-attachments/assets/c2fc2f61-f13a-48db-a07d-42addbcd5463" />


**UMAP for immune cells**

<img width="1134" height="1048" alt="umap_immune_harmony" src="https://github.com/user-attachments/assets/848ad239-2893-473d-9c82-3c1ea13fab37" />


#### 3.4 Feasibility analysis
**What it does.** Counts cells per cell type per channel and fixes the gene universe for the secretome analysis. It produces no results.

**Tools.** scanpy, pandas, the UniProt REST interface.

**Results** The decision, made before any test, of which comparisons have replication on both sides and which can only be descriptive. Memory CD4 T cells reach two channels in all four solid tissues. Fat versus muscle is testable with channel replication for endothelial cells, macrophages and CD4 T cells, but not for fibroblasts or pericytes. Eight cell groups are present in both fat depots. And 1,799 of 2,144 annotated human secreted proteins are present in the data.

Two caveats. No numeric minimum is defined in the notebook, although that is its purpose; the only threshold in the code is a display filter at 30 cells. And "memory CD4" is defined as all CD4 T cells except those labelled naive, which includes 114 cells labelled central memory, 95% of them from tissue, whose identity is uncertain for the reason given in 3.3.


#### 3.5 T-cell adaptation and MHC survey 
**What it does.** Tests whether memory T cells group by tissue class, finds the genes behind it, controls for the alternative explanations, and surveys antigen-presentation genes across all cell types.

**Tools.** scanpy, PyDESeq2, scipy (hierarchical clustering), numpy (permutation testing).

**Results**
1. Blood was dropped as a baseline from the data, not from preference. Only 10 memory CD4 T cells were identified in blood. That is implausibly few for an adult, and two explanations are available: the naive/central-memory split described in 3.3 may have merged central-memory cells into the naive group, and the blood capture is severely lymphocyte-depleted (154 T cells, 14 B cells and 120 NK cells among 8,197 blood immune cells, against 5,446 neutrophils). Either way a blood-versus-tissue contrast would have compared naive with memory cells and "confirmed" residency for a trivial reason, since several residency genes are also naive-cell genes.
2.  Two analyses had to be rebuilt. Selecting variable genes the usual way gave unstable results — the two muscle samples correlated −0.023 at full depth but +0.270 at matched depth, opposite conclusions from nearly the same cells, because selection was dominated by the much larger gut samples. And correlations tracked cell number almost perfectly, so depth was masquerading as biology. Fixing the gene set to genes with at least 10 counts in every sample (2,427 genes), and subsampling all samples to 55 cells, the size of the smallest, stabilised both, at the cost of retaining mostly broadly expressed genes and discarding most of the data. The second diaphragm lane (21 memory cells) fell below the 30-cell minimum and was excluded.
3. Intestinal samples group together, but the size of the effect depends on the gene filter. The original filter gave a within-class minus between-class correlation gap of 0.092 (0.077 without same-organ pairs). Other original variants gave gaps of 0.079–0.108. In a check added after unsealing, requiring only a nonzero count in every sample, with the same gene exclusions, lowered the gap to 0.050 (0.042 without same-organ pairs). Because samples come in same-organ pairs, the organ-level test has only three possible splits. Intestine against fat and muscle ranked first with both filters (p = 0.333, the smallest possible value), so the result is descriptive. The previously reported p = 0.028 shuffled samples individually and is withdrawn. Both "barrier" tissues are intestine, which also differs from fat and muscle in dissociation protocol and ambient composition, so barrier status cannot be separated from organ identity.
4. Anatomical proximity does not make mesenteric fat gut-like. Mesenteric fat sits against the intestine, so its T cells were predicted to resemble gut T cells more than subcutaneous ones do. No difference was detected: mean correlation with gut is 0.852 versus 0.847, and the direction flips depending on the analysis. With one sequencing library per depot this is a null result rather than a refutation, and the three analyses are three views of the same two libraries, not three independent tests.
5. The first differential expression result was entirely ambient RNA, and the top genes were epithelial and stromal markers, not T-cell biology.
6. After filtering, the class difference includes egress and homing genes. KLF2 and S1PR1 are higher in fat and muscle T cells, although S1PR1 is detected in only 10–15% of them, against 1–2% in gut. Gut T cells instead show higher expression of the homing receptors CCR9, associated with the small intestine, and GPR15, associated with the colon. The link between CCR9 and its ligand from small-intestine epithelium comes from prior literature; it was not tested here. 
7. The ordering of residency scores is small intestine > large intestine > fat > muscle, with limits. The ordering holds only when CD69 is excluded, because CD69 is both a residency marker and a gene induced by dissociation, and fat and muscle were the most stressed tissues. Comparing only cells matched for stress level, gut sits above fat and muscle in every one of six stress bins, but the fat-versus-muscle step reverses in two of the six, and muscle's score rises steadily with stress. The ordering is also an ordering of population averages, which a mixture of two populations in differing proportions would reproduce.
8. Whether these are tissue cells or partly blood cells in vessels is unresolved. Fat and muscle are highly vascularised and were not perfused, so circulating T cells would contribute a similar profile. The cells have lost SELL and CCR7, but that only excludes naive and central-memory cells: circulating effector-memory cells also lack both while retaining KLF2 and S1PR1, which is the profile reported here. Several of the genes up in fat and muscle point the same way — KLRG1, LEF1, GZMK — and KLRG1 is detected in 50% of fat CD8 T cells against 4–6% in gut. A per-cell check shows circulating and residency scores anticorrelated at −0.30 within fat and muscle, which is what a two-population mixture looks like. The blood comparator available here is a naive reference, so the contrast that would settle it was not possible. CD69 was detected in 90% of these blood reference cells, so CD69 alone cannot establish tissue residency. The genes that do separate fat T cells from that blood reference are CXCR6 (35% against 2%), RGS1 and ITGA1; ITGAE does not, being detected in 13–25% of cells in all four tissues and in 16% of the blood reference.
9. The pattern is consistent in CD8 T cells, where stress happens to be equal across the three usable tissues, so no correction is needed. This is the same donor and the same tissues, so it is consistency rather than independent replication — but the CD4 and CD8 assignments in fat agree completely with the reference (section 3.7), so lineage confusion does not explain it. Two residency flavours emerge: intraepithelial cells in gut, and a GZMK⁺ population in fat, the latter sharing a marker profile with circulating effector-memory cells.
10. No tissue-specific difference was detected in CD69, ITGAE, CXCR6 or PDCD1, while the egress module and the homing receptors vary. This is non-significance in an underpowered test rather than demonstrated invariance: KLF2 also classifies as invariant in the same test while being one of the top class-discriminating genes in point 6, and the only gene that comes out small-intestine-specific is CD160, not CCR9.
11. Antigen presentation is dominated by cell type, modulated by tissue. Class II scores span a wide range between cell types and generally smaller ranges within a cell type across tissues, although some differences are appreciable (pericytes, 0.11 against 0.36). The notable result is that vascular endothelium in fat and muscle carries more class II transcript than the resident macrophages beside it (0.96–0.99 against 0.40–0.52), with the transcription factor CIITA detected in 12–26% of endothelial cells. At the individual-gene level, HLA-DRA, HLA-DRB1, HLA-DPA1, HLA-DPB1 and CD74 were also higher in endothelium than in macrophages in both tissues; HLA-DMA was similar. Three qualifications: those macrophages also score lowest on class I (1.86–1.96 against 2.55–2.63), so part of the gap reflects library composition rather than class II specifically; the measurement is transcript, not surface protein, and nothing here addresses co-stimulation; and the fat macrophage group contains both the LYVE1⁺ perivascular and lipid-associated subtypes without being split, so the low signal cannot be attributed to the LYVE1⁺ subtype as originally claimed.

<img width="1016" height="567" alt="cd4_sample_dendrogram" src="https://github.com/user-attachments/assets/ae3523f1-f387-46cf-b103-b7627ac9b5b3" />


#### 3.6 Secretome analysis
**What it does.** Takes every annotated secreted protein as the search space, maps each one to a producing cell lineage, compares the same cell types between fat and muscle, and compares the two fat depots.

**Tools.** scanpy, PyDESeq2, UniProt secreted-protein annotation.

**Results**
1. About half of the expressed secreted genes passed the specificity filter(fat: 652 of 1,287; muscle: 526 of 1,224). Passing identifies a leading lineage, not a confirmed source. Expected sources appeared for complement (myeloid cells), von Willebrand factor (endothelium), granzymes (lymphocytes) and decorin (stroma; passing in fat but not muscle). ADIPOQ passed in fat with pericytes as the leading source, and LEP passed in muscle with macrophages. Both are typically adipocyte genes, and adipocytes were not captured; ambient RNA is a likely but untested explanation. CCL21 was not assigned: lymphatic endothelial cells were captured (15 in fat, 19 in muscle) but fell below the 30-cell minimum, and the leading remaining profile in fat (neutrophils) did not pass.
2. The first specificity metric was wrong and had to be replaced. Comparing a gene's top cell type against the runner-up penalised anything shared by two related populations: lymphocyte genes scored as non-specific purely because both CD4 and CD8 T cells were present. Comparing against the best cell type from a different lineage fixed the controls and raised the attributable set by half in fat (433 to 652) and by 13% in muscle (467 to 526). This change was made after seeing the results, and is reported as such.
3. Two hypotheses were tested and not supported. Specificity does not fall with abundance, and a lineage's secretome does not become harder to attribute the more that lineage dominates the sample. Both correlations are weak and computed over eleven lineage-tissue points (−0.19 and −0.30), in the direction the hypotheses predicted, so this is an absence of support rather than a refutation. What appears to govern attributability is how distinctive a lineage's secretory program is: immune lineages score highest because chemokines and granzymes are made by nothing else, while stromal, mural and vascular cells all produce overlapping matrix proteins. Small pseudobulk profiles (35–146 cells) also bias the top-profile selection, which may inflate specificity for the smallest groups.
4. Tissue adaptation appears cell-type-specific rather than tissue-wide. Of the secreted genes differing between fat and muscle in endothelial cells, macrophages and CD4 T cells, only two are shared by all three, and both are heat-shock genes. None is shared in the fat direction. This is an overlap of thresholded lists with few replicates, so it does not establish that no shared signature exists. The only shared genes in these lists were heat-shock genes. A later comparison of fold changes is reported in section 3.8.
5. Stress and digestion genes make up a sizeable fraction of every muscle-up set and none of the fat-up sets, but two things qualify this. One of the three fat-up sets (CD4 T cells) is empty, so it is trivially stress-free. And the list of digestion-induced genes used for flagging was assembled without a cited source and closely mirrors the macrophage muscle-up list, so it may encode the result it tests. An initial stress control was circular by construction: the gene sets were defined as differing between tissues, and stress also differs between tissues and recomputing it within each tissue separately broke the circularity; the pooled comparison that the within-tissue version supposedly reverses was not computed, so that claim is withdrawn. Within-tissue correlations were mixed. For the muscle-up sets, they were +0.33 within fat and −0.27 within muscle for endothelium, +0.50 and −0.02 for macrophages, and +0.19 and +0.64 for CD4 T cells. These results do not show a consistent relationship with stress.
6.The fat macrophage secretome difference may reflect subtype composition. Fat macrophages carry a coherent lipid-handling secretome, and it contains no stress-flagged genes. But the fat macrophage group includes the lipid-associated subtype while the muscle group contains only LYVE1⁺ cells, and the fat-up genes are the genes that defined that subtype two notebooks earlier.The original secretome interpretation did not include a within-subtype comparison, so it cannot separate tissue adaptation from composition.
7. The two fat depots give the opposite answer to the two tissues. Unlike the preceding secretome comparisons, this depot analysis used well-expressed genes across the genome and was not restricted to secreted genes. They differ by a set of developmental positional genes — genes that record where in the body a tissue formed — shared across nearly every cell type, and these fell out of a comparison using nothing but the depot label parsed from a file name. 44 well-expressed genes shift consistently across six or more cell types, four of them immunoglobulins. The programme is concentrated in the mesenchymal compartment, so the signal in immune cell types is largely spill from mesenchymal producers, but it is not strictly confined there: GATA6's top source in subcutaneous fat is CD8 T cells and CETP's is endothelium in both depots. With one library per depot, depot and library effects cannot be separated, and the result is credible mainly because the genes match prior knowledge of adipose positional identity.
8. Cell-type-specific depot differences are not supported. The number of apparently depot-specific genes scales broadly inversely with how many cells that type has, so it tracks sampling noise rather than biology. The relationship is not monotonic — adipose progenitors have 1,125 cells and 68 such genes, against 13 for macrophages at 285 cells — and no correlation coefficient was computed, so "broadly inverse" is as much as the data support.
9. One analysis is withdrawn. An attempt to estimate ambient load per cell type using adipocyte and myofibre tracer genes is unsound, because several tracers (PLIN1, CIDEC, GPD1, AQP7, LIPE) are genuinely expressed by captured preadipocytes and adipose endothelium. The resulting "ambient load" therefore partly measures cell identity, and the genes it flags as soup-driven are basement-membrane genes made by those same cells. It is not used downstream.


**Secretome: ambient contribution per gene, per library**
<img width="1615" height="490" alt="secretome_margin" src="https://github.com/user-attachments/assets/b5e7d6a8-132a-4545-b31d-0c3d658f7c2f" />

**Mesenchymal correlation**
<img width="2128" height="1397" alt="h3_mesenchymal_correlation" src="https://github.com/user-attachments/assets/734e46e9-55d9-40fc-bfbb-e95d074138a7" />


#### 3.7 Validation
**What it does.** Opens the withheld annotations for the first time and compares them to the blind labels using the metric and mapping fixed in advance, then validates three earlier steps of the pipeline against reference metadata that was sealed with the labels.

**Tools.** pandas, scikit-learn (adjusted Rand index, normalised mutual information), seaborn.

**Results** Of 44,847 analysed cells, 528 were excluded as probable cell pairs and 605 had no acceptable reference label in the committed mapping (584 of them glia, see section 6), leaving 43,714 evaluable. 91.2% of those carry a reference label inside the allowed set for their analysis label. The comparison is against hand annotation throughout: all 43,714 evaluable cells carry the authors' manual-annotation flag.
The same figure averaged by cell group is 78.4%, across 32 groups, with six below 50%. The two numbers answer different questions. The first asks: pick a cell at random, how likely is the blind label compatible with the expert one? The second asks the same of a randomly chosen cell type. They differ because the large groups are accurate and most of the disagreement sits in small ones. Both are reported, because a pipeline could score 91% by getting the abundant cell types right while systematically misreading every rare one.
The annotation step adds information rather than relabelling. Two standard measures of whether two labellings group the same cells together — the adjusted Rand index and normalised mutual information, both running from 0 for random to 1 for identical — were computed against the reference.

The clusters carry exactly the reference's number of labels while the annotation uses fewer. Since NMI is the less sensitive of the two to how labels are partitioned, +0.030 is the conservative estimate of what the annotation added.
The lineage assignment validates at ARI 0.824 against the reference's four-compartment grouping. Most of the residual difference is vocabulary: the reference has no muscle or neural compartment, so muscle cells and glia have nowhere to go, and it files mural cells under stromal where this analysis filed them under vascular. One block is a reference inconsistency rather than a disagreement: 1,265 fat cells carry the cell-type label "Mesenchymal stromal" while being assigned to the immune compartment, so the reference's two annotation columns contradict each other for those cells, and the lineage comparison is penalised accordingly.
Quality control agrees closely, and on the decision that mattered most. The published object applies exactly one exclusion criterion — erythroid and platelet cells, 1,723 of 47,923, confirmed as a one-to-one correspondence with its retention flag — and no doublet, mitochondrial or outlier filtering. The haemoglobin threshold set here from the distribution, with no reference to those flags, recovers 1,628 of them, 94.5%. A further 1,448 cells were removed here on doublet and within-cluster outlier grounds, criteria the published object does not apply, and 95 erythroid/platelet cells were retained because platelets were annotated as a population in their own right. The decision not to apply a fixed mitochondrial threshold agrees with the published object, which also retains the high-mitochondrial intestinal epithelium.
The nearest-neighbour recovery of 460 immune cells from the epithelial lineage holds up, and its confidence score is calibrated. Those cells agree with the reference at 84.3%, below the overall figure as expected for difficult assignments. Agreement is 64.5% below confidence 0.5, 85.8% above it, and 96.1% at full confidence — so the procedure recovered most of them correctly and the score identifies the ones it did not.

#### 3.8 Checks added after unsealing

These analyses were added after the reference labels were opened. They do not change the original labels or benchmark results.

1. Gene-filter sensitivity: with the original exclusions, the intestinal grouping gap was 0.092 using at least 10 counts and 0.050 using more than 0 counts. Changing the exclusion list changed the gap by less than 0.001 at either cutoff.
2. Fat–muscle fold changes: endothelial cells, macrophages and CD4 T cells (including naive cells) showed modest agreement (Spearman 0.29–0.42 across comparisons and gene sets; 58–69% of genes changing in the same direction). Diaphragm lanes were merged, giving two samples per tissue. This does not show whether the agreement is biological or technical.
3. Endothelium:** only fat and muscle had enough cells. Correlations were 0.93 within fat, 0.82 within muscle and 0.49–0.74 between them. This cannot test whether fat and muscle are the most distinct of all tissues.
4. Epiregulin: EREG detection in macrophages was about 27% in fat, 44% in muscle, 79% in large intestine (19 cells) and 82% in small intestine (39 cells). This comparison is descriptive, and EREG is also on the digestion-gene list.
5. Proliferation: MKI67/TOP2A detection was highest in transit-amplifying cells (77% in small intestine, 58% in large intestine). This is partly circular because these genes informed annotation. No colonic stem or progenitor population was identified.
6. IgA: among captured IgA-dominant plasma cells, 504 of 642 (79%) came from the intestines. This does not measure their abundance in intact tissue.


### 4. The ambient RNA problem
When tissue is dissociated into single cells, some cells break open and spill their RNA into the buffer. Every droplet then captures a little of that free-floating material along with its own cell, so each cell's profile carries a trace of whatever was most abundant in the sample. Each tissue's soup has its own composition.
1. Unfiltered, the first cross-tissue T-cell contrast returned epithelial and stromal genes — not T-cell biology, but each tissue's dominant ambient transcripts. A cross-tissue comparison of one cell type can silently become a comparison of which other cell type dominated each sample.
2. The supplied decontX correction is insufficient here. It removes only 0.5–2.7% of counts per sample, and after correction the worst epithelial contaminant still appeared in a T-cell contrast at a log₂ fold change of about 8 — roughly a 300-fold apparent difference, driven entirely by sample composition.
3. A per-library "foreign margin" was built instead: a gene's level in the target cells minus its level in the other cells that shared the same sequencing channel. A gene genuinely expressed by the target cells should not be higher in everything else drawn from the same droplet pool. Threshold sensitivity showed a smooth continuum with no natural cutoff, so the margin is reported per gene rather than applied as a hard filter. The interpretable set is the intersection of both defences: 748 of 1,072 differentially expressed genes. The two approaches disagree about 187 genes — 163 that decontX keeps and the margin flags, 24 the reverse — so neither is sufficient alone. The margin is a heuristic with no ground truth to validate it against; it is a second, independent line of defence rather than a correction.
4. Ambient RNA from a cell type present in the data looks concentrated in that cell type; ambient from a cell type never captured looks uniform across everything. The second case is the harder one, and uniformity alone cannot identify it, since a gene genuinely expressed by many cell types also looks uniform. What does the work is prior knowledge of the source. In these samples the suspicious uniform genes are immunoglobulins and haemoglobin, each made by exactly one cell type — plasma cells and red blood cells — neither is a substantial annotated population in fat (13 plasma cells were captured). A uniform gene with no single known source cannot be classified this way and is left unresolved. Section 3.6, point 1, gives two examples, ADIPOQ in fat and LEP in muscle, where genes passed attribution with biologically unlikely sources.


### 5. New relative to Tabula Sapiens paper
TSP14 is part of the published dataset, and one of that paper's analyses uses this donor. Where this analysis agrees with theirs, that is method concordance on the same cells, not independent replication.

**Recovered independently (their findings, reached blind and by a different route):** CCR9 and GPR15 as the region-specific gut T-cell trafficking receptors; endothelial cells clustering by tissue, with fat and muscle most distinct; macrophages shared across tissues with subtle differences including epiregulin; the intestinal proliferative hierarchy; and IgA plasma cells concentrated in the gut.

**Absent from the paper, and new here:**
1. Adipose depot identity. The paper treats fat as one tissue. Separating mesenteric from subcutaneous recovers a developmental positional programme, concentrated in the connective-tissue compartment, in two depots of the same person. A specific prediction, that fat lying against the intestine would host more gut-like T cells, was not borne out, though with one library per depot that is a null result rather than a refutation.
2. T-cell adaptation across four tissues. The paper compares T cells between the two intestines only. Extending to fat and muscle shows that population-average residency and egress profiles are ordered small intestine > large intestine > fat > muscle, and that fat and muscle T cells retain the machinery for leaving a tissue that gut T cells have switched off. Whether this is graded residency or a mixture of resident and intravascular cells in differing proportions is unresolved (3.5, point 8).
3. The secretome as a category. Which cell lineage produces which secreted protein in each tissue, and the finding that no secreted gene differing between fat and muscle was shared across all three testable cell types except two heat-shock genes.
4. MHC class II distribution across cell types, including vascular endothelium carrying more class II transcript than the macrophages beside it, with the qualifications in 3.5, point 11.
5. The ambient RNA findings in section 4, which bear on how such atlases are processed rather than on this donor specifically.
6. Limits of the reference metadata itself (section 6): a cell type its vocabulary cannot express, several hundred cells whose functional programme contradicts their label, and an internal inconsistency between two of its annotation columns.


### 6. Validation of labels
Where the marker evidence favours the blind call. Two cell types are at issue and they do unrelated jobs. Paneth cells are the gut's antimicrobial factories: their function is to secrete defensins, and making them is what the cell is for. BEST4⁺ cells are a rare sensory cell type handling ion and pH chemistry. The two have non-overlapping marker sets, so the question is decidable rather than a matter of naming.

The reference labels 976 of this analysis's 1,063 BEST4⁺ cells as Paneth cells, 799 of them specifically as Paneth cells of large-intestine epithelium. In those cells the defensins DEFA5 and DEFA6 are detected in 5.4% and 1.0% of cells and REG3A in 0.3% — background levels — while BEST4, CA7 and SPIB are detected in 89–95%. The 18 cells this analysis called Paneth, which the reference calls small-intestine goblet cells, show the exact inverse: DEFA5 and DEFA6 in 100% of cells, REG3A in 94%, and no BEST4 programme. Each population runs one programme and not the other. Paneth cells can appear in the colon through metaplasia, which makes the reference's label reasonable a priori, but metaplastic Paneth cells still make defensins, so the functional evidence settles it rather than the location.

Where the reference has no vocabulary for the cell type. 584 cells were annotated as glia on SOX10, PLP1 and S100B. The gut has its own nervous system running through the intestinal wall, and enteric glia are the cells that support it — an expected population here, and nothing to do with brain tissue. The reference's 37-label vocabulary contains no neural or glial category at all, and assigns 553 of these cells to monocytes. The distribution rules that out independently: all 584 sit in the intestines (524 large, 60 small) and none in blood, whereas monocytes in this donor are blood-dominated. These cells were excluded from the primary metric because the committed mapping had no acceptable reference label for them. Scoring them as disagreements instead gives 90.0% rather than 91.2%; both are reported.

Where the difference is granularity, not error. Smooth muscle cells and pericytes map to the reference's broader fibroblast category (314 and 207 cells); stem and transit-amplifying cells map to enterocyte labels (427 and 37). Neither vocabulary is wrong, and the reference is simply coarser in those compartments.

Where the analysis had already flagged the ambiguity. Platelets were labelled "platelet, neutrophil-associated" here because platelet markers co-occurred with neutrophil genes; the reference calls 388 of 479 neutrophils. Both describe the same observation.

Disagreements that remain unresolved. 26 of 69 enteroendocrine cells carry an enterocyte reference label. Unlike the cases above this is not a resolution difference — enteroendocrine cells are a distinct secretory lineage — and no marker evidence was gathered to adjudicate it. 39 of 116 myofibres map to mesenchymal stromal. CD4 and CD8 assignments cross over in 471 and 368 cells; the crossover is concentrated in the gut populations where unconventional CD4/CD8 phenotypes are expected (5–10% of the gut groups), absent in fat (none of 492 CD4 and none of 192 CD8 cells), and highest in the small muscle CD4 group at 14% of 146 cells.

Populations recovered blind with near-complete agreement. Regulatory T cells, 94 cells at 98.9% — the population an external classifier flagged as missed, which marker genes then confirmed and which was split out, so the held-back labels close that loop. γδ T cells, 413 cells at 99.8%.

One disagreement is self-inflicted and was left in place. "Paneth cell" was deliberately not accepted as a reference equivalent for BEST4⁺ cells when the mapping was written. Allowing it would have raised the headline figure from 91.2% to 93.4%. The mapping was committed before unsealing and was not revised, which is the only reason the number means anything.

<img width="2573" height="1954" alt="validation_confusion_compact" src="https://github.com/user-attachments/assets/afd226f5-6a98-4959-b7c1-6d66a293a658" />


### 7. Conclusions 
1. Intestinal memory T cells differ from fat and muscle memory T cells, and the genes behind the split are about tissue retention and homing. The separation is at the statistical floor this design permits and is the strongest of the three groupings the sample structure allows. Whether tissue class matters beyond organ identity cannot be determined here, because both barrier tissues are intestine and differ from fat and muscle in dissociation protocol as well as in barrier status.
2. Fat and muscle T cells retain the egress machinery that gut T cells have switched off, and population-average residency scores are ordered small intestine > large intestine > fat > muscle. Whether that ordering reflects graded residency within cells or differing proportions of resident and intravascular cells is unresolved: the tissues were not perfused, and several of the genes distinguishing fat and muscle T cells are also markers of circulating effector-memory cells. The pattern appears in CD8 T cells as well, and the CD4/CD8 lineage separation in fat is confirmed by the reference, but this is the same donor and the same tissues, so it is consistency rather than replication.
3. Tissues and depots differ in different ways, and the same pipeline produced both answers. Between fat and muscle, no secreted gene differed in all three testable cell types except two heat-shock genes, so what shared signature exists was not detected — which, with few replicates, is not the same as showing there is none. Between two depots of the same tissue, one positional programme is shared across nearly every cell type and concentrated in a single compartment.
4. A specific prediction about mesenteric fat was tested and not supported. The difference in similarity to gut between the two depots is 0.852 against 0.847 with the direction unstable, which is a null result on one library per depot rather than a refutation, and says nothing general about anatomical proximity.
5. Vascular endothelium carries more class II transcript than the macrophages beside it, in both fat and muscle. The measurement is transcript rather than surface protein, part of the gap reflects those macrophages' low class I signal and hence library composition, and the fat macrophage group was not split by subtype, so the result cannot be attributed to the LYVE1⁺ subtype.
6. Published corrections need testing, not trusting. The ambient-RNA correction supplied with this dataset removes 0.5–2.7% of counts and leaves contamination large enough to dominate a cross-tissue comparison. A comparison against the other cells sharing each library flags much of what it leaves behind, though as a heuristic without ground truth rather than as a correction.
7. A reference is not a clean standard either. Validating against published labels assumes the labels are the ground truth. Here the reference's vocabulary contains no category for an expected intestinal cell type, several hundred cells carry a label their functional programme contradicts, and two of its annotation columns disagree with each other for 1,265 cells. None of this makes the reference unusable; it does mean "agreement with the reference" is a comparison between two annotations rather than a measurement of accuracy.
8. The blind design worked, and it is what made the disagreements usable. Annotation performed without the published labels agreed with hand annotation for 91.2% of evaluable cells and 78.4% of cell groups, and added measurable information over the clustering it was built from. Three disagreements are cases where the marker or distribution evidence favours the blind call. Had the annotation been checked against the labels as it was built, those three would most likely have been "corrected" into agreement. Quality control reached independently recovered 94.5% of the published object's only exclusion criterion and agreed with it on the most consequential threshold in the pipeline.


### 8. Limitations
**Design**
1. One donor. Replicates are sampling sites and lanes within one person, so every result describes this donor's tissues and none of it generalises to humans.
2. Tissue is confounded with tissue processing. Each tissue was dissociated differently, so part of any difference is handling. Stress was scored, excluded from clustering, flagged in results and controlled by stress-matching, which bounds the problem but does not remove it.
3. The donor's immune system was probably not at baseline. Blood shows marked lymphopenia (154 T cells among 8,197 immune cells), immature neutrophils, activated neutrophils in fat, and plasma cells outnumbering B cells fourteen-fold. This is consistent with systemic stress, critical illness or glucocorticoid exposure, all common in a deceased organ donor. "Healthy" is taken from the study metadata and cannot be verified from the data.
4. "Barrier" means intestine here. No other barrier site is included, so barrier status cannot be separated from organ identity, and the two intestines also share a dissociation protocol and an ambient composition that fat and muscle do not.
5. Agreement with the source paper is method concordance on the same cells, since TSP14 is in that dataset and one of its analyses uses this exact donor.

**Statistics**
1. Eight pseudobulk samples give a permutation floor of p = 0.028, so the main structural test is at its ceiling by construction. The null also treats all 35 splits as exchangeable while the samples come in same-organ pairs; only three splits keep those pairs together, so the effective resolution is coarser than the p-value suggests.
2. Only three cell types had channel replication on both sides of the fat–muscle comparison, and the two diaphragm lanes are technical replicates of one suspension yet enter the differential expression as separate replicates, so those p-values are optimistic.
3. One library per adipose depot, so depot and library effects cannot be separated by replication; the internal control across shared cell types is a substitute, not a solution.
4. Muscle is the weakest arm: few memory CD4 T cells, the highest stress score, the only tissue where residency correlates positively with stress, and 14% of its CD4 T cells carry a CD8 reference label — the highest rate of any group, in the smallest group used for the fat–muscle comparison.
5. Stress-matched comparisons use only the upper half of the stress range, where all four tissues overlap, so they say nothing about low-stress cells. Within that range the fat-versus-muscle ordering reverses in two of six bins.
6. Claims of invariance are non-significance in an underpowered test. KLF2 classifies as invariant across tissues in the same test that identifies it as a top class-discriminating gene elsewhere in the analysis.
7. The CD8 T-cell comparison is descriptive. No pseudobulk test was run, and muscle has too few CD8 T cells (29) to contribute, so the comparison spans three tissues.
8. Two analytical choices were made after seeing results: the specificity metric in 3.6 and the digestion gene list used for flagging. Both are flagged where they occur.

**Scope**
1. The cells that define each tissue's secretome are absent. Adipocytes are floated off with the stromal vascular fraction and myofibres are too large for droplets, so the secretome described here is the stromal-vascular one. mRNA also indicates secretory potential, not secreted protein.
2. Composition is capture composition. Gut macrophages, dendritic cells and blood lymphocytes are all systematically under-represented by this protocol, and the upstream 2,500-UMI pre-filter further depleted cell types with naturally low RNA content before the data arrived.
3. Macrophage tissue adaptation was not isolated from subtype composition. The fat group contains the lipid-associated subtype and the muscle group does not, so the comparison in 3.6 measures composition rather than adaptation.
4. Cluster labels encode interpretations. "Resident memory" rests substantially on CD69, which is also dissociation-induced; the naive/central-memory split rests on markers both subsets share; several stromal clusters are named after the library they came from. These were not renamed after the later analyses.
5. Blinding was procedural rather than absolute. The published annotations were inspected once while assembling the data — category names, not cell-level labels — and the reference file's harmonised columns were derived from those labels before analysis. This is disclosed rather than claimed otherwise.
6. No dendritic cells were annotated anywhere, and no colonic stem or progenitor population was identified, although both are expected; gut regulatory T cells are also present at a lower fraction than the literature would suggest.
7. Not yet replicated in an external multi-donor atlas.


### 9. References
**Data**
The Tabula Sapiens Consortium. The Tabula Sapiens: a multiple-organ, single-cell transcriptomic atlas of humans. Science 376, eabl4896 (2022). doi:10.1126/science.abl4896

UniProt Consortium. UniProt: the Universal Protein Knowledgebase. Secreted-protein annotation retrieved via keyword KW-0964 (reviewed human entries), accessed 2026-10-11. https://www.uniprot.org

**Tools**
1. Wolf, F.A., Angerer, P. & Theis, F.J. SCANPY: large-scale single-cell gene expression data analysis. Genome Biology 19, 15 (2018). doi:10.1186/s13059-017-1382-0
2. Virshup, I. et al. anndata: Annotated data. (AnnData / scverse).
3. Wolock, S.L., Lopez, R. & Klein, A.M. Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data. Cell Systems 8, 281–291 (2019). doi:10.1016/j.cels.2018.11.005
4. Traag, V.A., Waltman, L. & van Eck, N.J. From Louvain to Leiden: guaranteeing well-connected communities. Scientific Reports 9, 5233 (2019). doi:10.1038/s41598-019-41695-z
5. McInnes, L., Healy, J. & Melville, J. UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction. arXiv:1802.03426 (2018).
6. Korsunsky, I. et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nature Methods 16, 1289–1296 (2019). doi:10.1038/s41592-019-0619-0
7. Domínguez Conde, C. et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. Science 376, eabl5197 (2022). doi:10.1126/science.abl5197 (CellTypist)
8. Muzellec, B., Teleńczuk, M., Cabeli, V. & Andreux, M. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. Bioinformatics 39, btad547 (2023). doi:10.1093/bioinformatics/btad547
9. Love, M.I., Huber, W. & Anders, S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15, 550 (2014). doi:10.1186/s13059-014-0550-8
10. Pedregosa, F. et al. Scikit-learn: Machine Learning in Python. Journal of Machine Learning Research 12, 2825–2830 (2011).
11. Yang, S. et al. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biology 21, 57 (2020). doi:10.1186/s13059-020-1950-6 (Applied to the data by the original authors; evaluated and found insufficient here — see section 4.)
12. IPD-IMGT/HLA Database. Allele statistics. https://www.ebi.ac.uk/ipd/imgt/hla/about/statistics

**Gene sets**
1. van den Brink, S.C. et al. Single-cell sequencing reveals dissociation-induced gene expression in tissue subpopulations. Nature Methods 14, 935–936 (2017). doi:10.1038/nmeth.4437 (dissociation-stress gene set, human orthologs)
2. Kumar, B.V. et al. Human Tissue-Resident Memory T Cells Are Defined by Core Transcriptional and Functional Signatures. Cell Reports 20, 2921–2934 (2017). doi:10.1016/j.celrep.2017.08.078 (source for the core tissue-residency markers; the gene set used here was assembled from published TRM markers rather than copied verbatim from a supplementary table)
3. Marker genes used for annotation are canonical and are recorded per cluster with their evidence alongside the labels.

**Data access.** Tabula Sapiens is public. No raw or processed data are redistributed here; see the Tabula Sapiens portal for access terms.
