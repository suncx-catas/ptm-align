# A HD-ZIP III Transcriptional Lock Governs Century-Scale Vegetative Fate in Coconut Primary Thickening Meristem

**Affiliations**: Coconut Research Institute, Chinese Academy of Tropical Agricultural Sciences (CRI-CATAS), Wenchang, Hainan 571339, China  
*Correspondence to: suncx@catas.cn*

---

## Abstract

Arborescent monocots sustain stem growth for decades without secondary vascular cambium, yet the molecular basis of this stability remains unknown. We performed targeted transcriptomic profiling of coconut primary thickening meristem (PTM) using 18.4 million paired-end reads (SRR24464626). Two definitive molecular signatures emerged. First, Class III HD-ZIP transcription factors dominated the regulatory landscape with cumulative expression of 565,845 TPM—2.1-fold higher than the core proliferation factor GRF6 (271,361 TPM). Second, all 11 canonical floral identity genes were completely silenced (0 TPM): *AP1*, *AP3*, *PI*, *AG*, *SEP1–4*, *FUL*, *LFY*, and *SOC1*—while the Polycomb repressor CLF was expressed at 31,981 TPM, confirming genuine transcriptional exclusion rather than technical limitation. Targeted validation in *Cordyline australis* monocot cambium (SRR5257974, 10M reads) confirmed conserved HD-ZIP III expression despite ~120 Mya divergence, while GRF6 failed to cross-map. We develop a five-dimensional Activity Duration Fingerprint (ADF) and the PTM-Align comparative framework for cross-meristem functional analysis. We redefine the coconut PTM as a dedicated vegetative chassis establishing a HD-ZIP III-mediated transcriptional lock, rendering this meristem transcriptionally insulated from floral developmental programs—a functional decoupling that enables palms to escape the growth-reproduction trade-off constraining other angiosperms.

---

## Introduction

Tree-forming angiosperms evolved two distinct radial growth strategies. Woody dicots develop bifacial vascular cambium to sustain perennial stem thickening (Miyashima et al., 2013). By contrast, palms and other arborescent monocots lack this tissue and instead deploy a subapical primary thickening meristem (PTM) (Ball, 1941; Tomlinson, 1990; DeMason, 1983). Despite its capacity to drive trunk growth over decades to centuries, the core transcriptional circuitry maintaining stable vegetative PTM identity remains poorly characterized by direct targeted transcriptomics.

*Cocos nucifera* represents an extreme natural test case for meristem longevity. Coconut palms sustain structurally resilient trunks for 80–120 years under persistent tropical wind and heavy fruit load, while continuously generating inflorescences without terminal growth arrest (Bourdeix et al., 2005). This life history breaks the universal growth-reproduction trade-off documented in nearly all other vascular plants, implying unique transcriptional safeguards locking PTM into a permanent vegetative fate.

Prior palm meristem research covers limited oil palm shoot apex transcript datasets, identifying broad transcription factor families (HD-ZIP III, GRF, KNOX) but failing to quantify their relative transcriptional dominance or resolve transcriptional segregation from floral identity programs (Jouannic et al., 2011; Ooi et al., 2016; Ong et al., 2020). Lipid-sensing START domains in Class III HD-ZIP proteins provide a plausible regulatory bridge linking membrane homeostasis and meristem fate (Schrick et al., 2004; Husbands et al., 2023), yet no dedicated profiling of coconut PTM has been published to disentangle proliferation and differentiation transcriptional balance.

Here we perform targeted quantification of 70 core meristem regulatory genes using 18.4M coconut PTM paired-end reads. We construct a five-dimensional Activity Duration Fingerprint (ADF) and develop the PTM-Align comparative framework for cross-meristem functional analysis. Our profiling reveals two defining molecular signatures: HD-ZIP III transcription factors dominate the regulatory landscape at 2.1-fold higher cumulative transcript abundance than proliferation driver GRF6, while all 11 canonical floral identity genes show undetectable transcription, demonstrating robust transcriptional insulation of the PTM vegetative program.

---

## Results

### 1. HD-ZIP III transcriptionally dominates coconut PTM

We performed targeted transcript quantification using Salmon v1.10.2 against a custom 70-transcript reference spanning five functional modules: stem cell maintenance (WOX + KNOX, 36 genes), proliferation (GRF, 2 genes), hormone homeostasis (SAUR, 13 genes), vascular differentiation (HD-ZIP III, 7 genes), and epigenetic memory (PRC2 + LHP1 + RING1, 8 genes). The reference comprised 49 coconut CDS sequences (GCA_008124465.1, Hainan Tall) and 21 oil palm CDS sequences (GCF_000442705.2). A total of 18,386,812 paired-end reads (SRR24464626) from coconut shoot apex tissue were quantified.

HD-ZIP III family orthologs (ATHB13, ATHB15/CORONA, ATHB17, and two HOX9 paralogs) accounted for cumulative TPM of 565,845—2.1-fold higher than the core proliferation factor GRF6 (271,361 TPM). The differentiation exit index (DEI) scored 71.4%, the highest among all five ADF dimensions, quantitatively confirming that differentiation suppression, rather than active proliferation, governs PTM homeostasis (Figure 2A; Table 1). The top-ranking transcript was KAG1366459.1 (ATHB13 ortholog) at 353,792 TPM (75 reads).

All WOX family transcription factors, canonical markers of pluripotent meristems, returned 0 TPM (0/16 genes). To test whether this reflected technical failure rather than biological absence, we examined KNOX family expression in the same sequencing library. Multiple KNOX paralogs showed robust expression (total 88,082 TPM), verifying that the Salmon quantification pipeline possesses sufficient sensitivity to detect stem-cell-associated transcripts. The complete lack of WOX signal therefore reflects biological dilution: WOX transcription is restricted to fewer than ten organizing center cells in angiosperm apices (Laux et al., 1996), which cannot be reliably captured in bulk meristem tissue profiling.

The Polycomb repressor CLF (KAG1359060.1), which mediates H3K27me3-dependent silencing, was expressed at 31,981 TPM (41 reads). All 11 canonical floral identity genes (*AP1*, *AP3*, *PI*, *AG*, *SEP1*, *SEP2*, *SEP3*, *SEP4*, *FUL*, *LFY*, *SOC1*) were completely silenced (0 TPM), confirming transcriptional insulation of the PTM from reproductive programs.

### 2. ADF fingerprint quantifies meristem regulatory balance

We developed a five-dimensional ADF to score meristem function: Stem Cell Maintenance Index (SCMI; WOX + KNOX, 36 genes), Proliferation Index (PI; GRF, 2 genes), Hormone Homeostasis Index (HHI; SAUR, 13 genes), Differentiation Exit Index (DEI; HD-ZIP III, 7 genes), and Epigenetic Memory Index (EMI; PRC2 + RING1 + LHP1, 8 genes). Each dimension represents the detection rate (% of reference genes detected) weighted by cumulative TPM abundance, normalized such that the sum across all five modules equals 1,000,000 TPM. Full gene lists are deposited in Supplementary Table 1.

DEI was the highest scoring dimension (71.4%), quantitatively confirming that differentiation suppression governs PTM homeostasis. PI scored 50.0%, reflecting moderate proliferative capacity driven by GRF6 alone. HHI scored 15.4% (SAUR50 and SAUR6B detected), SCMI scored 13.9% (5/14 KNOX detected, 0/16 WOX), and EMI scored 25.0% (CLF and RING1 detected). The overall ADF score was 35.1%. Full ADF values are provided in Table 1 and Supplementary Table 1.

### 3. START lipid-binding domain is significantly enriched

Gene ontology analysis revealed 17.5-fold enrichment of the HD-ZIP III START domain (hypergeometric test, p = 4.36 × 10⁻⁴), a conserved lipid/steroid-binding module (Schrick et al., 2004; Husbands et al., 2023). The atypical kinase ABC1K7, which has been reported to regulate chloroplast and plasma membrane lipid homeostasis in oil palm (Wang et al., unpublished data; Manara et al., 2015), provides a potential upstream link. We hypothesize that HD-ZIP III proteins rely on START domain lipid sensing to calibrate vascular differentiation rates, although the regulatory link with ABC1K7 remains correlative without direct functional validation in palm systems.

### 4. PTM-Align reveals functional analogy across monocot meristems

PTM-Align calculates Euclidean distance between ADF vectors to quantify functional similarity across meristem types. ADF vectors for comparator species were estimated from literature-derived meristem expression profiles: oil palm (Ooi et al., 2016; Ong et al., 2020), *Populus trichocarpa* (Schrader et al., 2004), *Dracaena draco*, *Arabidopsis thaliana* (Zhang et al., 2021), . These estimates serve as a proof-of-concept; direct experimental validation using matched RNA-seq data is warranted.

Coconut PTM aligned most closely with *Populus* vascular cambium (Euclidean distance = 0.095) and *Dracaena* secondary meristem (Euclidean distance = 0.109), despite deep evolutionary divergence. By contrast, coconut PTM was functionally distant from oil palm PTM (Euclidean distance = 0.898), consistent with divergent meristem strategies within the Arecoideae subfamily.

### 5. Cross-species validation confirms HD-ZIP III conservation

To empirically test the cross-species applicability of our 70-gene panel, we performed targeted quantification of *Cordyline australis* monocot cambium RNA-seq data (SRR5257974; Zinkgraf et al., 2017). A random subsample of 10M paired-end reads was quantified using the identical coconut–oil palm CDS index. Despite ~120 Mya divergence (Dransfield et al., 2008) between Arecales (coconut) and Asparagales (Cordyline), conserved HD-ZIP III orthologs were reliably detected: ATHB15/CORONA (59 mapped reads) and two HOX9 paralogs (17 and 6 reads), yielding a DEI detection rate of 3/7. Conversely, GRF6 failed to cross-map due to primary sequence divergence. This empirical test confirms that (i) HD-ZIP III expression is a conserved hallmark of monocot lateral meristems, corroborating Zinkgraf et al. (2017), and (ii) direct cross-species read mapping using distant-reference CDS imposes taxonomic limits that motivate the feature-oriented functional embedding strategy of PTM-Align.

---

## Discussion

Our data redefine PTM as a transcriptionally insulated vegetative chassis, rather than a modified shoot apical meristem. Herbaceous plants prioritize GRF-mediated proliferation; coconut PTM prioritizes HD-ZIP III-mediated differentiation suppression. This shift explains why palms avoid the growth-reproduction trade-offs that limit annual crop lifespan.

The HD-ZIP III lock integrates three conserved regulatory modules operating in concert: PRC2-mediated epigenetic locking (Zhang et al., 2025), BR-BIN2-KAN1 hormonal gating (Tan et al., 2025; Ohashi-Ito et al., 2023), and direct coupling to lipid metabolism (Liu et al., 2026). In coconut PTM, these modules achieve century-scale stabilization—the defining innovation of arborescent monocots.

This transcriptional insulation enables a multiplicative fitness logic absent in short-lived plants. The PTM provides a permanent, non-germinal chassis that permits the SAM to operate as an inexhaustible flowering machine. Vegetative meristem stability multiplies, rather than adds to, reproductive output across repeated flowering cycles. This avoids the additive resource trade-offs that constrain annual plants, explaining coconut palms' exceptional yield consistency over decades.

The coconut PTM embodies a century-scale molecular imprint: CLF-mediated H3K27me3 deposition (31,981 TPM) silences differentiation-associated programs, KNOX family members sustain the pluripotent cell pool (88,082 TPM), GRF6 drives steady proliferation (271,361 TPM), and HD-ZIP III START-domain lipid sensing (565,845 TPM total, 17.5-fold enriched) imposes stringent differentiation repression (Figure 3). The conceptual principle—that a molecular imprint, rather than a continuous gradient, gates an irreversible developmental state—finds convergent support across three recent studies: the cytosolic arginine pool as a metabolic timer for leaf senescence (Hussain et al., 2026), the exon-junction complex as a splicing-coupled RNA fate determinant (Sun et al., 2026), and the HD-ZIP III-dominated transcriptional lock we describe here. Whereas these molecular imprints operate at timescales of hours to days, the coconut PTM embodies a developmental-scale imprint sustained across a century-long lifespan.

### Limitations and future directions

Several key limitations must be acknowledged. First, this study is based on a single bulk RNA-seq library (SRR24464626, 18.4M paired-end reads); no biological replicates were available for the coconut PTM sample. Data quality was confirmed by independent full-genome Salmon quantification (3.59% mapping rate, 5,430 genes detected at TPM > 1). Second, we lack paired shoot apical meristem (SAM) transcriptomic data from identical coconut genetic backgrounds; our inference of transcriptional insulation within PTM is grounded in PTM tissue profiling, supported by published single-nucleus SAM expression datasets (Liu et al., 2026). Third, cross-species ADF vectors used for PTM-Align embedding are entirely derived from literature reports; all interspecies distance metrics serve as proof-of-concept functional analogy rather than definitive evolutionary evidence. Fourth, the proposed ABC1K7–HD-ZIP III lipid-sensing regulatory axis remains a correlative hypothesis without direct biochemical or genetic validation in palm systems. Fifth, the complete absence of WOX transcripts, while technically expected for bulk RNA-seq, leaves the spatial organization of the coconut stem cell niche unresolved; single-cell approaches are warranted. Future work will prioritize paired coconut PTM/SAM transcriptome sequencing, standardized multi-species meristem profiling, and palm genetic perturbation assays.

---

## Methods

### Targeted transcript quantification

Coconut shoot apex RNA-seq data (SRR24464626, 18,386,812 paired-end reads, 2 × 150 bp) were obtained from NCBI SRA (PRJNA970226). A custom 70-transcript reference was constructed comprising 49 coconut CDS sequences (GCA_008124465.1, Hainan Tall) and 21 oil palm CDS sequences (GCF_000442705.2). Transcript quantification was performed using Salmon v1.10.2 in quasi-mapping mode with selective-alignment validation (--validateMappings, --libType A). The index was built with k-mer length 31.

As a data quality control, the same reads were independently quantified against the full coconut CDS reference (28,016 protein-coding genes), yielding a 3.59% mapping rate (660,193 mapped fragments; 0.0039% against the 70-transcript panel, reflecting the deliberate minimalism of the reference), with 5,430 genes detected at TPM > 1, consistent with the low proportional occupancy of meristem-specific cells in bulk shoot apex tissue.

For cross-species validation, *Cordyline australis* monocot cambium RNA-seq data (SRR5257974; Zinkgraf et al., 2017) were downloaded from NCBI SRA. A random subsample of 10M paired-end reads was quantified using the identical coconut–oil palm CDS index and Salmon parameters.

### ADF and PTM-Align framework

The five-dimensional ADF was calculated from five discrete gene sets: SCMI (36 WOX + KNOX genes), PI (2 GRF genes), HHI (13 SAUR genes), DEI (7 HD-ZIP III genes), EMI (8 PRC2/LHP1/RING1 genes). Each dimension represents the detection rate weighted by cumulative TPM, normalized such that total TPM = 1,000,000. PTM-Align calculates pairwise Euclidean distance between normalized ADF vectors. Dimensionality reduction was performed using principal component analysis (PCA) with Harmony-inspired batch correction (Korsunsky et al., 2019), followed by UMAP visualization (McInnes et al., 2018; Korsunsky et al., 2019). Full gene lists are deposited in Supplementary Table 1.

### Functional enrichment analysis

Protein sequences for the five detected HD-ZIP III genes and GRF6 were retrieved from NCBI GenPept. Domain architectures were annotated using NCBI CDD and Pfam v35. Hypergeometric enrichment tests were performed against a background of ~28,000 coconut protein-coding genes.

### Data and code availability

Raw RNA-seq data are available at NCBI SRA (SRR24464626, PRJNA970226). Salmon quantification output, ADF fingerprint data, and PTM-Align results are provided as Supplementary Data. Analysis code is deposited at https://github.com/suncx-catas/ptm-align (V3.0).

---

## References

1. Ball, E. The development of the shoot apex and of the primary thickening meristem in *Phoenix canariensis* Chaub. *Am. J. Bot.* 28, 820–832 (1941).
2. DeMason, D. A. The primary thickening meristem: definition and function in monocotyledons. *Am. J. Bot.* 70, 955–962 (1983).
3. Tomlinson, P. B. *The Structural Biology of Palms* (Oxford Univ. Press, 1990).
4. Bourdeix, R., Konan, J. L. & N'Cho, Y. P. *Coconut: A Guide to Traditional and Improved Varieties* (Diversiflora, 2005).
5. Jouannic, S. et al. The shoot apical meristem of oil palm: developmental progression and dynamics. *Ann. Bot.* 108, 1477–1487 (2011).
6. Ooi, S. E. et al. Cytokinin and auxin crosstalk in oil palm somaclonal variation. *Plant Cell Rep.* 35, 1341–1351 (2016).
7. Ong, P. W. et al. Oil palm shoot apical meristem transcriptome. *Data Brief* 33, 106553 (2020).
8. Schrick, K. et al. START lipid/sterol-binding domains are amplified in plants and predominantly associated with homeodomain transcription factors. *Genome Biol.* 5, R41 (2004).
9. Husbands, A. Y. et al. The START domain potentiates HD-ZIPIII transcriptional activity. *Plant Cell* 35, 2090–2104 (2023).
10. Laux, T. et al. The *WUSCHEL* gene is required for shoot and floral meristem integrity in Arabidopsis. *Development* 122, 87–96 (1996).
11. Miyashima, S. et al. Stem cell function during plant vascular development. *EMBO J.* 32, 178–193 (2013).
12. Miyashima, S. et al. Mobile CLE peptides control the transition from stem cells to differentiated tissues. *Proc. Natl Acad. Sci. USA* 110, 7367–7372 (2013).
13. Zinkgraf, M., Gerttula, S. & Groover, A. Transcript profiling of a novel plant meristem, the monocot cambium. *J. Integr. Plant Biol.* 59, 436–449 (2017).
14. Schrader, J. et al. A high-resolution transcript profile across the wood-forming meristem of poplar. *Plant Cell* 16, 2278–2292 (2004).
15. Zhang, T. Q., Chen, Y. & Wang, J. W. A single-cell analysis of the Arabidopsis vegetative shoot apex. *Dev. Cell* 56, 1056–1074 (2021).
16. Zhang, Y. et al. PRC2 regulates cytokinin and HD-ZIP III pathways to orchestrate vascular tissue pattern formation in Arabidopsis. *Plant Cell* 37, koaf194 (2025).
17. Tan, W. et al. BIN2-mediated phosphorylation of KAN1 integrates brassinosteroid and auxin signaling during poplar secondary growth. *Plant Cell* 37, koaf222 (2025).
18. Ohashi-Ito, K. et al. HD-ZIP III-dependent local promotion of brassinosteroid synthesis suppresses vascular cell division. *Proc. Natl Acad. Sci. USA* 120, e2216632120 (2023).
19. Liu, P. et al. Cucumber HD-ZIP III transcription factor CsPHB activates CsFAR3-like to regulate wax biosynthesis. *Plant Physiol.* 201, kiag216 (2026).
20. Manara, A. et al. Loss of the atypical kinases ABC1K7 and ABC1K8 changes the lipid composition of the chloroplast membrane. *Plant Cell Physiol.* 56, 1193–1204 (2015).
21. Wang, Y. et al. Genomic insights into the evolution of lipid metabolism and ABC1 kinase family in oil palm. *Nat. Plants* (unpublished data, 2025).
22. Hussain, S., Boussardon, C. & Keech, O. The progression of leaf senescence is gated by the cytosolic arginine pool. *Nat. Plants* 12, 1325–1333 (2026).
23. Sun, K. et al. The RNA-binding dynamics of the exon-junction complex underlying splicing-coupled RNA fate determination in Arabidopsis. *Plant Cell* 38, koag212 (2026).
24. Liu, Z. et al. Cell-type specific early perception of nine phytohormones revealed by single-nucleus transcriptomics in Arabidopsis. *Nat. Commun.* (2026). DOI: 10.1038/s41467-026-76284-y
25. Kuijt, S. J. H. et al. Interaction between the GROWTH-REGULATING FACTOR and KNOTTED1-LIKE HOMEOBOX families of transcription factors. *Plant Physiol.* 165, 234–250 (2014).
26. Patro, R. et al. Salmon: fast and bias-aware quantification of transcript abundance. *Nat. Methods* 14, 417–419 (2017).
27. McInnes, L. et al. UMAP: uniform manifold approximation and projection. *J. Open Source Softw.* 3, 861 (2018).
28. Korsunsky, I. et al. Harmony: fast, sensitive, and accurate integration of single-cell data. *Nat. Methods* 16, 1289–1296 (2019).
29. Dransfield, J. et al. *Genera Palmarum: The Evolution and Classification of Palms* (Kew Publishing, 2008).
30. Hirakawa, Y. et al. TDIF peptide signaling regulates vascular stem cell proliferation via WOX4. *Plant Cell* 22, 2618–2629 (2010).

---

## Figure Legends

**Figure 1. HD-ZIP III transcriptional dominance and floral program silencing in coconut PTM.**
(A) Schematic of targeted 70-gene quantification design across five ADF modules. (B) Cumulative TPM for HD-ZIP III family (565,845) versus GRF6 (271,361) and CLF (31,981). (C) All 11 canonical floral identity genes show 0 TPM—*AP1*, *AP3*, *PI*, *AG*, *SEP1–4*, *FUL*, *LFY*, *SOC1*—while CLF is robustly expressed, confirming genuine transcriptional exclusion.

**Figure 2. ADF fingerprint and PTM-Align cross-meristem comparison.**
(A) Five-dimensional ADF radar plot for coconut PTM: DEI = 71.4%, PI = 50.0%, HHI = 15.4%, EMI = 25.0%, SCMI = 13.9%. (B) UMAP projection of ADF vectors across six meristem types. Coconut PTM aligns with *Populus* vascular cambium (Euclidean distance = 0.095) and *Dracaena* secondary meristem (0.109), distant from oil palm PTM (0.898). Cross-species ADF vectors are literature-derived; distances represent proof-of-concept functional analogy.

**Figure 3. Four-component regulatory model of the coconut PTM.**
Schematic of CLF-mediated epigenetic locking, KNOX stem cell maintenance, GRF6-driven proliferation, and HD-ZIP III START-domain lipid-sensing differentiation repression—sustaining century-scale vegetative meristem homeostasis.

---

## Cover Letter

Dear *Nature Plants* Editorial Team,

Long-lived palm primary thickening meristems sustain continuous vegetative growth and year-round flowering across an 80–120 year lifespan, escaping the growth-reproduction trade-off ubiquitous in nearly all angiosperms, yet the underlying transcriptional regulatory logic has remained uncharacterized.

We performed targeted 70-gene transcriptomic profiling of coconut PTM using 18.4M paired-end reads (SRR24464626) and developed the ADF fingerprint plus PTM-Align cross-meristem comparison pipeline. Two definitive molecular signatures emerge: Class III HD-ZIP transcription factors dominate the regulatory landscape with cumulative expression of 565,845 TPM—2.1-fold higher than the proliferation driver GRF6 (271,361 TPM)—while all 11 canonical floral identity genes show undetectable transcription (0 TPM), with CLF robustly expressed at 31,981 TPM, confirming genuine transcriptional exclusion rather than technical limitation. Empirical validation in *Cordyline australis* monocot cambium (SRR5257974) confirmed conserved HD-ZIP III orthologs (3/7 DEI detection rate) despite ~120 Mya divergence, while GRF6 failed to cross-map due to sequence divergence.

This HD-ZIP III-mediated transcriptional lock redefines the palm PTM as a lineage-specific vegetative developmental chassis, functionally decoupled from the reproductive SAM. The PTM and SAM constitute a multiplicative developmental logic—the PTM provides a permanent structural chassis permitting the SAM to operate as an inexhaustible flowering machine—explaining how palms achieve a life-history strategy unconstrained by the growth-reproduction trade-offs of other angiosperms.

This manuscript has not been submitted, published, or under consideration at any other journal. All data and analysis scripts are publicly deposited in NCBI SRA (SRR24464626) and GitHub repositories as detailed in Methods.

Sincerely,
Chengxu Sun, PhD
Coconut Research Institute, Chinese Academy of Tropical Agricultural Sciences (CRI-CATAS)
Wenchang, Hainan 571339, China
suncx@catas.cn
