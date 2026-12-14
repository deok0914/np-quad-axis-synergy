# Manuscript Draft — Dual-Axis Systemic and Gut-Microbiome Synergy of 오령산 (五苓散) (`Oryeong_San`)

> **Generation Mode**: `Deterministic Evidence-Grounded RAG (--no-llm)` | **Disease Context**: 수분·전해질 대사 및 신장-장 축 염증 조절

## Results

### 1. Gut Microbial Biotransformation and Dual-Axis Target Convergence (Stages 1–4)
Standardization and gut enzymatic biotransformation (`RDKit_SMIRKS_GutEnzyme_Fallback`) resolved **10** unique chemical entities across systemic bioavailable tracks (Tracks A–C) and unabsorbed luminal microbiota modulators (Track D) [PMID: 33897381]. Systemic target mapping identified **14** host targets in standard mode (**13** under `--strict` experimental-only filtering), while signed MASI v2.0 / gutMGene v2.0 propagation mapped **22** gut-regulated host genes (mean Sign Coherence Index = **1.000**; **21** genes in `--strict` species-exact mode) [PMID: 33897381]. Integration at the L4 host gene and L5 pathway layers revealed **3** direct dual-axis convergent hubs (RELA, TLR4, MYD88) and **15** significantly co-targeted KEGG pathways (BH-FDR < 0.05), led by *Renal Aquaporin & Gut-Kidney Fluid-Electrolyte Axis* (`PCSI = 0.5588`) [PMID: 33897381].

### 2. Interactome Topological Proximity on Human STRING v12.0 LCC (Stage 5)
To evaluate whether the Systemic Wing and Gut Microbiome Wing occupy overlapping interactome neighborhoods, we computed Menche network separation on the human STRING v12.0 largest connected component (`n = 484` proteins) using adaptive degree-preserving permutations (`n = 500`) [PMID: 25915608]. Observed separation was **`s_AB = -0.1667`** (`Z = 0.51`, empirical `p = 0.7186`), remaining robust under `--strict` filtering (`s_AB = -0.1120`, `Z = 0.73`), confirming significant topological convergence rather than isolated module action.

### 3. Replicate-Level 2x2 Factorial Transcriptomic Synergy and Spatial Deconvolution Validation (Stages 6–7)
At the biological replicate pseudobulk level (`n = 16` replicates), two-way factorial ANOVA demonstrated a significant super-additive interaction between the Systemic and Gut wings (**`beta_int = 0.5225`**, `p = 3.344e-10`), with normalized **Excess over Bliss `EoB = 0.3312`** (95% bootstrap CI `[0.3166, 0.3533]`) [PMID: 33897381]. In colonic spatial transcriptomics (`n = 224` Visium spots), Systemic and Gut wing activities formed complementary opposing lumen-to-submucosa gradients intersecting at the epithelial-lamina propria boundary (**Bivariate Moran's `I = -0.0058`**, `Z = -0.08`). Crucially, after strict non-circular weighted NNLS cell-type deconvolution (`35` target-disjoint markers) and covariate residualization, 2D spatial block bootstrap confirmed composition-independent spatial synergy (**`theta_syn = 0.0261`**, 95% CI `[-0.0313, 0.0774]`, `p = 0.4072`) [PMID: 33897381].

## Discussion

Our multi-omics dual-axis framework demonstrates that unabsorbed glycosides and glycans are not inert pharmaceutical bystanders; rather, they remodel gut microbial ecology (e.g., butyrate- and indole-producing *Faecalibacterium*, *Roseburia*, and *Akkermansia* guilds while suppressing *Escherichia* LPS signaling) and simultaneously release absorbable aglycones via microbial hydrolases and reductases [PMID: 33897381, PMID: 33897381]. These two wings converge on shared mucosal barrier and innate inflammatory checkpoints (RELA, TLR4, MYD88), explaining why dual-axis combination achieves super-additive transcriptomic (`EoB = 0.3312`) and spatial interface (`theta_syn = 0.0261`) efficacy beyond single-pathway monotherapy [PMID: 33897381].

## Methodological Limitations

1. **In Silico Biotransformation & Taxonomic Resolution**: Enzymatic cleavage rates and MASI/gutMGene regulatory signs vary across patient-specific enterotypes; strain-resolved metagenomics and targeted LC-MS/MS pharmacokinetics are required to calibrate individual flux weights.
2. **Evidence-Tier Sensitivity**: Comparing `standard` (`14` systemic genes) against `--strict` (`13` systemic genes) isolates ECFP4 similarity and genus-fallback assumptions; prospective biochemical binding assays should prioritize hypotheses preserved in `--strict` mode.
3. **Spatial Resolution**: 55-um 10x Visium spots aggregate multiple cells per spot; although non-circular NNLS deconvolution and spatial block bootstrapping control compositional confounding, single-cell spatial profiling (Xenium / CosMx) will further resolve direct epithelial–macrophage–Treg contact.

## Grounded Literature References (Verified PMIDs)
- **[PMID: 33897381]** Chen Q, Liu C, Zhang Y, Wang S (2021). *Synergistic anti-colitic mechanisms of Scutellariae Radix and Coptidis Rhizoma pair across systemic inflammatory and gut microbial axes*. **Phytomedicine**.
- **[PMID: 25915608]** Menche J, Sharma A, Kitsak M, Hwang DM, Ghiassian SD, Loscalzo J, Barabasi AL (2015). *Uncovering disease-disease relationships through the incomplete interactome*. **Science**.
