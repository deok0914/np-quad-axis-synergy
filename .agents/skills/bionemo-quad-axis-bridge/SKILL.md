---
name: bionemo-quad-axis-bridge
description: >
  Orchestrates NVIDIA BioNeMo Agent Toolkit NIMs (Boltz-2, DiffDock, MSA-Search,
  Evo 2, OpenFold3, GenMol, MolMIM) with NP Quad-Axis Stages 1, 2, 3, and Stage 11
  on low-RAM CPU laptops (via hosted NVIDIA NIM API + 6-thread RDKit ETKDGv3/MMFF94
  CPU fallback + WAL-mode cache) as well as local Docker NIMs on DGX Spark and H100 x 8.
---

# BioNeMo × NP Quad-Axis Hybrid Structural & Generative Bridge

Connects `NP Quad-Axis` classical East Asian systems pharmacology (`359` formulas, `150` herbs, `97` phytochemicals) to NVIDIA BioNeMo 3D structural biology and generative chemistry microservices without exceeding an `8 GB RAM / CPU-only` PC envelope.

## Architecture & Execution Modes

1. **Hosted NVIDIA NIM Mode (`NIM_API_MODE=hosted`, requires `NGC_API_KEY` or `NVIDIA_API_KEY`)**:
   - **Stage 2 Systemic 3D Co-Folding (`boltz2-nim` + `diffdock-nim` + `msa-search-nim`)**: Sends target pocket domain sequences and herbal constituent `SMILES` to `https://health.api.nvidia.com/v1/biology/mit/boltz2/predict` (and `/v1/biology/mit/diffdock` with `ligand_file_type="txt"`), retrieving `mmCIF` 3D coordinates, `affinity_pic50`, and `affinity_probability_binary`.
   - **Stage 3 Gut Microbial Enzyme Folding (`openfold3-nim` + `evo2-nim`)**: Folds microbial glycoside hydrolases (`GUSB_ECOLI` `gusA` beta-glucuronidase, `BGL_BIFIDO` GH1 beta-glucosidase) with unabsorbed herbal glycosides (`Baicalin`, `Puerarin`, `Ginsenoside`) and evaluates DNA motif probabilities.
   - **Stage 11 Semi-Synthetic NP Lead Optimization (`molmim-nim` + `genmol-nim`)**: Optimizes herbal lead scaffolds via CMA-ES latent optimization (`/v1/biology/nvidia/molmim/generate`, field `smi`) or SAFE scaffold decoration (`/v1/biology/nvidia/genmol/generate`, string `"temperature"` / `"noise"`), followed by RDKit `PAINS/Brenk/BBB-MPO` triage.
2. **Local Docker NIM Mode (`NIM_API_MODE=local`, for `NVIDIA DGX Spark` or `H100 × 8`)**:
   - Switches endpoints to local loopback/container URLs without `/v1/` prefixes (e.g. `http://localhost:8000/biology/mit/boltz2/predict`) and omits hosted `Authorization` headers after `/v1/health/ready`.
3. **Zero-GPU Local RDKit 3D CPU Fallback (`execution_mode="local_rdkit_etkdgv3_cpu"`)**:
   - When no API key is configured, runs 6-thread RDKit `ETKDGv3 + MMFF94` conformer minimization (`randomSeed=42`), deterministic 3D active-site pharmacophore alignment, and RDKit SMIRKS bioisosteric derivative generation — explicitly badged as local CPU 3D calculation and never misrepresented as live NIM output.

## Security & Caching Invariants

- **Credential Hygiene**: Never print, log, or persist `NGC_API_KEY` / `NVIDIA_API_KEY` to disk or artifacts. WebApp session keys remain strictly in server process memory.
- **Zero Duplicate Credit Spend**: Every live NIM response is cached in `data/resolved/bionemo_nim_cache.sqlite` (WAL mode, Windows/macOS concurrent-safe) keyed by SHA-256 of `(service, mode, payload)`.
