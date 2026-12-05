# Iron-uptake analysis of *Lactiplantibacillus plantarum* WCFS1 (AGORA2 genome-scale model)

Code, model and result tables for the manuscript "Computational Identification of the
Rate-Limiting Iron Transporter in *Lactiplantibacillus plantarum* WCFS1 Using Genome-Scale
Metabolic Modelling".

## What this repository does

The AGORA2 v2.01 reconstruction of WCFS1 (1,245 reactions, 1,083 metabolites, 902 genes) is
used, unmodified, to ask which iron-uptake step limits growth when iron is restricted.
Flux balance analysis (FBA) and flux variability analysis (FVA) are run in COBRApy.
Only reaction bounds are changed, in memory; the model file is never edited.

Two media are used:
- **Open medium** (primary): every exchange can supply up to 1000 mmol gDW^-1 h^-1, except
  Fe2+ and Fe3+ (0.02 each) and O2 (0.05). Growth is 0.9988 h^-1.
- **Medium A** (sensitivity): 15 inorganic and 43 organic exchanges at 0.2, glucose at 10
  (`code/medium_A_defined.csv`). Growth is 0.5592 h^-1.

## Main results (final run, 24 Nov 2026)

- Deleting the Fe2+ uptake step FE2abc (or its exchange) abolishes growth (-100%).
  Deleting FE3abc halves it (-50%; -10.7% in Medium A). Deleting FECRMabc has no effect.
- FE2abc is the only essential iron-uptake step linked to a gene (peg.1228, *feoB*,
  LP_RS06230). FE3abc has no gene; FECRMabc is linked to a permease whose annotation is
  uncertain.
- The FE2abc flux is 0.02 mmol gDW^-1 h^-1, 0.002% of its upper bound of 1000, so
  transporter capacity does not limit growth. Growth follows the iron supply bounds.
  A twofold rise in Fe2+ supply gives +50% growth because the supply ratio is 0.06/0.04; raising
  the FE2abc capacity alone gives no change.
- No siderophore genes were found in WCFS1 (KEGG and BLASTP), and the model has no
  regulation of iron uptake.
- These are model results and a hypothesis for experiments, not a validation of the
  clinical observations, which concern a different strain and endpoint.

## Layout

```
code/run_all.py                final analysis script (reads medium_A_defined.csv)
code/medium_A_defined.csv      definition of Medium A
code/fist_code_iron_model.py   script of the first submission, kept for comparison only
model/                         Lactobacillus_plantarum_WCFS1.xml (AGORA2 v2.01)
data/                          curated iron-gene table (WCFS1_Curated_Iron_Genes.xlsx)
```

The result tables and the figure script are in the Supplementary Information of the paper.

## Reproducing the analysis

Requirements: Python 3.10 or later, COBRApy 0.31.1 or later, optlang with GLPK (swiglpk),
pandas, numpy. The final run used Python 3.10.11, COBRApy 0.31.1, optlang 1.9.0,
swiglpk 5.0.13, pandas 2.3.3, numpy 2.2.6, GLPK tolerance 1e-7.

```bash
git clone https://github.com/srijeeta20-sys/iron-acquiring-lplantarum-gsmm.git
cd iron-acquiring-lplantarum-gsmm
pip install cobra==0.31.1 pandas numpy swiglpk
IRON_MODEL=model/Lactobacillus_plantarum_WCFS1.xml IRON_OUT=results CODE_COMMIT=$(git rev-parse HEAD) python code/run_all.py
```

The run ends with 12 internal checks, written to `results/selftest.csv`, which should all pass.
The script also records software versions, the model checksum and the commit hash.

## Model file

The model is the AGORA2 v2.01 file for *L. plantarum* WCFS1, obtained from the Virtual
Metabolic Human resource (https://www.vmh.life/files/reconstructions/AGORA2/version2.01/sbml_files/).
Expected MD5: `75e88bf8c5822dcb95502d937f02e8dd`. The script checks this checksum at the start
of the run.

## Data and provenance

- Genome: NCBI RefSeq *L. plantarum* WCFS1, GCF_000203855.3.
- Gene identifiers: BV-BRC genome 220668.9, downloaded 28 October 2026.
- Pathway check: KEGG map lpl01053 and the enterobactin KOs, checked 30 November 2026.
- Sequence searches: NCBI BLASTP, records in the Supplementary Information (S5).
- Model: Heinken et al., Nature Biotechnology 41, 1320-1331 (2023) (AGORA2); Magnusdottir
  et al., Nature Biotechnology 35, 81-89 (2017) (AGORA).

## Citation

Please cite the manuscript and the archived release (DOI to be added).
