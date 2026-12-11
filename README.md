# ringside

Does knowing a protein's 3D structure help you tell which BRCA1 variants break it, once you already know what evolution says?

## Why I built this

My HRD paper was about spotting tumors that have lost homologous recombination repair, and losing BRCA1 is the classic way that happens. Most BRCA1 variants found in patients are single amino-acid changes of unknown effect. I kept reading that structure prediction would help with this, and I wanted to check it on a case where the right answers have actually been measured.

## What it does

It takes 481 single amino-acid changes in BRCA1's RING domain (the zinc-holding start of the protein that pairs with BARD1). Each one was tested in human cells by saturation genome editing (Findlay et al., Nature 2018). It then asks how well different scores separate the changes that broke BRCA1 from the ones that didn't:

- **Conservation:** how often each amino acid appears at that spot across 11,735 related sequences.
- **BLOSUM62:** a standard table of which amino-acid swaps evolution tolerates.
- **Structure:** where the residue sits in the experimental NMR structure (PDB 1JM7) and in the AlphaFold model. That means how buried it is, how close it is to a zinc ion, how close it is to BARD1, and AlphaFold's confidence (pLDDT).

## How it works

1. Translate every DNA change in the SGE data into its amino-acid change (residues 2-101).
2. Label each change "broken" (LOF) or "working" (FUNC) with the paper's cut-offs. Drop changes in between, and drop the 31 whose mRNA was depleted (those probably break splicing, not the protein).
3. Score each change by conservation and by BLOSUM62.
4. Measure each residue's position in both structures. The zinc-holding residues are found from the structure (atoms within 3 A of a zinc), not typed in.
5. Compare single scores by AUROC with 95% bootstrap intervals. Then fit logistic regression models with and without structure. They're scored by 5-fold cross-validation, with folds split by residue, so the model is never tested on a residue it trained on. This is repeated over 20 fold splits.

## Results

All numbers are in `results/summary.json`. AUROC is the chance that a random broken variant gets ranked as more harmful than a random working one (0.5 = coin flip, 1.0 = perfect).

| Method | AUROC | 95% CI |
|---|---|---|
| Conservation only (model) | 0.909 | 0.873 to 0.941 |
| Conservation + NMR structure (model) | 0.908 | 0.871 to 0.939 |
| Conservation + AlphaFold structure (model) | 0.922 | 0.885 to 0.951 |
| NMR structure only (model) | 0.584 | 0.517 to 0.648 |
| Closeness to zinc, NMR (single score) | 0.704 | 0.634 to 0.771 |
| Closeness to BARD1, NMR (single score) | 0.485 | 0.422 to 0.546 |

- **Adding structure didn't help.** The change from adding the NMR structure was -0.002 (95% CI -0.014 to +0.010). Adding AlphaFold's was +0.012 (-0.009 to +0.032). Across 20 fold splits, the averages were 0.909, 0.913 and 0.924.
- **The structure's signal is the zinc sites, and evolution already knows them.** All 42 changes at the 8 zinc-holding residues (C24, C27, C44, C47 and C39, H41, C61, C64) broke BRCA1, against 12% elsewhere. Those residues almost never vary across related sequences, so conservation flags them anyway.
- **The hard cases are away from the zinc.** Within 6 A of a zinc, conservation gets 0.992. Farther out it gets 0.813, and per-residue structure features don't close that gap.
- **The AlphaFold model did as well as the experimental structure** on every structure feature (closeness to zinc 0.707 vs 0.704, burial 0.654 vs 0.630), even though it has no zinc ions or BARD1 in it.
- **Closeness to BARD1 had no signal (0.485),** even though binding BARD1 is a main job of the RING domain.

## Honest limitations

- The structure features describe the residue, not the change. They can't tell a harmless swap from a harmful one at the same spot. A model that predicts the structure of each mutant could, and that's the next thing I'd try, with a GPU. Everything here ran on my laptop CPU.
- One small domain (99 residues with data). It's dominated by two zinc sites, so the result may not carry over to larger domains.
- The 6 A zinc cut-off is a single choice that I didn't tune. The NMR file has many models and I used model 1.
- The MSA comes from one search (the ColabFold MMseqs2 server, BRCA1 residues 1-103 as the query), with no sequence weighting.

## How to run it

```
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt      # or .venv/bin/pip on Mac/Linux
bash scripts/fetch_data.sh                         # public data into data/raw/
.venv/Scripts/python scripts/analyze.py            # writes results/ (about 20 seconds)
.venv/Scripts/python scripts/report.py             # writes site/index.html
.venv/Scripts/python -m pytest tests               # 19 tests
```

## Data and privacy

Everything is public: MaveDB `urn:mavedb:00000097-0-2` (Findlay et al. 2018), PDB 1JM7 (Brzovic et al. 2001), AlphaFold DB AF-P38398-F1, and RefSeq NM_007294.3 / NP_009225.1. The MSA in `inputs/` was made from the public ColabFold MMseqs2 server. No patient data is used.
