# Motif Perturbation Pipeline

End-to-end pipeline:  
**FASTA + FIMO → perturbed datasets → LegNet predictions → statistics + plots**

---

## Files

| File | Purpose |
|------|---------|
| `01_prepare_datasets.py` | Generate motif-perturbed and matched-random FASTA files |
| `02_run_predictions.sh`  | Run ensemble LegNet predictions on every FASTA |
| `03_analyse_predictions.py` | Compute Δ predictions, Wilcoxon tests, FDR, plots |
| `run_pipeline.sh`        | Master script tying all three steps together |

---

## Quick start

Edit the paths at the top of `run_pipeline.sh`, then:

```bash
# Original shuffle behaviour
bash run_pipeline.sh shuffle

# Single SNP per motif site
bash run_pipeline.sh snp --n_snps 1

# Two SNPs per motif site
bash run_pipeline.sh snp --n_snps 2

# Dosage scan: 1, 2, 3, 4, 5 SNPs (generates one dataset + prediction set per count)
bash run_pipeline.sh snp_scan --max_snps 5
```

---

## What gets created

### `shuffle` or `snp_N`

```
pipeline_run/
  datasets_snp_1/
    mutated_{TF}.fa      ← motif sites perturbed
    random_{TF}.fa       ← matched random regions perturbed (same size + count)
  predictions_snp_1/
    pred_mutated_{TF}.csv
    pred_random_{TF}.csv
  analysis_snp_1/
    boxplot_comparison.png
    stats.csv            ← Wilcoxon p, FDR-corrected p_adj, effect size (Cohen's d)
```

### `snp_scan`

```
pipeline_run/
  datasets_snp_scan/
    snp_1/  snp_2/  ... snp_N/
      mutated_{TF}.fa
      random_{TF}.fa
  predictions_snp_scan/
    snp_1/  snp_2/  ... snp_N/
      pred_mutated_{TF}.csv
      pred_random_{TF}.csv
  analysis_snp_scan/
    boxplot_snp_1.png    ← motif vs random for each SNP count
    stats_snp_1.csv
    ...
    dosage_response.png  ← effect size vs SNP count, one line per TF
```

---

## Perturbation strategies

| `--strategy` | What it does |
|---|---|
| `shuffle` | Shuffles nucleotides within each motif site in-place |
| `snp` | Introduces exactly `--n_snps` point mutations, each guaranteed to change the base |
| `snp_scan` | Runs `snp` for counts 1 .. `--max_snps` in separate subdirectories |

The **random control** always applies the same number and size of perturbations to randomly chosen positions elsewhere in the same sequence — so any prediction change from non-specific sequence disruption is captured and subtracted via the Δ comparison.

---

## Adding new strategies

In `01_prepare_datasets.py`, add a function with signature:

```python
def mutate_mymethod(seq_list, start, end, **kwargs):
    # modify seq_list[start:end] in-place
    return seq_list
```

Then register it:

```python
STRATEGIES["mymethod"] = mutate_mymethod
```

Pass `--strategy mymethod` on the command line.

---

## Dependencies

```
biopython
pandas
numpy
scipy
statsmodels
matplotlib
seaborn
```
