# variant-caller-benchmark

![Python](https://img.shields.io/badge/Python-3776AB?style=flat&logo=python&logoColor=white) ![Conda](https://img.shields.io/badge/Conda-44A833?style=flat&logo=anaconda&logoColor=white) ![Linux](https://img.shields.io/badge/Linux-FCC624?style=flat&logo=linux&logoColor=black) ![Snakemake](https://img.shields.io/badge/Snakemake-2496ED?style=flat) ![minimap2](https://img.shields.io/badge/minimap2-4B8BBE?style=flat)  ![BCFtools](https://img.shields.io/badge/BCFtools-5C6BC0?style=flat) ![GATK](https://img.shields.io/badge/GATK-008577?style=flat) ![FreeBayes](https://img.shields.io/badge/FreeBayes-6A5ACD?style=flat) ![RTG_Tools](https://img.shields.io/badge/RTG_Tools-607D8B?style=flat) ![Holodeck](https://img.shields.io/badge/Holodeck-B565A7?style=flat)

> Benchmarking Variant Callers for Germline Variant Detection using holodeck simulated data

---

## Introduction

This project compares FreeBayes, BCFtools Mpileup, and GATK HaplotypeCaller on how accurately and quickly they can identify germline genetic variants in simulated sequencing data. The pipeline uses [Holodeck](https://github.com/fg-labs/holodeck) to generate simulated variants and sequencing reads, then aligns the reads to a reference genome using Minimap2. The variant callers analyze the same aligned reads, and their results are compared against the original simulated variants to see how accurately they identify germline variants.

The pipeline uses BCFtools to normalize variant calls and RTG Tools to evaluate accuracy. It also records runtime and memory usage to compare the computational cost of each tool. Results are collected into a CSV file containing metrics such as precision, sensitivity, and F-measure (overall, and separately for indels and non-indels), along with runtime and memory usage.

Users can change the sequencing coverage, random seed, chromosome and error rates through an input parameters file, and choose the aligner and output file name with command-line flags. This makes it possible to test how different sequencing conditions affect variant-calling performance.

---

## Usage Instructions

### Requirements

- Linux
- Git
- Miniconda

**Windows users:** You can use [Windows Subsystem for Linux (WSL)](https://learn.microsoft.com/en-us/windows/wsl/install) to run this tool in a Linux environment.

### 1. Clone the repository

```bash
git clone https://github.com/jcapecci09/variant-caller-benchmark.git
cd variant-caller-benchmark
```

### 2. Install Miniconda

If Conda is not already installed, download and run the Miniconda installer:

```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```

Follow the installation prompts. After installation, reload your Bash configuration:

```bash
source ~/.bashrc
```

Verify the installation:

```bash
conda --version
```

### 3. Install dependencies

Create the Conda environment using the provided environment file:

```bash
conda env create -f variants.yml
```

### 4. Activate the environment

```bash
conda activate variants
```

### 5. Run the benchmark

```bash
python benchmark.py -i params.txt
```

**Note:** To generate figures run the `scripts/generate_charts.py` script

## Command Line Flags

| Flag | Long form | Description | Required | Default |
|:---:|:---:|:---|:---:|:---:|
| `-i` | `--input` | Path to the input parameters text file | Yes | None |
| `-o` | `--output_csv` | Name of the output CSV file | No | `results.csv` |
| `-a` | `--aligner` | Aligner to use: `minimap2` or `bwa` | No | `minimap2` |

---

## Input file

The input file must be a `.txt` file in the following format. Every line must start with one of these four keys, so comments and extra text are not allowed.

```text
coverages: 10,5
seed: 4,3
chromosomes: chr20,chr21
errors: 0.01:0.05,0.002:0.004
```

- `errors` is a list of `min:max` read error-rate pairs. Each pair is one **error group** in the results.
- Update the comma-separated values to test different chromosomes, random seeds, coverage levels or error groups.
- The pipeline runs every combination of chromosome, error pair, coverage and seed.
- The example above benchmarks 10× and 5× coverage on chromosomes 20 and 21, using two random seeds (replications) and two error groups.

---

## Output

The pipeline generates a CSV file (`results.csv` by default) with one row per variant caller for each combination of chromosome, coverage, seed and error group. Time is reported as `minutes:seconds`, and memory is peak usage in KB.

| Chromosome | Coverage | Seed | Min_err | Max_err | Tool | Time | Memory | True-pos-baseline | True-pos-call | False-pos | False-neg | Precision | Sensitivity | F-measure |
|---|---:|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| chr20 | 10 | 1 | 0.0005 | 0.001 | BCFtools | 3:19.57 | 104348 | 67803 | 70728 | 856 | 6077 | 0.9880 | 0.9177 | 0.9516 |
| chr20 | 10 | 1 | 0.0005 | 0.001 | FreeBayes | 3:19.25 | 199452 | 68855 | 68643 | 1341 | 5025 | 0.9808 | 0.9320 | 0.9558 |
| chr20 | 10 | 1 | 0.0005 | 0.001 | GATK HaplotypeCaller | 10:05.24 | 1330124 | 67904 | 70563 | 782 | 5976 | 0.9890 | 0.9191 | 0.9528 |

The columns above cover all variants. The same six count and metric columns are repeated for indels and for non-indels (SNPs and other variants), with the prefixes `Indel-` and `Non-Indel-`:

`True-pos-baseline`, `True-pos-call`, `False-pos`, `False-neg`, `Precision`, `Sensitivity`, `F-measure`

For example, the indel columns for the same rows are:

| Tool | Indel-True-pos-baseline | Indel-True-pos-call | Indel-False-pos | Indel-False-neg | Indel-Precision | Indel-Sensitivity | Indel-F-measure |
|---|---:|---:|---:|---:|---:|---:|---:|
| BCFtools | 5910 | 5910 | 66 | 538 | 0.9890 | 0.9166 | 0.9514 |
| FreeBayes | 5943 | 5941 | 76 | 505 | 0.9874 | 0.9217 | 0.9534 |
| GATK HaplotypeCaller | 5922 | 5922 | 782 | 526 | 0.8834 | 0.9184 | 0.9005 |

---

## Results
These results used the `params.txt` file

### Time and Computational Complexity

| A. Runtime (minutes) | B. Maximum RAM usage (GB) |
|:---:|:---:|
| ![Runtime](Figures/chr20/Time_mins.png) | ![Maximum RSS](Figures/chr20/Max_RSS_GB.png) |

**Figure 1. Runtime and memory usage of each variant caller on chr20.**
(A) BCFtools had the shortest runtime and GATK HaplotypeCaller the longest. The gap between tools widened as sequencing coverage increased.
(B) BCFtools also used the least RAM and GATK HaplotypeCaller the most.

---

### Accuracy

| A. Full range (F-measure axis 0.55-1.00) | B. Zoomed in (F-measure axis 0.95-1.00) |
|:---:|:---:|
| ![F-measure, full range](Figures/chr20/Error_Group_0.55_F-measure.png) | ![F-measure, zoomed in](Figures/chr20/Error_Group_0.95_F-measure.png) |

**Figure 2. Mean F-measure of each variant caller by sequencing coverage and error group.**
Each dot is one observation (n = 20 per condition). Error bars are omitted because they were too small to distinguish from the points.
(A) Full-range view of all observations. F-measure generally decreased as read quality declined, with the largest drop in FreeBayes.
(B) Zoomed-in view of the highest-performing observations. At coverage above 25x, FreeBayes achieved the highest F-measure in every error group.

---

### Precision and Sensitivity

| A. Precision | B. Sensitivity |
|:---:|:---:|
| ![Precision by coverage](Figures/chr20/Coverage_Precision.png) | ![Sensitivity by coverage](Figures/chr20/Coverage_Sensitivity.png) |

**Figure 3. Precision and sensitivity across sequencing coverage levels.**
(A) BCFtools and GATK HaplotypeCaller had higher precision than FreeBayes at every coverage level.
(B) FreeBayes had higher sensitivity than BCFtools and GATK HaplotypeCaller at every coverage level.

**Summary.** FreeBayes traded precision for sensitivity, which gave it the best F-measure at higher coverage, but it was also the most affected by degraded read quality. BCFtools was the fastest and lightest option, and GATK HaplotypeCaller was the most resource-intensive.

---

## Conclusion

The best variant caller depends on sequencing coverage and on which type of error matters more for your study.

- **Coverage below 25x:** use **BCFtools**. FreeBayes did not outperform it at lower coverage, and BCFtools was also the fastest and lightest tool.
- **Coverage above 25x, to avoid missing real variants:** use **FreeBayes**. It had the highest sensitivity at every coverage level and the best F-measure above 25x, at the cost of lower precision.
- **Coverage above 25x, to avoid false alarms:** use **BCFtools**. It had higher precision than FreeBayes while using far fewer computational resources.

GATK HaplotypeCaller also achieved high precision, but it had the longest runtime and highest memory usage, so it is not included in the guide.

<p align="center">
  <img src="images/decision_guide.png" alt="Decision guide for choosing a variant caller based on sequencing coverage and error tolerance" width="450">
</p>

<p align="center"><em>Figure 4. Decision guide for choosing a variant caller.</em></p>

---

## Limitations

- **Single chromosome.** All results come from chr20, so they may not generalize to other chromosomes or to whole-genome data.
- **Three variant callers.** Only BCFtools, FreeBayes and GATK HaplotypeCaller were compared, and other tools may perform differently.
- **Fixed settings.** Each tool was run with one set of parameters, and tuning or filtering could change the precision and sensitivity trade-off.
- **Simulated data.** All reads were simulated with Holodeck, so performance on real sequencing data may differ.
- **Simulated conditions.** Coverage levels and error groups were limited to the ones tested, and the 25x threshold in the decision guide is approximate.
- **Aligner choice.** Results were generated with minimap2 (the default). BWA is supported through the `--aligner` flag but was not benchmarked, and it may give different results.
