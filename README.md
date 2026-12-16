# Control library and baseline choices affect the association between histone lysine pyruvylation and gene expression after oxamate treatment

Andrew Ring and Yaguang Xi · University of Georgia

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25304593.svg)](https://doi.org/10.5281/zenodo.25304593)

Cite [version 1.1.0](https://doi.org/10.5281/zenodo.25304593) for the manuscript analysis. [Zenodo archive, all versions](https://doi.org/10.5281/zenodo.25299880)

## Reproduce the study

Version 1.1.0 includes the derived study files. The first run downloads 17 public resources, verifies them and restores 152 analysis paths. No separate author package is needed. See [DATA.md](DATA.md) for provenance, scope and terms. Use Linux or WSL with Python 3.12, Bash, curl and GNU coreutils. Review the data terms before downloading.

```bash
git clone --branch v1.1.0 https://github.com/Andy-Ring/kpy-cutandtag.git
cd kpy-cutandtag
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python smoke_test.py
bash run.sh full
```

For a shorter test use `bash run.sh check` in place of the full command. The synthetic test runs without network or study inputs. The short check reconstructs the complete-case set, fits the rank models and computes 2,000 paired genomic-block draws. It checks the basic model, the primary estimate, the count sensitivity in S13, all 17 S18 rows, the fixed-baseline pairs in S19 and their difference of differences. It fails on mismatches. Detailed comparisons are in `audit/independent.csv` and `audit/S13_refit.csv`.

| Check | Expected result |
| --- | ---: |
| Complete-case genes | 9,424 |
| Fully adjusted partial rank correlation | −0.073827 |
| Conditional 95% block interval | −0.096819 to −0.052015 |
| Change in the PBS1 minus PBS2 difference when switching baselines | +0.085064 |

These intervals are conditional on the observed libraries and RNA vector. The Kpy control-library assignment coincides with sequencing run.

## Figures and extended analysis

| Command | Purpose |
| --- | --- |
| `bash run.sh figures` | Render five main and thirteen supplementary figures from the reference tables after automated setup. |
| `python download.py` | Fetch and verify the 17 additional public inputs. |
| `bash run.sh offline` | Use those cached inputs to run all stages without network access. |
| `bash run.sh full` | Download missing inputs, verify checksums, run the extended analysis and render all figures. |

The extended workflow needs curl, sha256sum, awk, sed, and standard GNU utilities. Use a fresh checkout for a new run. The simulation stages take substantially longer than the primary check. Logs are in `audit/logs/`. Run the stages one at a time. Outputs from a full run take precedence over reference tables when present. The inherited panels read the fixed tables in `pipe/inputs/legacy_figure_tables/`.

## Code and outputs

- `independent.py` uses centered ranks and singular value decomposition. `secondary.py` repeats the S13 refits through the pipeline model.
- `pipe/scripts/s01` through `s16` cover library diagnostics, normalization, accessibility, promoter selection, external responses, spatial tests and simulated nulls. `pipe/outputs/` contains their results.
- `src/scripts/` and `src/v8_scripts/` handle the fixed-baseline comparison, sequencing-run sensitivities and the Figure 3 forest plot.
- `legacy.py`, `legacy.sh`, `downstream.sh`, `more.py`, `pathway.py` and `wet.sh` regenerate analyses that contribute to the current paper. The versioned directories identify the provenance of those routines.
- `plots.py`, `style.py` and `s12.py` produce PDF and PNG files in `plot/figures/`.
- `src/tables/` holds the restored numerical reference data. `audit/comparisons.csv` lists 72 comparisons, including the 35 primary pipeline outputs. A legacy sequence/ATAC table may differ by less than 2 × 10⁻⁸. The check requires agreement to six decimal places there and uses a 10⁻⁹ absolute tolerance elsewhere.

## Data provenance and limits

The primary analysis starts from the deposited GSE315216 promoter counts. The extended run retrieves the GEO count file, RNA tables GSE315215 and GSE295252, comparator data, GENCODE v44, UCSC cytobands, MSigDB 2024.1.Hs and the two source workbooks from [Song et al.](https://doi.org/10.1038/s42255-026-01556-2). See `pipe/inputs_manifest.tsv`, `geo.sha256` and `download.py`. Review the [MSigDB license](https://www.gsea-msigdb.org/gsea/msigdb/human/license_terms.jsp) before downloading. Gene-set definition files are excluded from Git.

The study QC summaries and symbol-level count reconstructions are inputs. FASTQ alignment, original track extraction and some upstream comparator preprocessing are outside this workflow. S12 reports correlations on 24,063 primary intervals. The historical aligned QC file reports all 24,089 intervals. The S13 refits recompute CPM using full symbol totals for each count strategy. S16–S17 vary the focal mark, S18 changes all three marks, and S19 varies the Kpy response while holding covariates fixed within each pair.

## Citation and license

See [CITATION.cff](CITATION.cff) for software citation metadata. The [MIT license](LICENSE) covers the original software. Third-party data and external resources remain subject to their respective terms. Please cite their original providers.
