# Switching-noise fraction: code and data

Code and data for

> Sk Raj Hossein and Ramon Grima. *Estimating the fraction of intrinsic noise arising from stochasticity in
> promoter ON–OFF dynamics from single-cell transcriptomic data.*

## Quick start

```bash
pip install -r requirements.txt
bash run_all.sh
```

`run_all.sh` makes every figure, table and data file of the paper from the data in this repository and prints
the numbers quoted in the text (about half an hour on a laptop; everything printed is saved in `run_all.log`).
At the end it copies every figure and table into `output/` under its name in the manuscript (`figure1.pdf` …
`FigS13.pdf`, `S1_Table.csv` … `S6_Table.csv`, `S1_Data.csv.gz`). The published figures are in `figures/`, for
comparison. `bash run_all.sh clean` deletes everything the script made.

## Which script makes each item of the paper

To make one item, run its command from the repository root. Some items use the outputs of others (column
"Needs"); `run_all.sh` runs everything in the right order.

| Item | Command | Needs | Output |
|---|---|---|---|
| Fig 1 | `cd fig1_simulation && python fig1_plot.py` | | `fig1_simulation/figure1.pdf` |
| Fig 2 | `cd theory && python fig2_phase_diagram.py` | | `theory/figure2.pdf` |
| Fig 3, S7 Fig, S1–S2 Tables | `cd Tabula_Sapiens && python main_figure_TS.py && python sex_age_TS.py && python si_figure_tex_TS.py` | | `Tabula_Sapiens/analysis_TS/` |
| Fig 4, S8 Fig, S3–S4 Tables | `cd Tabula_Muris_Senis && python main_figure_TMS.py && python si_figure_TMS.py` | | `Tabula_Muris_Senis/analysis_TMS/` |
| Fig 5, S9 Fig, S5–S6 Tables | `cd Tabula_Microcebus && python main_figure_TMC.py && python si_figure_TMC.py` | | `Tabula_Microcebus/analysis_TMC/` |
| Fig 6 | `python cross_species.py` | Figs 3–5 | `cross_species/` |
| Fig 7, S10 Fig | `python go_tertile_enrichment.py --atlas TS` | Fig 3 | `Tabula_Sapiens/analysis_TS/GO_tertiles/` |
| S1, S2 Figs | `cd theory && python unimodality.py` | | `theory/` |
| S3 Fig | `python alpha_beta_range.py 41586_2018_836_MOESM3_ESM.xlsx` | a table of Larsson et al. (see Data) | `alpha_beta_distribution.pdf` |
| S4–S6 Figs | `cd synthetic_validation && python plot_recovery_thinned.py` | | `synthetic_validation/figures/` |
| S11 Fig | `python p_sensitivity.py` | Fig 6 | `p_sensitivity/` |
| S12 Fig | `bash go_expression_control/make_figS12.sh` | Fig 7 | `go_expression_control/` |
| S13 Fig | `bash bootstrap_parametric/make_figS13.sh` | Fig 3 | `bootstrap_parametric/summary/` |
| S1 Data | `cd s1_data && python make_S1_data.py` | Figs 3–5 | `s1_data/S1_Data.csv.gz` |
| Numbers in the text | `python numbers_in_text/fit_param_stat.py` (fitted rates: Results, Methods), `python numbers_in_text/ts_number.py` and `tms_number.py` (Results), `python numbers_in_text/kummer_check.py` (Methods; the check there used 3,600 points: add `3600`), `cd Tabula_Sapiens && python check.py` (Discussion) | Figs 3, 4 and 7 | printed |

## What is in the repository

| Folder or file | Contents |
|---|---|
| `figures/` | the published figures (Fig 1–7, S1–S13 Figs) |
| `Tabula_Sapiens/` | human atlas: the fitted rates (`estimate_TS/`, one file per group), the groups analysed (`selected_groups.csv`) and the analysis scripts |
| `Tabula_Muris_Senis/` | mouse atlas: the same, for age-pooled groups (`estimate_TMS_age/`) and single mice (`estimate_TMS_mouse/`) |
| `Tabula_Microcebus/` | mouse lemur atlas: the same |
| `cross_species.py` | Fig 6 |
| `go_tertile_enrichment.py` | Fig 7 and S10 Fig |
| `p_sensitivity.py` | S11 Fig |
| `alpha_beta_range.py` | S3 Fig |
| `GO_data/` | Gene Ontology and NCBI gene files used by the GO analysis (versions in `VERSIONS.txt`) |
| `fig1_simulation/` | Fig 1: the simulation script and its stored results (`fig1_reference.npz`) |
| `theory/` | Fig 2, S1 and S2 Figs |
| `synthetic_validation/` | S4–S6 Figs: the simulation, fit and plot scripts of the test on synthetic data, and the stored fits (`estimate/`) |
| `go_expression_control/` | S12 Fig |
| `bootstrap_parametric/` | S13 Fig: the parametric bootstrap and its stored replicates (`pboot/`: 50 each of G19, G20 and G39) |
| `s1_data/` | the script that assembles S1 Data (`S1_Data.csv.gz`, made by `run_all.sh`) and its column description |
| `numbers_in_text/` | scripts that print numbers quoted in the text |
| `fitting/` | the pipeline that made the fitted rates from the atlas files (see below; not needed to make the figures) |
| `run_all.sh` | runs everything above in order |

## Stored results of slow steps

`run_all.sh` makes the figures from these files. The commands below remake them.

| File | Remade by |
|---|---|
| `Tabula_*/estimate_*/`: fitted k_on, k_off and k_eff of every gene in every group | the pipeline in `fitting/` (computing cluster; see below) |
| `Tabula_*/selected_groups*.csv`: the groups analysed | `make_selected_groups*.py` in `fitting/` (step 2 of the Tabula Sapiens pipeline, step 4 of the others) |
| `fig1_simulation/fig1_reference.npz` | `cd fig1_simulation && python fig1_reference.py 100` (about an hour; needs `pip install numba==0.61.0`) |
| `synthetic_validation/estimate/`: true and fitted parameters of the 560 synthetic genes | `cd synthetic_validation && julia generate_telegraph_synthetic_thinned.jl && julia -t auto mle_telegraph_batch_synthetic.jl` (Julia 1.10.9 with the packages of `fitting/install_julia_packages.jl`; about 6 minutes on 16 cores). The simulated counts (380 MB) are written to `synthetic_validation/data/`, and the new fits replace the stored ones |
| `bootstrap_parametric/pboot/` | on a Grid Engine cluster `bootstrap_parametric/run_pboot_eddie.sh` (one array task per replicate, 150 tasks; the stored replicates were made this way on Eddie), or without a cluster the commands in the header of `bootstrap_parametric/make_figS13.sh` (slow for G39, which has 8,530 cells). Both need the Tabula Sapiens cell metadata (see Data) |

All three simulations use fixed random seeds.

## From the atlas files to the fitted rates, step by step

The fitted rates in `Tabula_*/estimate_*/` were made from the public atlas files with the pipeline in
`fitting/`: list the groups of an atlas (inventory), select those with at least 1000 cells, write one raw-count
matrix per group, and fit the telegraph model to every gene of every group (`fitting/mle_telegraph_batch.jl`).
To redo it:

1. **Install the software, once.** Python 3.11 or newer with `pip install -r fitting/requirements.txt` (to read
   the `.h5ad` files), and Julia 1.10.9 with the packages of the fit, at the versions used:
   `cd fitting && julia install_julia_packages.jl`.
2. **Run the steps of one atlas in its folder**, one at a time, each after the previous one has finished:

   ```bash
   cd fitting/Tabula_Sapiens           # or fitting/Tabula_Muris_Senis, fitting/Tabula_Microcebus
   bash run_TS_pipeline.sh 1           # then 2, 3, ...   (run_TMS_pipeline.sh, run_TMC_pipeline.sh)
   bash run_TS_pipeline.sh status      # how many groups have been fitted
   ```

   The comment of each step in the script says what it does and what it writes. The download step fetches the
   atlas files into the atlas folder's `h5ad/`; if you have downloaded them already, put them there (names in
   the table) and skip that step.
3. **Copy the results into the repository** (the last step prints which files), then run `bash run_all.sh`.

| Atlas | Steps of the pipeline script | Atlas files, in `h5ad/` | Groups |
|---|---|---|---|
| Tabula Sapiens | 1 inventory (from the 67 MB cell table), 2 selection, 3 download, 4 extract, 5 fit, 6 copy back | the 22 organ files `TS_<Organ>.h5ad` (about 17 GB zipped) | 106 |
| Tabula Muris Senis | 1 download, 2 inspect, 3 inventory, 4 selection, 5 extract, 6 fit, 7 copy back | `tabula-muris-senis-droplet-official-raw-obj.h5ad` | 36 age-pooled, 30 single-mouse |
| Tabula Microcebus | 1 download, 2 inspect, 3 inventory, 4 selection, 5 extract, 6 fit, 7 copy back | `LCA_complete_wRaw_toPublish.h5ad` (9 GB) | 26 |

For the paper the pipeline ran on a Grid Engine cluster (Eddie, University of Edinburgh). There the download,
extract and fit steps are queued with `qsub`, the fits as array jobs with one group per task; the job scripts
(`job_*.sh`) use Eddie's module names and resources, which you may need to change for another cluster. Where
there is no `qsub`, the same steps run on the machine itself, and the fit step fits all groups in one Julia
run on all cores (`julia -t auto`). Extraction loads one organ or tissue at a time and needs about 64 GB of
memory; a fit takes from minutes to many hours per group, depending on its numbers of cells and genes.

The inventories of all three atlases are included (`fitting/*/inventory_*/manifest.csv`), so the selection can
be rerun without the atlas files; it reproduces the `selected_groups*.csv` files exactly. For Tabula Microcebus
the selection uses the inventory without the filter for possibly contaminated barcodes
(`inventory_TMC_nocontamfilter/manifest.csv`, 989 groups, 39 of them with at least 1000 cells, 26 selected).
Step 3 also makes an inventory with that filter (`inventory_TMC/`, 936 groups), only for comparison; it selects
21 groups and is not included.

## Notes

* **Fig 2, S1 and S2 Figs.** These scripts were written for this repository from the methods described in the
  paper. `fig2_phase_diagram.py` and `unimodality.py` reproduce the published figures and the numbers of the
  uniqueness check in S1 Text.
* **S4–S6 Figs** are drawn from the stored fits of the paper's synthetic-data run. `plot_recovery_thinned.py`
  also prints the median errors quoted in S1 Text and in the S4–S6 captions, and writes them to
  `synthetic_validation/figures/stats_*.csv`.
* **Package versions.** With the versions in `requirements.txt`, `run_all.sh` reproduces every table and data
  file of the paper exactly. The figures have the same content as the published ones, but some of those were
  drawn with a newer matplotlib, so tick labels and fonts can differ slightly.
* **Sequencing depth.** `main_figure_TMS.py` and `main_figure_TMC.py` can also read per-cell files written on
  the cluster (`prepared_*/`), which are not included. Without them, the sequencing-depth columns of the group
  summaries (and, for mouse lemur, the contamination column) are left empty; no figure, table or number of the
  paper uses these columns.

## Software

* Python 3.10 to 3.13 (`run_all.sh` was tested with 3.10 and 3.13), with the packages in `requirements.txt`.
* For the pipeline in `fitting/` only: Python 3.11 or newer with the packages in `fitting/requirements.txt`, and
  Julia 1.10.9 with the packages installed by `fitting/install_julia_packages.jl`. The same Julia packages remake
  the synthetic data and fits in `synthetic_validation/`.
* A C compiler with OpenMP (`gcc`), only to remake the stored bootstrap replicates.

## Data

* **Atlases** (only for `fitting/`, which downloads them): Tabula Sapiens release 1.0
  ([doi:10.6084/m9.figshare.14267219](https://doi.org/10.6084/m9.figshare.14267219)), Tabula Muris Senis
  droplet data ([doi:10.6084/m9.figshare.8273102](https://doi.org/10.6084/m9.figshare.8273102); GEO GSE132042)
  and Tabula Microcebus v1.0 ([doi:10.6084/m9.figshare.14468196](https://doi.org/10.6084/m9.figshare.14468196)).
* **Tabula Sapiens cell metadata** (`Tabula_Sapiens_metadata.csv`, 67 MB, not included), only to remake the
  bootstrap replicates: download it from https://ndownloader.figshare.com/files/40066912 into `Tabula_Sapiens/`.
* **S3 Fig** is drawn from the supplementary table `41586_2018_836_MOESM3_ESM.xlsx` of Larsson et al., Nature
  565, 251–254 (2019), which is not included; download it from the article page into the repository root.
* **Gene Ontology** (`GO_data/`): `go-basic.obo`, `goa_human.gaf.gz` and the NCBI file
  `Homo_sapiens.gene_info.gz`; versions and download dates are in `VERSIONS.txt`. GO data are available under
  CC BY 4.0.

## License

TODO: add a license before making the repository public.
