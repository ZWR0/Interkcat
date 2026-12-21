# Interkcat

Interkcat predicts enzyme turnover number (*k*<sub>cat</sub>) from an amino acid sequence and a substrate SMILES string. Separate models predict the Michaelis constant (*K*<sub>m</sub>) and catalytic efficiency (*k*<sub>cat</sub>/*K*<sub>m</sub>). The model combines ESM-2 sequence representations with a graph attention network for the substrate through bidirectional cross-attention.

[Model weights and evaluation data](https://huggingface.co/zwr0/Interkcat) · [Model definition](Codes/model.py) · [Figure sources](#paper-figures) · [Structure files](#structure-files-and-molecular-views) · [Supplementary analyses](Supplementary/)

![Interkcat architecture, kinetic predictions and attention analyses](Figure/Figure1/Figure1.png)

## Models and datasets

Each task has five runs with its own random splits of EITLEM-Kinetics records. The table reports test R² as mean ± standard deviation across the five runs (`ddof=0`). Predictions are on a log₁₀ scale.

| Task | Training data | Test R² | Training code | Weights and logs | Metrics |
| --- | --- | --- | --- | --- | --- |
| Turnover number | [34,140 records](Data/kinetics/EITLEM_KCAT.csv) | 0.677 ± 0.012 | [KCAT](Codes/training/Kcat_train.py) | [KCAT runs](https://huggingface.co/zwr0/Interkcat/tree/main/KCAT) | [CSV](Data/benchmarks/Interkcat_KCAT_metrics.csv) |
| Michaelis constant | [28,294 records](Data/kinetics/EITLEM_KM.csv) | 0.634 ± 0.007 | [KM](Codes/training/KM_train.py) | [KM runs](https://huggingface.co/zwr0/Interkcat/tree/main/KM) | [CSV](Data/benchmarks/Interkcat_KM_metrics.csv) |
| Catalytic efficiency | [13,262 records](Data/kinetics/EITLEM_KKM.csv) | 0.570 ± 0.010 | [KKM](Codes/training/KKM_train.py) | [KKM runs](https://huggingface.co/zwr0/Interkcat/tree/main/KKM) | [CSV](Data/benchmarks/Interkcat_KKM_metrics.csv) |

### Run-level results

The [validation results](Data/5_Independent_Validations/) include the original metrics and training history for each of the five runs per task. In each [summary table](Data/benchmarks/), the `source_file` column names the matching file in the task folder. For example, [KCAT trial 1](Data/5_Independent_Validations/KCAT/best_checkpoint_metrics1.csv) pairs with [training history 1](Data/5_Independent_Validations/KCAT/training_metrics1.csv). Trial numbers are local to each task.

## Local setup

```bash
git clone https://github.com/ZWR0/Interkcat.git
cd Interkcat
conda env create -f environment.yaml
conda activate interkcat_env
jupyter lab
```

The [figure table](#paper-figures) links to the finished images and their sources. Run plotting notebooks from their own directories. For Figures 5 and 7, adjust the [local paths](#structure-files-and-molecular-views) before running the notebooks. Model evaluation and training require additional downloads.

- **Model weights.** Follow the [model card](https://huggingface.co/zwr0/Interkcat) for loading a checkpoint. For the single-run KCAT analyses, place the [seed 1234 weights](https://huggingface.co/zwr0/Interkcat/resolve/4e351d4337fbf974b39915cd4edfa00441b65f96/KCAT/interkcat_both_lr0.0001_bs128_md256_seed1234/best_interkcat_model.pth) at `checkpoints/KCAT/best_interkcat_model.pth`. This was the highest test R² among the five KCAT runs. Running `Codes/model.py` by itself only checks the model interface with an untrained prediction head.
- **Protein encoder.** The model uses [ESM-2 150M](https://huggingface.co/facebook/esm2_t30_150M_UR50D). The training scripts can also use a local copy prepared with the [download notebook](Codes/ESM-2-model_download.ipynb).
- **Training.** Run the desired training script from the repository root, for example `python Codes/training/Kcat_train.py`. Outputs are written under `runs/KCAT`, `runs/KM` or `runs/KKM`. Full training requires substantial compute.
- **Environment.** The environment file lists shared dependencies. Choose a PyTorch build compatible with your hardware. PyMOL is optional for regenerating molecular views. Some plots use Arial.

## Paper figures

| Figure | Contents | Source | Key inputs |
| --- | --- | --- | --- |
| [1](Figure/Figure1/Figure1.png) | Framework overview | [Notebook](Figure/Figure1/Figure1.ipynb) | [Input tables and images](Figure/Figure1/) |
| [2](Figure/Figure2/Figure2.png) | Model architecture | [Editable slides](Figure/Figure2/Figure2.pptx) | [Model definition](Codes/model.py) |
| [3](Figure/Figure3/Figure3.png) | Kinetic datasets and benchmarks | [Notebook](Figure/Figure3/Figure3.ipynb) | [Kinetics and benchmarks](Figure/Figure3/) |
| [4](Figure/Figure4/Figure4.png) | Turnover predictions and similarity | [Notebook](Figure/Figure4/Figure4.ipynb) | [Predictions](Figure/Figure4/EITLEM_KCAT_predictions.csv) and [similarities](Figure/Figure4/Test_similarity.csv) |
| [5](Figure/Figure5/Figure5.png) | Attention and experimental structures | [Notebook](Figure/Figure5/codes/Figure5.ipynb) | [Attention arrays](Figure/Figure5/M2P_Attention/), [PDB files](Figure/Figure5/pdb/) and [renders](Figure/Figure5/renders/) |
| [6](Figure/Figure6/Figure6.png) | Wild-type and variant groups | [Notebook](Figure/Figure6/Figure6.ipynb) | [Kinetics](Figure/Figure6/EITLEM_KCAT.csv) and [variant records](Figure/Figure6/Mutant-info.csv) |
| [7](Figure/Figure7/Figure7.png) | Structural assessment of ITS regions | [Notebook](Figure/Figure7/codes/Figure7.ipynb) | [Source workbook](Figure/Figure7/sources/Figure7_Source_data.xlsx), [mmCIF files](Figure/Figure7/sources/), [PDB files](Figure/Figure7/pdb/) and [renders](Figure/Figure7/renders/) |

Figure 4 describes one KCAT test split. The five-run summary appears in Figure 3.

### Structure files and molecular views

**Figure 5.** The [analysis code](Figure/Figure5/codes/figure5.py) compares residue attention scores with distances to the reference molecule or ion in each structure. Panel a uses [1PR0](Figure/Figure5/pdb/1PR0.pdb) for distance calculations and the [1PR0 dimer](Figure/Figure5/pdb/1PR0_dimer.pdb) for visualization.

| Panel | Structure | Distance reference | Attention array | PyMOL script | Saved views |
| --- | --- | --- | --- | --- | --- |
| 5a | [1PR0](Figure/Figure5/pdb/1PR0.pdb) | Inosine | [Entry 18566](Figure/Figure5/M2P_Attention/entry_18566_attention.npz) | [PNP](Figure/Figure5/pml/Q12_1PR0_PNP.pml) | [Global](Figure/Figure5/renders/1PR0_global.png) · [Close-up](Figure/Figure5/renders/1PR0_closeup.png) |
| 5b | [4AJ3](Figure/Figure5/pdb/4AJ3.pdb) | NADP⁺ | [Entry 24411](Figure/Figure5/M2P_Attention/entry_24411_attention.npz) | [IDH](Figure/Figure5/pml/Q12_4AJ3_IDH.pml) | [Global](Figure/Figure5/renders/4AJ3_global.png) · [Close-up](Figure/Figure5/renders/4AJ3_closeup.png) |
| 5c | [1UWY](Figure/Figure5/pdb/1UWY.pdb) | Zn²⁺ | [Entry 0](Figure/Figure5/M2P_Attention/entry_0_attention.npz) | [CPM](Figure/Figure5/pml/Q12_1UWY_CPM.pml) | [Global](Figure/Figure5/renders/1UWY_global.png) · [Close-up](Figure/Figure5/renders/1UWY_closeup.png) |

**Figure 7.** The `Cases` sheet in the [source workbook](Figure/Figure7/sources/Figure7_Source_data.xlsx) maps 20 cases (A1–A10 and L1–L10) to 10 experimental structures and 3 AlphaFold models (`AF_*`). Each structure has a [PDB file](Figure/Figure7/pdb/) for visualization and a matching [mmCIF file](Figure/Figure7/sources/) for the [ITS analysis](Figure/Figure7/codes/ITS_Analysis.ipynb). The [sources directory](Figure/Figure7/sources/) also contains the mutation tables and UniProt and AlphaFold JSON records.

**Using saved views.** The repository includes the rendered images and projected coordinates for [Figure 5](Figure/Figure5/renders/) and [Figure 7](Figure/Figure7/renders/). To assemble either figure without PyMOL, run the plotting notebook from its `codes/` directory and set `work_dir = Path.cwd().parent`.

- [Figure 5](Figure/Figure5/codes/Figure5.ipynb) reads the saved views directly. The final cell writes `Fig4.png` by default. Change the output name to `Figure5.png` to match the [published image](Figure/Figure5/Figure5.png).
- [Figure 7](Figure/Figure7/codes/Figure7.ipynb) reads the workbook from `work_dir` by default. Set the input path to `work_dir / "sources" / "Figure7_Source_data.xlsx"`. Keep `RENDER = work_dir / "renders"` and skip both the `_pymol_views` import and the `render_views(...)` call.

**Regenerating views with PyMOL.** For Figure 5, set `here = Path(__file__).resolve().parent.parent` in the [renderer](Figure/Figure5/codes/Figure5_render_views.py) so it finds [views.json](Figure/Figure5/views.json). Update the `load` paths in the [PyMOL scripts](Figure/Figure5/pml/) to `pdb/<filename>.pdb`, keeping the original filenames. For Figure 7, the [rendering helper](Figure/Figure7/codes/_pymol_views.py) reads both coordinate formats. To inspect one case interactively, run its [PyMOL script](Figure/Figure7/pymol/) with `Figure/Figure7/` as the working directory.

## Supplementary material

[Figure_SI](Figure/Figure_SI/) collects supplementary notebooks, input tables and plots. Browse the results by topic below.

- [Kinetic prediction plots](Supplementary/kinetics/)
- [Attention and entropy analyses](Supplementary/attention/)
- [Structural validation and individual case profiles](Supplementary/structural_validation/) and [analysis notebooks](Figure/Figure7/codes/)
- [Exploratory statistical comparisons](Supplementary/statistics/)
- [Virtual engineering analysis](Supplementary/virtual_engineering/)

## Data and credits

Kinetic records derive from EITLEM-Kinetics (Shen et al., *Chem Catalysis* **4**, 101094, 2024). The [comparison table](Data/benchmarks/GotEnzymes2_Interkcat_model_performance.csv) identifies the GotEnzymes2 benchmark results and Interkcat evaluations separately. Structural analyses draw on PDB, UniProt and AlphaFold DB records. We acknowledge ESM-2, PyTorch Geometric, RDKit, Biopython and [Progres](https://github.com/greener-group/progres).

The source code is released under the [MIT License](LICENSE). Refer to the original providers for the terms governing third-party data and models.
