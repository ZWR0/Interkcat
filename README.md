# Interkcat

Interkcat predicts enzyme turnover number (*k*<sub>cat</sub>) from an amino acid sequence and a substrate SMILES string. Separate models predict the Michaelis constant (*K*<sub>m</sub>) and catalytic efficiency (*k*<sub>cat</sub>/*K*<sub>m</sub>). The model combines ESM-2 sequence representations with a graph attention network for the substrate through bidirectional cross-attention.

[Model weights and evaluation data](https://huggingface.co/zwr0/Interkcat) · [Model definition](Codes/model.py) · [Figure sources](#paper-figures) · [Supplementary analyses](Supplementary/)

![Interkcat architecture, kinetic predictions and attention analyses](Figures/Figure1/Figure1.png)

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

Open each notebook with its own directory as the working directory. The main figures can be viewed directly below. The plotting notebooks use the supplied tables, attention arrays and structural renders. Model evaluation and training require additional downloads.

- **Model weights.** Follow the [model card](https://huggingface.co/zwr0/Interkcat) for loading a checkpoint. For the single-run KCAT analyses, place the [seed 1234 weights](https://huggingface.co/zwr0/Interkcat/resolve/4e351d4337fbf974b39915cd4edfa00441b65f96/KCAT/interkcat_both_lr0.0001_bs128_md256_seed1234/best_interkcat_model.pth) at `checkpoints/KCAT/best_interkcat_model.pth`. This was the highest test R² among the five KCAT runs. Running `Codes/model.py` by itself only checks the model interface with an untrained prediction head.
- **Protein encoder.** The model uses [ESM-2 150M](https://huggingface.co/facebook/esm2_t30_150M_UR50D). The training scripts can also use a local copy prepared with the [download notebook](Codes/ESM-2-model_download.ipynb).
- **Training.** Run the desired training script from the repository root, for example `python Codes/training/Kcat_train.py`. Outputs are written under `runs/KCAT`, `runs/KM` or `runs/KKM`. Full training requires substantial compute.
- **Environment.** The environment file lists shared dependencies. Choose a PyTorch build compatible with your hardware. PyMOL is optional for regenerating molecular views. Some plots use Arial.

## Paper figures

| Figure | Contents | Source | Key inputs |
| --- | --- | --- | --- |
| [1](Figures/Figure1/Figure1.png) | Framework overview | [Notebook](Figures/Figure1/Figure1.ipynb) | [Benchmarks](Data/benchmarks/), [structure views](Figures/Figure5/renders/) and [case data](Figures/Figure7/sources/Figure7_Source_data.xlsx) |
| [2](Figures/Figure2/Figure2.png) | Model architecture | [Editable slides](Figures/Figure2/Figure2.pptx) | [Model definition](Codes/model.py) |
| [3](Figures/Figure3/Figure3.png) | Kinetic datasets and benchmarks | [Notebook](Figures/Figure3/Figure3.ipynb) | [Kinetics](Data/kinetics/) and [benchmark table](Data/benchmarks/GotEnzymes2_Interkcat_model_performance.csv) |
| [4](Figures/Figure4/Figure4.png) | Turnover predictions and similarity | [Notebook](Figures/Figure4/Figure4.ipynb) | [Predictions](Figures/Figure4/EITLEM_KCAT_predictions.csv) and [similarities](Figures/Figure4/Test_similarity.csv) |
| [5](Figures/Figure5/Figure5.png) | Attention and experimental structures | [Notebook](Figures/Figure5/codes/Figure5.ipynb) | [Attention arrays](Figures/Figure5/M2P_Attention/), [PDB files](Figures/Figure5/pdb/) and [renders](Figures/Figure5/renders/) |
| [6](Figures/Figure6/Figure6.png) | Wild-type and variant groups | [Notebook](Figures/Figure6/Figure6.ipynb) | [Variant records](Data/mutations/Mutant-info.csv) |
| [7](Figures/Figure7/Figure7.png) | Structural assessment of ITS regions | [Notebook](Figures/Figure7/codes/Figure7.ipynb) | [Source workbook](Figures/Figure7/sources/Figure7_Source_data.xlsx) and [renders](Figures/Figure7/renders/) |

Figure 4 describes one KCAT test split. The five-run summary appears in Figure 3. For Figure 5, the original camera settings file (`views.json`) is unavailable. The supplied renders and projected coordinates support figure assembly without rerendering. Figure 7 uses saved views by default. The optional rendering code requires PyMOL.

## Supplementary material

- [Kinetic prediction plots](Supplementary/kinetics/)
- [Attention and entropy analyses](Supplementary/attention/)
- [Structural validation and individual case profiles](Supplementary/structural_validation/) and [analysis notebooks](Figures/Figure7/codes/)
- [Exploratory statistical comparisons](Supplementary/statistics/)
- [Virtual engineering analysis](Supplementary/virtual_engineering/)

## Data and credits

Kinetic records derive from EITLEM-Kinetics (Shen et al., *Chem Catalysis* **4**, 101064, 2024). The [comparison table](Data/benchmarks/GotEnzymes2_Interkcat_model_performance.csv) identifies the GotEnzymes2 benchmark results and Interkcat evaluations separately. Structural analyses draw on PDB, UniProt and AlphaFold DB records. We acknowledge ESM-2, PyTorch Geometric, RDKit, Biopython and [Progres](https://github.com/greener-group/progres).

The source code is released under the [MIT License](LICENSE). Refer to the original providers for the terms governing third-party data and models.
