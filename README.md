# Mobility-targeted interventions on airborne and vector-borne diseases

Code and data for the main-text figures of

> B. Poudyal, D. Soriano-Paños & G. Ghoshal, *Contrasting and comparing the efficacy of mobility-targeted
> interventions on airborne and vector-borne diseases*, Communications Physics **8**, 250 (2025).
> https://doi.org/10.1038/s42005-025-02167-1

The code computes the epidemic vulnerability ν of a metapopulation for airborne (ABD) and vector-borne (VBD)
diseases, and the ratio ν^Mod/ν after a mobility intervention, for the synthetic hub–leaf model and for the
22 communes of Santiago de Cali, Colombia.

## Usage

```bash
pip install -r requirements.txt
python make_figures.py
```

Figs. 2–4 need no input data. Figs. 1 and 5 and Table 1 also need the mobility data described under [Data](#data) and
are skipped without it. A full run takes about 15 seconds and writes Figs. 1–5, `table1.csv` and `summary.csv`
(quantiles of every violin) to `figures/`; without the mobility data, the quantiles for Fig. 4 go to
`summary_synthetic.csv`. The random seed is fixed in `make_figures.py`.

## Contents

| Path | Description |
|---|---|
| `model.py` | Vulnerability, LouBar hotspot classification and intervention strategies |
| `make_figures.py` | Figs. 1–5 and Table 1 |
| `data/` | Input data |
| `LICENSE` | MIT License for the code |
| `figures/` | Output |

## Model

`R[i, j]` is the fraction of trips leaving patch *i* that end in patch *j*. Each patch has population *n*, vector
population *m* and area *a*.

| Quantity | Definition | Function |
|---|---|---|
| ABD vulnerability | Largest eigenvalue of C_ij = n_j Σ_l R_il R_jl / a_l (Eq. S3) | `nu_abd` |
| VBD vulnerability | Square root of the largest eigenvalue of C_ij = n_j Σ_l R_il R_jl m_l / (n_l^eff)² (Eq. S13) | `nu_vbd` |
| Hub–leaf model | Eqs. 1 and 2 | `nu_abd_hub_leaf`, `nu_vbd_hub_leaf` |
| Hotspots | LouBar method on population density | `loubar` |
| α, β, γ, κ, δ for Cali | Table 1; κ and δ are averages over hotspots and suburbs | `coarse_grain` |

## Interventions

- **κ = 0 (Fig. 1b).** Mobility flows are rerouted from hotspots to neighboring suburban areas while maintaining the
  total outflow from each hotspot. The distribution is shown over 1,000 iterations. See `kappa_zero`.
- **Strategy I (Figs. 4a, 5a).** δ = 1 − κ. In Cali, δ ~ U(0, 1) and flows are spread equally within hotspots and suburbs.
- **Strategy II (Figs. 4b, 5b).** κ = 1/(γ+1), δ = γ/(γ+1). In Cali, matrix entries are drawn from Gaussians centred
  on these values (standard deviation 0.2) and rows are normalised.

In Fig. 4 the synthetic networks use α, β, κ, δ ~ U(0, 1) and γ ~ U(0.1, 10), with 1,000 samples.

## Data

All Cali results (Figs. 1 and 5, Table 1) use the 2018 data.

| File | Description |
|---|---|
| `cali_patches_2018.csv` | Population, area, container index and mosquito population of each commune. 2018 populations. The container index is the 2018 *Aedes* index from [Datos Abiertos Cali](https://datos.cali.gov.co/dataset/indices-entomologicos-en-sumideros/resource/d8eea072-6d5a-40cc-a7f3-f3df5edff23a). The mosquito population is population × container index. |
| `cali_comunas.*` | Commune boundaries and areas |

**Mobility data.** Mobility patterns were extracted from surveys carried out in 2013 and are available from the authors
upon request. Save the file as `data/cali_trips.csv`, with one row per pair of communes and these columns:

| Column | Description |
|---|---|
| `origin` | Commune where the trip starts (1–22) |
| `destination` | Commune where the trip ends (1–22) |
| `trips` | Number of trips |

`R` is obtained by dividing each count by all trips leaving the origin.

## License

The code is released under the [MIT License](LICENSE). The license covers the code only; data from the city of Cali
remain under the terms of their sources.

## Citation

```bibtex
@article{Poudyal2025,
  author  = {Poudyal, Bibandhan and Soriano-Pa{\~n}os, David and Ghoshal, Gourab},
  title   = {Contrasting and comparing the efficacy of mobility-targeted interventions on airborne and vector-borne diseases},
  journal = {Communications Physics},
  volume  = {8},
  pages   = {250},
  year    = {2025},
  doi     = {10.1038/s42005-025-02167-1}
}
```
