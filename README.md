# Cancer hospitalisation costs and financial hardship in India before and after PM-JAY

Analysis code for the article:

> Thambi Vijay SR, Alasmari AA, Vadivel T, MK V, Udaiyan S. *Insured but still exposed? Cancer hospitalisation costs and financial hardship in India before and after PM-JAY: evidence from national surveys in 2017–18 and 2025.* Submitted to the International Journal for Equity in Health.

The four Jupyter notebooks rebuild every table and figure in the article from the unit-level files of two rounds of India's National Sample Survey (NSS) on household social consumption: health:

| Round | Period | Microdata catalogue |
|---|---|---|
| NSS 75th round, Schedule 25.0 | July 2017 – June 2018 | microdata.gov.in, catalogue 152 |
| NSS 80th round | January – December 2025 | microdata.gov.in, catalogue 290 |

## Data access

**The raw NSS files are not included in this repository.** The terms of use of the MoSPI microdata portal do not allow them to be redistributed. They are free to download after registration at <https://microdata.gov.in>. See [`data/README.md`](data/README.md) for the exact files that the notebooks need and where to put them.

The `results/` folder holds only aggregated, survey-weighted estimates (no household or person records).

## Repository contents

```
notebooks/
  01_data_checks_and_harmonisation.ipynb  sample sizes, household keys, survey weights, code lists; builds the harmonised tables
  02_costs_hardship_models.ipynb          CPI adjustment, Tables 1-2 (OOPE, distress financing, CHE), two-part model,
                                          difference-in-differences and triple difference (Table 3)
  03_causal_forest.ipynb                  causal forests (econml CausalForestDML): government-funded insurance in 2025,
                                          subgroup effects, calibration and SHAP; supplementary 2017-18 to 2025 analysis
  04_publication_figures.ipynb            Figures 1-4 of the article
src/
  nss_cancer_harmonise.py                 harmonisation script (each notebook also writes an identical copy of it)
results/
  figures/                                Figures 1-4 as submitted (PNG, 400 dpi)
  tables/                                 aggregated data behind Figures 1-4
data/README.md                            how to obtain and place the NSS files
requirements.txt                          Python packages and the versions used
```

## How to run

Run the notebooks in order (1 → 4). Each notebook is self-contained: it writes the harmonisation script and rebuilds the analysis data, so notebooks 2–4 can also be run on their own. Notebook 4's Figure 4 reads `forest_main_subgroups.csv` and `forest_main_summary.csv`, which notebook 3 writes.

**Option A – Jupyter on your own computer**

```bash
git clone https://github.com/<your-username>/pmjay-cancer-financial-protection.git
cd pmjay-cancer-financial-protection
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
jupyter lab
```

By default the notebooks look for the unzipped NSS folders in your `Downloads` folder (`Downloads/CSV_HSCH_75` and `Downloads/CSV_data_household_social_consumption_heaith_Jan_Dec25`) and write outputs to `Downloads/NSS_clean`. To use other folders, set the environment variables `NSS_R75`, `NSS_R80` and `NSS_OUT` before starting Jupyter.

**Option B – Google Colab**

Open a notebook in Colab and choose *Runtime → Run all*. Two upload boxes appear, one for each round's folder; select all CSV files in each. Results are downloaded as a zip file at the end.

## Methods in brief

- Survey weights: 75th round `MULT/100` where `NSS == NSC`, otherwise `MULT/200`; 80th round `mult/100`. Standard errors are clustered on first-stage units (FSU).
- Prices: 2017-18 rupees converted to 2025 rupees with the official all-India CPI (2012 = 100), factor 1.428.
- Cancer = ailment code 13; childbirth (codes 87–89) excluded; comparison group = heart disease and diabetes.
- Outcomes: out-of-pocket expenditure (OOPE) per hospitalisation, catastrophic health expenditure (CHE) at 10% and 25% of household consumption, and distress financing (borrowing or sale of assets).
- Models: two-part model (logit + gamma GLM with log link), linear-probability difference-in-differences, triple difference on each state's change in government-funded coverage, state dose–response, and causal forests with AIPW scores.
- Random seeds are fixed in the notebooks, so reruns reproduce the published numbers.

The estimates come from two cross-sections and are associations, not causal effects of PM-JAY.

## Software

Analysed with Python 3.13 (versions in `requirements.txt`). The notebooks also run on Google Colab's default Python.

## Citation

If you use this code, please cite the article above (and this repository; see `CITATION.cff`).

## Licence

Code: MIT licence (see `LICENSE`). Aggregated results in `results/`: CC BY 4.0. The NSS microdata remain subject to MoSPI's terms of use.

## Contact

Sriram Ragul Thambi Vijay, School of Management, CMR University, Bengaluru, India – Sriram.r@cmr.edu.in
