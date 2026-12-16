# From coast to consumer: Disparities in El Niño risk across global marine aquaculture

[Marine_Aquaculture_Panel_Data.xlsx](Marine_Aquaculture_Panel_Data.xlsx) contains the historical, seasonal and scenario data, with an index and field definitions. [Main](Main) contains the main and Extended Data figures. [SI](SI) groups the 27 supplementary figures by part. Each figure folder has one data file, one Python entry point and one approved PDF. In a data ZIP, the CSV files preserve the archived source tables. [Shared code and inputs](Main/Reproduction) are grouped in ZIP files. The reproduction entry points unpack the required files into a separate working directory. Keep the numbered ZIP parts in their repository folders. Preparation joins them and verifies the original file hashes. The analysis code ZIP can be opened directly to inspect the scripts. [Supplementary data tables](SI/Tables) are separate from the figure data.

The archived source tables are available in Supplementary Data 2. Two joint-draw CSV tables use XZ compression. The preparation script restores the gzip CSV files used in the analysis.

[Supplementary Data 4](SI/Tables/Supplementary_Data_4.zip) contains the adaptation tables and analysis summary. Two companion files contain all 4,000 combinations of four climate models and 1,000 paired historical refits. Either file can be opened directly with `numpy.load` using `allow_pickle=False`.

- [Production and timing](SI/Tables/paired_outcomes_production.npz) covers 96 producer economies. The first axis of each outcome array corresponds to the model and refit.
- [Sourcing and combined scenarios](SI/Tables/paired_outcomes_sourcing.npz) covers 184 destinations under two network weighting schemes. Each row represents a destination and weighting scheme. Columns follow the same model and refit order as the production file.

The preparation command below combines both files into `reference/paired_outcomes.npz` in the working directory. The shared `model` and `draw` indices are checked before merging. No model fitting is required to read the deposited results.

After preparation, the following optional command recalculates the outcomes from the analysis inputs.

```bash
python ../aquaculture-work/addendum/global_adaptation/analyze_global_adaptation.py ../aquaculture-work/original ../aquaculture-work/reference/Supplementary_Data_2_full_csv_updated.zip ../aquaculture-adaptation
```

## Historical disparities across economies

[Section S1.6 analysis](SI/Part1/historical_disparities.py) compares the 1990–2020 gross production loss rate (gross production loss divided by observed production) and the consumer El Niño risk footprint (ENRF, mapped gross risk divided by covered supply). The comparison uses the same 64 economies as [Fig. S7](SI/Part1/Fig_S07/Data.csv). Each economy has equal weight. The spread is the 90th percentile minus the 10th percentile. The difference in spreads is the production spread minus the ENRF spread, in percentage points. Ranks run from highest to lowest, with average ranks for ties.

The [companion archive to Supplementary Data 1](SI/Tables/Supplementary_Data_1_disparities.zip) contains three tables.

- `economies.csv` gives the fitted rates, denominators, coverage and ranks.
- `summary.csv` reports fitted values and paired empirical ranges for the main sample, higher coverage thresholds (80% and 90%), complete 31-year records and economies with a domestic supply link.
- `paired_refits.csv` contains results for all 1,000 paired refits in each sample. Each sample uses the same refit identifiers.

From the repository root, run the first command to check the deposited tables against the historical inputs and Fig. S7. The second command writes a new archive to an unused path. Both require NumPy and pandas and use the archived paired refits directly.

```bash
python SI/Part1/historical_disparities.py
python SI/Part1/historical_disparities.py --output ../historical_disparities.zip
```

## Historical exposure and production diagnostics

[Supplementary Data 1, historical diagnostics](SI/Tables/Supplementary_Data_1_diagnostics.zip) contains the additional sensitivity analyses in Supplementary Notes 1, 2, 3 and 9. Its README describes the columns, model specifications and interval definitions. The archive accompanies the existing workbooks and figure data.

[The diagnostic script](SI/Part1/historical_diagnostics.py) reads the panel workbook and the three shared input archives in Main/Reproduction directly. It compares regional controls, event omissions, spatial assignments, held-out production shares, monthly coastal temperature and annual chlorophyll associations, and lead tests. The spatial rankings are descriptive. Held-out shares use realised climate inputs. Fig. S11 and Table S8 retain the archived exposure index. The additional annual chlorophyll results use the primary LOWESS30 index.

After installing the requirements below, run the first command to refit the models and check the results against the deposited archive. The second command creates a new ZIP at an unused path. No preparation step or external data download is required.

```bash
python SI/Part1/historical_diagnostics.py --verify
python SI/Part1/historical_diagnostics.py --output ../historical_diagnostics.zip
```

## Reproduce

Install Python 3.14 dependencies from the repository root. Use Node.js, Playwright and Arial to render the supplementary figures.

```bash
python -m pip install -r Main/Reproduction/requirements.txt
python Main/Figure1/Reproduce.py --workdir ../aquaculture-work --output ../aquaculture-figures/Figure1.pdf
npm install --no-save playwright
npx playwright install chromium
python SI/Part3/Fig_S16/Reproduce.py --workdir ../aquaculture-work --plot-only --output ../aquaculture-figures/Fig_S16.pdf
```

Each entry point runs the shared analysis and exports that figure. Use `--plot-only` for an export from the deposited plotting inputs, or reuse `--workdir` across figures. Scientific refits and exports are separate steps. The final layouts use frozen vector layers where applicable, and the original numerical plotting routines for Figs. S13, S16 and S22. Local source checks that reopen provider data use a fresh directory and `--local-inputs`.

```bash
python Main/Reproduction/prepare_reproduction.py --verify-only
python Main/Reproduction/prepare_reproduction.py --workdir ../aquaculture-work
python ../aquaculture-work/original/Reproduction/run.py analysis
```

The first entry-point example and the standalone analysis commands are alternatives. Choose a fresh `--workdir` when running the preparation command directly.

[Variable definitions](Main/Reproduction/Variable_Dictionary.csv) · [Data sources](Main/Reproduction/Data/Provenance/Source_Access.csv) · [Supplementary figure and table crosswalk](SI/Supplementary_Material_Crosswalk.csv)

Running the Fig. S1 entry without `--plot-only` also reruns the annual exposure-window sensitivity in Table S2. The Fig. S8 entry reruns the holdout evaluation in Table S3 from the included 2021–2024 FAO records. A fresh preparation with `--local-inputs` also enables the original-download checks for FAO, ARTIS, and NOAA.

