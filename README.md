# El Niño risks in marine aquaculture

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

