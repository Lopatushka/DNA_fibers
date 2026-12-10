# DNA Fiber Analysis

A Python pipeline for automated analysis of DNA fiber assay measurements exported from ImageJ/Fiji.

The project aggregates measurements from multiple experiments, converts fiber lengths into physical units, calculates replication parameters, performs statistical analysis, and generates publication-quality figures.

---

## Features

- Import measurements from multiple CSV files
- Aggregate data from nested directories
- Convert fiber lengths from pixels to micrometers
- Calculate:
  - Replication fork speed (kb/min)
  - Inter-origin distance (kb)
- Automatic sample and ROI annotation
- SuperPlots: fibers and means of replicates on one figure, with fold changes and confidence intervals
- Test on the means of independent experiments, with Dunnett's (or Holm, Benjamini–Hochberg) correction
- Mann–Whitney U tests on the fibers of one experiment, corrected for multiple comparisons
- Publication-quality figures (editable PDF and 600 dpi PNG)
- Export summary statistics to Excel

---

## Project structure

```
DNA_fibers/
│
├── FIJI/
│   ├── preprocess.py              # Fiji script: split channels, enhance contrast
│   ├── manual_measure.py          # Fiji script: measure a folder of images
│   └── oneimage_measure.py        # Fiji script: measure one image
├── notebooks/
│   ├── superplots_mutants.ipynb   # MAIN RESULT: all experiments with ORC1 MGS mutants
│   ├── superplots_aptamers.ipynb  # MAIN RESULT: all experiments with ORC1 aptamers
│   ├── mutants.ipynb              # one experiment, full quality control
│   ├── mutants_short.ipynb        # one experiment, short version
│   ├── aptamers.ipynb             # one experiment, full quality control
│   ├── utils.py                   # loading, processing, statistics
│   └── plotting.py                # figures
├── examples/
├── requirements.txt
└── README.md
```

---

## Requirements

Python 3.10+

Required packages:

```bash
pip install pandas numpy scipy matplotlib statsmodels openpyxl
```

or

```bash
pip install -r requirements.txt
```

---

## Input data

The pipeline expects CSV files exported from ImageJ/Fiji.

Example directory structure:

```
input/
├── WT/
│   ├── WT_01.csv
│   └── WT_02.csv
│   └── ...
├── siSCR/
│   ├── siSCR_01.csv
│   └── siSCR_02.csv
│   └── ...
├── siORC1/
│   ├── siORC1_01.csv
│   └── siORC1_02.csv
│   └── ...
└── ...
```

The example of appropriate CSV files see in the `examples` folder:

---

## Workflow

1. Run `preprocess.py` in Fiji/ImageJ to split channels and enhance the brightness/contrast.
2. Run `manual_measure.py` in Fiji/ImageJ to measure inter-origin distances and fiber lengths. Measure the two tracks of a fiber one after the other: consecutive rows are paired.
3. **One experiment:** copy `mutants.ipynb` or `aptamers.ipynb`, set the folders, the calibration and `SAMPLE_RULES` (file name → sample name), and run it from top to bottom.
4. **Several experiments:** add one entry per independent experiment to `EXPERIMENTS` in a `superplots_*.ipynb` notebook and run it.

### Which statistics to report

Fibers of one experiment are not independent, so base conclusions on the means of replicates (`superplots_*.ipynb`, n = number of experiments). The Mann–Whitney tests on fibers describe one experiment. See Lord *et al.*, *J Cell Biol* 2020.

---

## Output

The pipeline generates:

- aggregated datasets
- replication fork speed tables
- inter-origin distance tables
- statistical comparisons
- publication-quality figures

---


## Citation

If you use this code in your research, please cite the associated publication (when available).

---

## Author

Elena Lopatukhina