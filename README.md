# WM-charts

Research code for white-matter lifespan normative modelling and prediction. The modelling framework was adapted from [Population-specific-brain-charts](https://github.com/sunlianglong/Population-specific-brain-charts) and [brainchart/Lifespan](https://github.com/brainchart/Lifespan). Original source notices are retained. The upstream licence is included in [LICENSE](LICENSE).

## Requirements

Linux, Bash, Python 3.10+, GNU `xargs`, R and the R packages `gamlss`, `gamlss.dist`, `gamlss.data`, `nlme`.

```r
install.packages(c("gamlss", "gamlss.dist", "gamlss.data", "nlme"))
```

## Input format

Prepare a UTF-8 CSV containing one row per observation. Participants' data are not included in this repository.

| Column | Description |
|---|---|
| `eid` | Unique participant identifier. |
| `Age` | Age in years, strictly positive; transformed to log age during modelling. |
| `Sex` | Numeric coding: `0` for female, `1` for male. |
| `SITE` | Site identifier. |
| `SITE_Manufacturer` | Site and manufacturer combination; the default random-effect grouping column. Construct it consistently in advance. |
| `Diagnosis` | Diagnosis label; `NC` denotes training controls. |
| `Time` | Baseline is `0`; when present, training selects baseline rows. |
| Feature columns | Numeric measures, including `CerebralWhiteMatterVol`, `WhiteSurfArea`, `GlobalSkeletonMeanFA`, `GlobalSkeletonMeanMD`, `GlobalSkeletonMeanAD`, `GlobalSkeletonMeanRD`, or region-level names ending in `.FA`, `.MD`, `.AD`, `.RD`. |

The training wrapper searches feature columns from `CerebralWhiteMatterVol` onward. Place this column before the remaining features. Values and measurement units should be consistent across datasets. The default study column can be changed using `STUDY_SOURCE`.

## Training

Run from the repository root. For example, provide your own `data/train.csv`, and write outputs to the model group `example/model`:

```bash
export RSCRIPT_BIN="$(R RHOME)/bin/Rscript"
export STUDY_SOURCE="SITE_Manufacturer"
export TRANSFORMED_3SIGMA_FILTER="1"

bash scripts/train.sh data/train.csv example/model 1
```

The last argument sets the maximum number of simultaneous feature jobs. The script selects the six global features and regional DTI features present in the input, and runs feature-wise training. Outputs are written to `Code_and_Data/Model/example/model/`.


