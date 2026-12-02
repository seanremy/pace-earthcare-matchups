# Datasets

This folder holds PEM datasets for you to use. A dataset has a name, a description, some metadata, and a list of matchups.

Each file records only the PACE and EarthCARE file paths, relative to your data directory (`PACE_EARTHCARE_DATA_PATH`, which defaults to `{repo_root}/data`). Overlap masks are **not** stored. When you load a dataset, PEM downloads any missing files, then computes overlap masks. If overlap masks are already locally present, PEM does not recompute them.

## Datasets Table

You can share datasets with other PEM users with the associated .yaml files. The following table describes the "official" datasets included with PEM:

| Name | Description | PACE Product | EarthCARE Products |
| ---- | ----------- | ------------ | ------------------ |
| cbl_clouds_andean_coast_20251201_to_20260301  | Scenes containing contrasting boundary layer clouds near the western coast of South America, between December 1, 2025 and March 1, 2026 | PACE_OCI_L2_CLOUD | ACM_CAP_2B |

## Creating a dataset

```python
from pace_earthcare_matchups.dataset import Dataset

dataset = Dataset(
    name="cbl_clouds_andean_coast_20251201_to_20260301",
    description="Scenes containing contrasting boundary layer clouds near the "
    "western coast of South America, between December 1, 2025 and "
    "March 1, 2026",
    matchups=matchups,  # e.g., the output of get_matchups(...)
)
dataset.to_yaml()  # writes datasets/cbl_clouds_andean_coast_20251201_to_20260301.yaml
```

Dataset names may contain only letters, digits, `_`, `-`, and `.`. The file name is always `{name}.yaml`.

## Loading a dataset

Since all missing files get downloaded and masks are recomputed during this step, loading a dataset for the first will take some time, but it should be faster than searching for matchups.

```python
from pace_earthcare_matchups.dataset import load_dataset

dataset = load_dataset("cbl_clouds_andean_coast_20251201_to_20260301")
```

To load a `.yaml` file stored somewhere else, do:
```python
from pace_earthcare_matchups.dataset import Dataset

dataset = Dataset.from_yaml(path)
```

You can then access `dataset.matchups`, and work with matchups as normal.

## Adding an "official" dataset to PEM

If you have a great set of matchups that other researchers could benefit from, feel free to add your dataset to the table above. To do so, fork this repo, make a PR with your dataset .yaml file in the `datasets` folder and edit the table in this file.

## A note of caution on product versions

PACE and EarthCARE products may have been updated since the creation of a dataset. PEM will download the latest product versions (whatever's available on NASA CMR and ESA STAC). When reproducting others' work, be sure to double check that the version or baseline has not changed.