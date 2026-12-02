"""This module handles dataset creation, serialization, and downloading.

A Dataset is a named, described collection of Matchups that can be saved to and loaded
from a ``.yaml`` file. Only the PACE and EarthCARE file paths are serialized, relative to
the data directory, so datasets are portable between users. Overlap masks are not
serialized; they are recomputed (or loaded from the local mask cache) when a dataset is
loaded.
"""

import importlib.metadata
import os
import re
import warnings
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
import yaml
from pystac_client import Client
from tqdm.auto import tqdm

from pace_earthcare_matchups.earthcare import download_missing_earthcare_data
from pace_earthcare_matchups.matchup import (
    MatchEarthcare,
    Matchup,
    compute_matchup,
    get_mask_path,
)
from pace_earthcare_matchups.pace import download_missing_pace_data
from pace_earthcare_matchups.path_utils import PATH_DATA, PATH_DATASETS

_NAME_PATTERN = re.compile(r"[A-Za-z0-9_.-]+")
_URL_ESA_CATALOG = "https://catalog.maap.eo.esa.int/catalogue/"


def _get_library_version() -> str:
    """Get the installed version of pace_earthcare_matchups.

    :returns: Version string, or ``"unknown"`` if the package metadata is unavailable.
    """
    try:
        return importlib.metadata.version("pace_earthcare_matchups")
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


def _to_relative(filepath: Path) -> str:
    """Convert a local data path to a POSIX path string relative to the data directory.

    :param filepath: Path under the data directory.
    :returns: Relative POSIX path string.
    :raises ValueError: If the path is not under the data directory.
    """
    try:
        # don't resolve symlinks: subdirectories of the data directory may be symlinks
        return Path(os.path.abspath(filepath)).relative_to(PATH_DATA).as_posix()
    except ValueError:
        raise ValueError(
            f"Path {filepath} is not under the data directory {PATH_DATA}."
        ) from None


@dataclass
class Dataset:
    """A named collection of matchups, serializable to and from ``.yaml`` files.

    All matchups must share the same PACE collection short name. The EarthCARE short
    names are the union of the EarthCARE products across all matchups.

    :param name: Dataset name, used as the ``.yaml`` file stem. May only contain
        letters, digits, underscores, hyphens, and periods.
    :param description: Free-text description of the dataset.
    :param matchups: List of matchups in this dataset.
    :param created_at: UTC time at which the dataset was created.
    :param version: Version of pace_earthcare_matchups used to create the dataset.
    """

    name: str
    description: str
    matchups: list[Matchup]
    created_at: datetime = field(default_factory=lambda: datetime.now(UTC))
    version: str = field(default_factory=_get_library_version)

    def __post_init__(self) -> None:
        if not _NAME_PATTERN.fullmatch(self.name):
            raise ValueError(
                f"Invalid dataset name '{self.name}': only letters, digits, '_', '-', "
                "and '.' are allowed."
            )
        if len(self.matchups) == 0:
            raise ValueError("A dataset must contain at least one matchup.")
        shortnames_pace = {m.shortname_pace for m in self.matchups}
        if len(shortnames_pace) != 1:
            raise ValueError(
                "All matchups in a dataset must share one PACE short name, got: "
                f"{sorted(shortnames_pace)}"
            )
        # fail early if any paths are outside the data directory
        for matchup in self.matchups:
            _to_relative(matchup.filepath_pace)
            for match in matchup.matches_earthcare:
                _to_relative(match.filepath_earthcare)

    @property
    def shortname_pace(self) -> str:
        """The PACE collection short name shared by all matchups."""
        return self.matchups[0].shortname_pace

    @property
    def shortnames_earthcare(self) -> list[str]:
        """Sorted EarthCARE collection short names appearing in any matchup."""
        return sorted(
            {
                match.filepath_earthcare.parent.name
                for matchup in self.matchups
                for match in matchup.matches_earthcare
            }
        )

    def to_dict(self) -> dict[str, Any]:
        """Convert this dataset to a serializable dictionary, excluding masks.

        :returns: Dictionary representation with paths relative to the data directory.
        """
        return {
            "name": self.name,
            "description": self.description,
            "created_at": self.created_at.isoformat(),
            "version": self.version,
            "shortname_pace": self.shortname_pace,
            "shortnames_earthcare": self.shortnames_earthcare,
            "matchups": [
                {
                    "filepath_pace": _to_relative(matchup.filepath_pace),
                    "filepaths_earthcare": [
                        _to_relative(match.filepath_earthcare)
                        for match in matchup.matches_earthcare
                    ],
                }
                for matchup in self.matchups
            ],
        }

    def to_yaml(self, filepath: Path | None = None) -> Path:
        """Save this dataset to a ``.yaml`` file.

        :param filepath: Destination path. Defaults to ``{repo_root}/datasets/{name}.yaml``.
        :returns: The path the dataset was written to.
        """
        if filepath is None:
            filepath = PATH_DATASETS / f"{self.name}.yaml"
        filepath.parent.mkdir(parents=True, exist_ok=True)
        with open(filepath, "w") as f:
            yaml.safe_dump(self.to_dict(), f, sort_keys=False, width=88)
        return filepath

    @classmethod
    def from_yaml(
        cls,
        filepath: Path,
        download_missing: bool = True,
        use_cached_masks: bool = True,
        save_masks: bool = True,
        verbose: bool = True,
    ) -> "Dataset":
        """Load a dataset from a ``.yaml`` file.

        Downloads any PACE or EarthCARE files missing from the local data directory,
        then loads each matchup's masks from the local mask cache if available, or
        recomputes them otherwise.

        :param filepath: Path to the dataset ``.yaml`` file.
        :param download_missing: If True, download PACE and EarthCARE files that are not
            found locally. If False, missing files raise a FileNotFoundError.
        :param use_cached_masks: If True, load masks previously saved with
            ``Matchup.save()`` instead of recomputing them, when all are present.
        :param save_masks: If True, save newly computed masks to the mask cache.
        :param verbose: If True, show a progress bar.
        :returns: The loaded dataset.
        """
        with open(filepath) as f:
            data = yaml.safe_load(f)

        version = str(data["version"])
        version_installed = _get_library_version()
        if version != version_installed:
            warnings.warn(
                f"Dataset '{data['name']}' was created with pace_earthcare_matchups "
                f"version {version}, but version {version_installed} is installed.",
                stacklevel=2,
            )

        shortname_pace = data["shortname_pace"]
        client_esa = None
        matchups = []
        entries = data["matchups"]
        pbar = tqdm(entries, desc=f"Loading {data['name']}") if verbose else entries
        for entry in pbar:
            filepath_pace = PATH_DATA / entry["filepath_pace"]
            filepaths_earthcare = [PATH_DATA / p for p in entry["filepaths_earthcare"]]

            # download missing data
            if not filepath_pace.exists():
                if not download_missing:
                    raise FileNotFoundError(filepath_pace)
                download_missing_pace_data(filepath_pace)
            for filepath_earthcare in filepaths_earthcare:
                if not filepath_earthcare.exists():
                    if not download_missing:
                        raise FileNotFoundError(filepath_earthcare)
                    if client_esa is None:
                        client_esa = Client.open(_URL_ESA_CATALOG)
                    download_missing_earthcare_data(filepath_earthcare, client_esa)

            # get masks, from the cache if possible
            paths_mask = [
                get_mask_path(filepath_pace, fp_ec) for fp_ec in filepaths_earthcare
            ]
            if use_cached_masks and all(p.exists() for p in paths_mask):
                matchup = Matchup(
                    filepath_pace=filepath_pace,
                    shortname_pace=shortname_pace,
                    matches_earthcare=[
                        MatchEarthcare(
                            filepath_earthcare=fp_ec,
                            mask=np.load(p_mask, allow_pickle=False),
                        )
                        for fp_ec, p_mask in zip(filepaths_earthcare, paths_mask)
                    ],
                )
            else:
                matchup = compute_matchup(
                    filepath_pace=filepath_pace,
                    shortname_pace=shortname_pace,
                    filepaths_earthcare=filepaths_earthcare,
                )
                if save_masks:
                    matchup.save()
            matchups.append(matchup)

        return cls(
            name=data["name"],
            description=data["description"],
            matchups=matchups,
            created_at=datetime.fromisoformat(data["created_at"]),
            version=version,
        )


def load_dataset(name: str, **kwargs: Any) -> Dataset:
    """Load a dataset by name from the repository's ``datasets`` folder.

    :param name: Dataset name, i.e., the stem of ``{repo_root}/datasets/{name}.yaml``.
    :param kwargs: Keyword arguments passed to ``Dataset.from_yaml``.
    :returns: The loaded dataset.
    """
    return Dataset.from_yaml(PATH_DATASETS / f"{name}.yaml", **kwargs)
