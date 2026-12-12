"""M2: Docker MCCS pdbget Structure Download & Chain/Component Splitting."""

from .mccs_downloader import download_and_split_target, run_m2_for_target

__all__ = ["download_and_split_target", "run_m2_for_target"]
