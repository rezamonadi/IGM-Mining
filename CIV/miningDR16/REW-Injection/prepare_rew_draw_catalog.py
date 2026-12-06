#!/usr/bin/env python3
"""Prepare current FITS posterior draws for the MATLAB REW analysis."""

from pathlib import Path
import csv
import re

import h5py
import numpy as np
from astropy.io import fits
from scipy.io import savemat


HERE = Path(__file__).resolve().parent
PROCESSED = HERE.parent / "data" / "dr16" / "processed"
FITS_FILE = PROCESSED / "doublet_only_catalog.fits"
CHUNK_PATTERN = "processed_qsos_tst_REW_fine_doublet_only_S_*_E_*.mat"
OUTPUT = HERE / "current_draw_catalog"
P_MIN = 0.85
SNR_MIN = 3.0
N_DRAWS = 256


def matlab_array(dataset):
    """Read MATLAB v7.3 arrays in their original MATLAB axis order."""
    arr = np.asarray(dataset)
    if arr.ndim > 1:
        arr = arr.transpose(tuple(reversed(range(arr.ndim))))
    return arr


def main():
    chunks = sorted(
        PROCESSED.glob(CHUNK_PATTERN),
        key=lambda path: int(re.search(r"_S_(\d+)_E_", path.name).group(1)),
    )
    if len(chunks) != 51:
        raise RuntimeError(f"Expected 51 processed chunks; found {len(chunks)}.")
    if not FITS_FILE.is_file():
        raise FileNotFoundError(FITS_FILE)
    OUTPUT.mkdir(exist_ok=True)

    total = 0
    with fits.open(FITS_FILE, memmap=True) as catalog:
        if len(catalog) != len(chunks) + 1:
            raise RuntimeError("FITS extension count does not match the 51 processed chunks.")
        for i, chunk in enumerate(chunks, start=1):
            match = re.search(r"_S_(\d+)_E_(\d+)\.mat$", chunk.name)
            start, end = map(int, match.groups())
            hdu = catalog[i]
            if hdu.name != f"CHUNK_{start}":
                raise RuntimeError(f"Expected FITS extension CHUNK_{start}; found {hdu.name}.")
            data = hdu.data

            # Recreate the QSO-row index for each searched row from the same
            # processed chunk and verify alignment with the FITS search slots.
            with h5py.File(chunk, "r") as source:
                p = matlab_array(source["p_c4"])
            n_qso, n_search = p.shape
            if n_qso != end - start + 1:
                raise RuntimeError(f"Chunk row count does not match {chunk.name}.")
            searched = np.isfinite(p).reshape(-1)
            qso_idx = np.repeat(np.arange(start, end + 1), n_search)[searched]
            search = np.tile(np.arange(1, n_search + 1), n_qso)[searched]
            if len(qso_idx) != len(data) or not np.array_equal(search, data["search"]):
                raise RuntimeError(f"FITS rows do not align with {chunk.name}.")

            keep = (data["median_snr"] > SNR_MIN) & (data["p_c4"] > P_MIN)
            rows = np.flatnonzero(keep)
            rew = np.asarray(data["posterior_REW_1548_draws"][rows], dtype=np.float64)
            zabs = np.asarray(data["posterior_z_c4L2_draws"][rows], dtype=np.float64)
            if rew.shape != (len(rows), N_DRAWS) or zabs.shape != rew.shape:
                raise RuntimeError(f"Invalid 256-draw arrays in {hdu.name}.")

            records = np.empty(
                (len(rows), 1),
                dtype=[("qso_idx", "O"), ("SNR", "O"), ("p_c4", "O"),
                       ("W_r_1548_draws", "O"), ("z_abs_draws", "O")],
            )
            for j, row in enumerate(rows):
                records["qso_idx"][j, 0] = float(qso_idx[row])
                records["SNR"][j, 0] = float(data["median_snr"][row])
                records["p_c4"][j, 0] = float(data["p_c4"][row])
                records["W_r_1548_draws"][j, 0] = rew[j].reshape(N_DRAWS, 1)
                records["z_abs_draws"][j, 0] = zabs[j].reshape(N_DRAWS, 1)

            out = OUTPUT / f"drawedAbsorbers-Smp{N_DRAWS}-S_{start}-E_{end}.mat"
            savemat(out, {"drawedAbsorbers": records}, do_compression=False)
            total += len(rows)
            print(f"{chunk.name}: prepared {len(rows):,} absorbers")

    with (PROCESSED / "table2_civ_counts.csv").open(newline="") as stream:
        counts = list(csv.DictReader(stream))
    expected_row = next(row for row in counts if row["SNR threshold"] == "SNR>3")
    expected = int(expected_row["p_CIV_gt_0.85"])
    if total != expected:
        raise RuntimeError(
            f"Prepared {total:,} rows; Table 2 expects {expected:,} at S/N>3 and p_CIV>0.85."
        )
    print(f"Prepared {total:,} rows in {OUTPUT}")


if __name__ == "__main__":
    main()
