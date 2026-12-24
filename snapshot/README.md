# Restoring the 24 December 2026 snapshot

The snapshot inventory covers **70,669 original project files** and **67,913,587,098 bytes**. Git holds 6,666 original files. The [private release](https://github.com/iqgnehscici/Voyager_review/releases/tag/k3-paused-20261224) holds the other 64,003 in 183 assets. The expanded manuscripts in `papers/`, the root landing page and the restore utilities are additional conveniences.

This is the state at the pause. The 2,000-particle cohorts are complete. The 4,700-particle series has all 16 preparations and 192 completed launches out of 384. Running the production scripts on this snapshot would change it. Use a separate working copy for new calculations.

## What to download

| Need | Files |
| --- | --- |
| Read the manuscripts, check primary decisions or recompute main statistics from the held-out vectors | The Git checkout alone |
| Check every file in the two held-out receipts | Both `predictions-HS55-` and `predictions-HS58-` sets |
| Revisit new MD coordinates and preparations | `fresh-55-`, `fresh-58-`, `fresh-age-` and `fresh-confined-` |
| Earlier trajectories and external data extracts | `converted-` |
| GlassBench predictions and individual observations | `predictions-GB` and `glassbench-details-` |
| Original Zenodo source ZIPs | `GlassBench.zip.part` and `DATA_PACKAGE.zip.part` |
| Derived features, pair arrays and development checks | `features-`, `pair-cache-`, `trial-records-` and `draft-previews-` |

The [file inventory](files.tsv) lists each path, byte count, SHA-256 and storage location. A location of `git` means the file is included in the checkout. The [asset inventory](assets.tsv) lists the release downloads and their SHA-256 checksums. Each compressed tar contains complete files. The two original Zenodo ZIPs are split byte streams. The restore program joins each ZIP in sequence and verifies it.

## Quick verification

Run commands from a fresh checkout. Use Python 3.11 or newer. Checking the Git files needs only the standard library.

~~~sh
python snapshot/restore.py --git-only
python snapshot/restore.py --list
~~~

## Restore selected data

Use an authenticated GitHub CLI with access to the private repository, or download the selected assets through the release page into `release-assets/` and omit `--fetch`. The restore script checks the assets and the individual files. It refuses to overwrite a differing file. It reads the tar members as ordinary data and runs no bundled executable.

~~~sh
python -m pip install zstandard
python snapshot/restore.py --fetch --prefix predictions-HS55- --prefix predictions-HS58-
cd K3-run
python post/verify_lock.py --full
~~~

The prefix method selects entire assets. The example includes the earlier HS55 development predictions too. A prefix selecting one piece of an original ZIP retrieves all pieces of that ZIP.

## Restore everything

Allow space for the checkout, downloaded assets and about 68 GB of uncompressed data. Run from the checkout root.

~~~sh
python -m pip install zstandard
python snapshot/restore.py --fetch
python snapshot/restore.py --verify-only
~~~

To use downloads saved elsewhere, pass `--assets PATH`. An optional `--output PATH` puts the selected data under another directory, preserving paths relative to the checkout. A full verification expects the Git files and restored data together.

## Boundaries

All research materials, including the original ZIPs, neural weights, locally built solver binaries, cached feature arrays, failed trials and completed trajectory files, are included. Installed software packages and toolchains, transient compiler and interpreter caches, and intermediate TeX build logs are excluded. The recorded runtime requirements and build instructions remain under [K3-run](../K3-run/REPRODUCE.md).

The original archive notices continue to apply. See the [hard-sphere data](https://doi.org/10.5281/zenodo.16947949), [GlassBench](https://doi.org/10.5281/zenodo.10118191) and [DeepMind source description](../K3-run/data/bapst-readme.md). Keep the unpublished review materials private unless authorized to distribute them.
