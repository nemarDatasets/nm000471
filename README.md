[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000471-blue)](https://doi.org/10.82901/nemar.nm000471)

# Treder et al. 2021, "The hippocampus as the switchboard between perception and memory": intracranial EEG epochs

Epoched intracranial EEG from 11 patients (22 recordings, 9.03 h of epochs, 200 Hz) during an object/scene
localiser task and an associative recall task, released by the authors on OSF (https://osf.io/kpxw9/, CC0) with the MATLAB
scripts that reproduce the PNAS figures.

## What is converted (DatasetType derivative)
- `sub-XX/ieeg/sub-XX_task-localiser_ieeg.vhdr` and `..._task-recall_ieeg.vhdr`: the released `s<NN>_<task>_EEG_extraHIPP.mat`
  FieldTrip epochs (single precision, 200 Hz), written back-to-back with one `New Segment` marker per trial; `events.tsv` has
  each trial's position in the file, the authors' time axis start (-2 s) and every `trialinfo` field as released.
- Channel names are the released anonymised labels `channel01..N`; no coordinates or anatomical labels are released for them
  (`electrodes.tsv` with n/a coordinates). Per the file names these are the extra-hippocampal channels; the hippocampal data of
  the release are time-frequency power only (`*_recall_TFR_HIPP.mat`, derived, not converted; listed in
  `sourcedata/osf-kpxw9/NOT_COPIED_release_files.tsv` together with the scalp-EEG experiment files of `sharing/EEG/`).
- Signal units are not stated in the release (`units` = n/a; values unchanged). Preprocessing is described in the article.
- `sourcedata/osf-kpxw9/`: the converted MAT files, the authors' scripts and auxiliary files, unchanged.
- Age and sex are not in the release.

## Privacy
Channel names are anonymised by the authors; files hold trial numbers, responses and reaction times only.

## Units when reading with MNE (added 2026-10-19, version 1.0.3)

The release does not state the unit of the FieldTrip epochs (`eeg.trial`; the structure has only `fsample`, `label`, `time`, `trial`, `trialinfo`, no `hdr` or `cfg`), so channels.tsv and the BrainVision headers keep `n/a` (resolution 1) and the values are the release's float32 numbers, unchanged. MNE and MNE-BIDS read a channel with unit `n/a` as volts with scale 1: `raw.get_data()` returns the stored numbers unchanged, labelled V. The numbers are microvolt-sized (robust SD after a 1 Hz high-pass 16-35 per participant, one recording per participant, 19 Oct 2026), so anything that assumes volts (plot scalings, rejection thresholds, µV conversions) sees them 1e6 times too large. µV is likely but not stated (no amplifier, export or script in the release fixes the scale), so no unit is assigned. No data, header or sidecar file changed. Evidence files: fix1019 `out/pubamp/` (Voyager Jobs ieeg-f19-pa-*, 19 Oct 2026).
