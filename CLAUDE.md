# Pipeline Context for Claude Code

This repo is a MATLAB/Python/R data-processing pipeline for
neural recordings from NeuroNexus silicon probes in mice. This file is loaded automatically at the
start of every Claude Code session in this repo.

## Domain terminology
- **LFP** - Local field potential
- **TF** - Time-frequency (from Morlet Wavelet transform)
- **CSD** - Current source density
- **spike** - neural action potentials detected by threshold crossings in highpassed raw data
- **MUA** - multi-unit activity (another term for spikes)
- **stim_lfp_stimchunks** — peri-stimulus lfp data from each channel. Usually 1kHz sampling rate
- **stim_spike_stimchunks** — peri-stimulus MUA data from each channel. Usually 30kHz sampling rate
  to an event
- **ITPC** - Inter-trial phase clustering. Measure of frequency band phase alignment between trials at each time point 
- **Spike times** — timestamps of detected neural spiking events
- **ProbeInfo** — MATLAB struct of relevent experiment information used in downstream analyses


## Repository structure & pipeline order

1. `PreProcessing_StimData/` — raw data → trial-aligned/epoched data and general experiment info, plus plots for visualization
2. The pipeline then forks into three independent analysis branches, each
   answering a different follow-up question — any of them may be run
   on the preprocessed output, and none depends on the others:
   - `Functional_Connectivity/` — connectivity measures such as ITPC per animal/session. 
   - `Summarize_MultiAnimal/` — cross-animal/condition aggregation and summary. This data is output as csv to plot with R
   - `StochRes/` — stochastic resonance: does whisker input act as "noise" that changes V1's light response?
     Single- and multi-animal scripts on the LFP and MUA (L vs LW, whisker-only, Normal vs TTX, state effects)
3. `OscillationEvents/` — separate branch from the raw recordings (needs only `ProbeInfo` with
   `Ch_Remove` from step 1): detects spontaneous oscillation events and describes them.
   - `oshkosh_detect_funct.m` detects the events; `OscillationEvents_Features.m` runs it on one animal's
     recordings and saves one row of features per event. Run Features first: `OscillationEvents_PCATest.m`,
     `OscillationEvents_Classification.m` and `OscillationEvents_StimSplit_multianimal.m` load its results
   - `OscillationEvents_StimPrePost.m` runs the detection itself, so it doesn't need Features
   - `ReleventFuncs/` — helper functions (event viewer, 3D PCA viewer, shank travel). This folder and
     `OscillationEvents/` must both be on the MATLAB path; `NNx_editProbeInfo_ChLabel_SponData.m` uses them too
   - `Justfortesting/` — test scripts, git-ignored (local only)
4. `SpikeSorting/` — separate branch from raw data: `NNx_SpikeSorting.ipynb` (Python/SpikeInterface)
   sorts raw recordings into units (Kilosort4, Lupin, etc.), curates them, and writes spike trains,
   Phy output and condition info that the MATLAB scripts in that folder read. Only the notebook and
   `SpikeSorted_Analysis.m` (Phy output → per-unit responses) are tracked in git; the rest of the folder (raw data, sorter output, older scripts) is git-ignored.
   Its Python env and sorter tools are NOT in the repo: they live in `C:\SpikeSorting_mainTools`
   (venv `EPA_sorting`, `wave_clus`, `Kilosort-main`). Run the notebook with the kernel
   `C:\SpikeSorting_mainTools\EPA_sorting\Scripts\python.exe` and don't move that folder.

## Data contracts: header comment convention

MATLAB has no type system, so header comments are the primary way script
compatibility is tracked across the pipeline. Some scripts already follow
this convention; others don't yet — when editing or writing a script,
bring its header up to this standard:

```matlab
% SCRIPT_NAME.m
%
% Description: <what this script does>
%
% Inputs:
%   var_name (type, shape) - description, units if applicable
%     e.g. lfp_epochs (struct array, 1xN trials) - fields:
%       .data (double, channels x samples) - LFP signal, in microvolts
%       .trial_id (int) - trial identifier
%
% Outputs:
%   var_name (type, shape) - description, units if applicable
%
% Dependencies: <scripts/functions this expects to have run first, if any>
%
% References: <papers / other people's code used here, if any - see "Crediting sources">
```

When asked to edit a script, check whether its header matches this
template; if it's missing or incomplete, update it as part of the edit
rather than leaving it stale.

## Crediting sources

Any function or analysis approach that comes from someone else's code or a paper must be
tracked in the code, so it is easy to cite later:

- **In the header**, one entry per source under `References:`, saying what it was used for:

```matlab
% References:
%   Paper: Nolte et al. 2008, Phys Rev Lett 100:234101 - phase-slope index
%   Code: <author/lab, repo or toolbox>, <URL> (<license, if known>) - <what was used, copied or adapted>
```

- **Where it is used**, a short `%Ref:` comment naming the source (e.g. `%Ref: Nolte et al. 2008`), plus
  anything done differently from the original.
- If code implements a published method, list both the code and the paper.
- This covers Claude's suggestions too: when proposing a method that comes from a paper or toolbox, name the
  source and add it to the code. Look the citation up rather than writing it from memory; if it can't
  be confirmed, write `[citation to verify]` and tell the user. Never guess a citation.
- When copying or adapting a script, carry its references along. Keep existing credits when editing.

## Working conventions

- Always load the `matlab-style` skill before writing or editing MATLAB code.
- Preserve existing variable/struct field naming across scripts unless
  explicitly asked to refactor — downstream scripts depend on exact field
  names.
- Flag any inferred data contract (a shape/field assumption not stated in
  a header comment) rather than silently assuming it's correct.
