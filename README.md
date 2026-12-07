# Variable-Mass Robot Coverage

MATLAB experiments on graph coverage when a robot's remaining material changes its travel time and energy use. The main study compares assignment, mass modelling and target-selection choices; pilot scripts provide additional checks and ablations.

## Getting started

MATLAB. Parallel Computing Toolbox is needed for enabled parfor experiments; adjust cfg.parallel in the main script for the available environment.

Run from the repository root:

```sh
cd Code_v2
matlab -batch "main_mih"
```

## Project structure

`Code_v2/main_mih.m` holds experiment configuration. `Code_v2/MIH.m` implements the algorithms and reporting. `pilot_analysis/` retains pilot and validation scripts.

## Configuration

Set experiment sizes, random seeds and `cfg.parallel` in `Code_v2/main_mih.m`. The default study includes multiple Monte Carlo runs. Figures are written to `Paper_v2/figs`.
