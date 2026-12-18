# affine-weight-dpc
This repository contains the source code accompanying the research paper:

> **Affine data-driven predictive control with weighted regularization for nonlinear systems**
>
> Hana Talundžić\*, Fritz A. Engeln\*\*, Manuel Klädtke\*, Moritz Schulze Darup\* (2026)

\* Control and Cyberphysical Systems Group, Faculty of Mechanical Engineering, TU Dortmund, Germany

\*\* Delft Center for Systems and Control, Delft University of Technology, Delft, The Netherlands

*Corresponding authors*: Hana Talundžić, Fritz A. Engeln; 
*Emails*: hana.talundzic@tu-dortmund.de, f.a.engeln@tudelft.nl

*This code is based on the implementation by [Engeln et al. (2026)](https://github.com/fengeln/weightDPC).*

*Prerequisites:* [CasADi](https://web.casadi.org/) must be installed before running this code.

## Abstract

A classical approach for nonlinear model predictive control (MPC) is repeated linearization. However, in data‑driven predictive control (DPC), the model is unavailable, preventing explicit linearization. Instead, existing methods use local data to mimic the linearizing effect. To this end, we focus on increasing the regularization weight for data far from the current operating point. Because first-order approximations typically yield affine models, we propose affine weight-DPC and derive a prediction error bound to guide the design of its optimal control problem (OCP). We analyze how regularization affects the bound and the predicted trajectory. Finally, we present a numerical case study that validates the theory.

## Repository Overview

This repository provides the numerical implementation and scripts required to reproduce the results presented in the paper for the nonlinear two-tank system.

<p align="center">
  <img src="figures/TankSystem.png" alt="Two-tank system" width="300">
</p>

## Controller Parameters

The controller parameters and their corresponding notation in
the paper are summarized below.

| MATLAB variable | Paper notation | Description |
|-----------------|----------------|-------------|
| `p` | $N_p$ | Past horizon |
| `f` | $N_f$ | Future horizon |
| `lambdasigma` | $\lambda_\sigma$ | Penalty weight on the slack variable |
| `LambdaWeight` | $\lambda_w$ | Distance-dependent penalty weight on the coefficient vector $a$ |
| `gWeight` | $\lambda_a$ | Penalty weight added for numerical stability |
| `lambdaU` | $\lambda_u$ | Penalty weight on the deviation of $u$ from the corresponding affine weighted least-squares solution |
| `lambdaY` | $\lambda_y$ | Penalty weight on the deviation of $y$ from the corresponding affine weighted least-squares solution |
| `alpha` | $p$ | Distance-weight power |
| `projFlag` | $-$ | Flag for selecting the type of regularization of $a$ |

## Reproducing the Results

1. Run `bin/collectData.m` to generate the required data.
2. Run the following scripts to tune the controller parameters:
- `TuneWeightDeePC.m`
- `TuneAffineWeightDeePC.m`
3. Run `PlotCostVsParameters.m` to load the pre‑saved tuned controller parameter data from `results/` and generate the cost‑vs‑parameter figures shown in the paper.
4. Run `CompareRolloutPredictionErrors.m` to execute both pre‑tuned weight‑DPC and affine‑weight DPC on the tank system and generate the open‑loop prediction‑vs‑true‑output figure shown in the paper.

## Citation

If you use this code in your paper, please cite:

H. Talundžić, F. A. Engeln, M. Klädtke, M. Schulze Darup, *Affine data-driven predictive control with weighted regularization for nonlinear systems*
