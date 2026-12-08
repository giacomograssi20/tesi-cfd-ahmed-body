# Automated OpenFOAM CFD Pipeline for Bluff-Body Aerodynamics

Python automation pipeline for end-to-end steady RANS CFD simulations of bluff bodies in OpenFOAM (B.Sc. Thesis in Aerospace Engineering, **Alma Mater Studiorum - Università di Bologna**).

Starting from an external `.stl` geometry (`constant/triSurface/`) and `config.yaml`, the workflow dynamically renders OpenFOAM dictionaries via **Jinja2** templates (`templates/`), executes meshing with automated quality checks and retry loops, runs `simpleFoam`, and performs post-processing ($y^+$ and 3-level GCI analysis).

## Repository Structure

- `run_pipeline.py`: Single-case execution engine (domain sizing, Jinja2 rendering, `surfaceFeatureExtract`, `blockMesh`, `snappyHexMesh`, `checkMesh` retry loop, `simpleFoam`, post-processing).
- `run_grid_study.py`: Orchestrator for 3-level Grid Independence Studies (`Coarse`, `Medium`, `Fine`) using `cell_scale` and the **GCI method** (Celik et al., 2008).
- `auto_postprocess.py`: Extraction of force coefficients and $y^+$ metrics.
- `config.yaml`: Configuration file set up for the 3D Ahmed Body ($\alpha = 25^\circ$) benchmark.

## Validation Benchmark: 3D Ahmed Body (25 deg Rear Slant)

Standard Ahmed body ($H = 0.288\text{ m}$, $L = 1.044\text{ m}$, $W = 0.389\text{ m}$) with 4 cylindrical stilts, $U_\infty = 40\text{ m/s}$ ($Re_H \approx 7.68 \times 10^5$), steady incompressible RANS ($k\text{-}\omega$ SST), wall functions ($y^+_{\text{mean}} \approx 96.9$).

| Parameter | Initial Setup | Optimized Setup |
| :--- | :---: | :---: |
| Prism layers | 3 | 8 |
| Velocity convective scheme | 1st order (`upwind`) | 2nd order bounded (`linearUpwind`) |
| Volumetric wake refinement | None | `wakeBox` ($1.6\text{ m}$ downstream) |
| **Computed $C_d$** | **0.475** | **0.394** ($C_{d,p}=0.364$, $C_{d,v}=0.030$) |

## Quick Start

1. Install dependencies: `pip install -r requirements.txt`
2. Run a single simulation: `python3 run_pipeline.py`
3. Run a 3-level GCI grid study: `python3 run_grid_study.py`

## Video Walkthrough
* [Watch the automated CFD pipeline demo](docs/pipeline_demo.mp4)
