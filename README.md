<!-- README.md -->
# Oil-slick drift: two numerical models, checked against exact solutions

Didactic companion to the blog post about **OilWatch SAT-IA** (https://oilwatch-katangoji.vercel.app),
an operational platform built in Angola that uses Copernicus Sentinel-1 and Sentinel-2 data,
accessed through Sentinel Hub on the Copernicus Data Space Ecosystem, to detect oil slicks and
natural seeps and to forecast their drift.

This repository contains a **simplified, self-contained teaching version** of the two drift models.
It is **not** the production code of the platform, which remains private. It has no coastline,
no calibration and nothing related to slick detection.

## The physics

Both models solve the same 2-D advection–diffusion–decay equation for the oil concentration C:

    dC/dt + u dC/dx + v dC/dy = D (d2C/dx2 + d2C/dy2) - k C

- `(u, v)`: surface drift = ocean current + 3 % of the wind
- `D`: horizontal eddy diffusivity of the sea (10 m²/s here)
- `k`: loss rate by evaporation and degradation

| Model | Idea |
|---|---|
| **Lagrangian particles** | Each particle is advected with 4th-order Runge–Kutta (RK4) and diffused by a random walk of standard deviation √(2 D Δt). |
| **Finite differences (FDM)** | The sea is a grid of cells; first-order upwind advection, central-difference diffusion, explicit time step. |

## Run it

    pip install -r requirements.txt
    python drift_models_demo.py      # about 25 s on a laptop
    python make_figure.py            # writes figure_numerical_diffusion.png

## What it shows (24 h, σ₀ = 500 m, D = 10 m²/s, FDM cells of 200 m)

| Case | Quantity | Exact | Particles | FDM |
|---|---|---|---|---|
| A. Pure diffusion | spread σ | 1406.4 m | 1408.7 m | 1406.4 m |
| B. Wind-driven drift + weathering | centroid East | 25.056 km | 25.039 km | 25.056 km |
| | remaining mass | 0.5010 | 0.5010 | 0.5010 |
| | spread σₓ | 1406.4 m | 1408.7 m | 2167.5 m |
| C. Drift 0.30 / 0.10 m/s | centroid East | 25.920 km | 25.903 km | 25.920 km |
| | spread σₓ | 1406.4 m | 1408.7 m | 2197.5 m |

Three lessons, all reproduced by the script:

1. **Numerical diffusion is predictable.** Upwind adds D_num = ½ |u| Δx (1 − Courant) per axis.
   Adding it to D predicts the FDM spread to 0.1 m for 400, 200 and 100 m cells.
2. **Where you put the decay term matters.** Writing `− kC` inside the explicit step moves the
   centroid too fast by 1/(1 − kΔt): 78.324 km instead of 77.760 km after 72 h at 0.3 m/s.
   Applying the exact factor exp(−kΔt) after the transport removes the bias.
3. **In 2-D, stability is a sum.** The explicit scheme needs
   (Courantₓ + Courant_y) + 2 (Fourierₓ + Fourier_y) ≤ 1. Limiting each number separately
   allowed 1.2 with 100 m cells, and the total mass grew to 10³⁵. Always check mass conservation.

![Numerical diffusion](figure_numerical_diffusion.png)

*Figure 1 — Case C after 24 h. Blue dots: particles. Dashed circle: exact 2σ extent.
Red and orange ellipses: FDM 2σ extent with 400 m and 100 m cells.*

## Authors and acknowledgements

Prof. Dr. Floirán Fernández Gutiérrez, Instituto Superior Politécnico Katangoji (ISPK), Luanda, Angola
(ORCID 0009-0005-8028-2902), in co-creation with Claude, by Anthropic.
OilWatch SAT-IA is registered with SENADIAC (Angola) under no. 4.424.

Thanks to the Copernicus programme, the European Space Agency and the Sentinel Hub / Copernicus Data
Space Ecosystem team for open data and for the extended quota that supports this work.

## Licence

MIT — see [LICENSE](LICENSE).
