# BTTB_Forward

This MATLAB project computes magnetic anomalies from a three-dimensional grid of rectangular prisms. Magnetization is uniform within each prism and can vary in intensity and direction across the grid.

The project implements two forward modeling methods. The **fast method** exploits the block Toeplitz with Toeplitz blocks (BTTB) structure of the geometric kernel matrices. The **direct summation method** adds the magnetic responses of individual prisms.

## Forward modeling methods

### Fast BTTB method

[`BTTB_forward.m`](BTTB_forward.m) is the main script for fast forward modeling. For a fixed depth layer on aligned, regularly spaced source and observation grids, each geometric kernel depends only on the horizontal offset between a prism and an observation point. This translation invariance gives each kernel matrix its BTTB structure.

1. [`Kernel_Mag.m`](Kernel_Mag.m) evaluates six geometric kernel components for a single rectangular prism at an observation point.
2. The main script extends each kernel by symmetry and weights the magnetization intensity of each cell using its local inclination and declination.
3. The script uses two-dimensional fast Fourier transforms (FFTs) to compute the convolutions. It accumulates the products over depth in the frequency domain, applies inverse FFTs, and sums the six contributions on the observation grid.

Applying the directional weights to the source model preserves the translation invariance of the geometric kernels even when the magnetization direction varies spatially.

### Direct summation method

[`Sum_forward.m`](Sum_forward.m) is the main script for conventional forward modeling. It evaluates the response of each selected prism at all observation points, scales the response by the prism's magnetization intensity, and sums the contributions.

- [`prism_m.m`](prism_m.m) computes the response of one prism per unit magnetization by combining the contributions from its eight corners with alternating signs.
- [`myfun2.m`](myfun2.m) evaluates the analytical expression at one corner using the observation coordinates, corner coordinates, and magnetic direction angles. It is called by `prism_m.m`.

## Running the model

Set the MATLAB current folder to the project directory. Both main scripts load `M1.mat`, which must contain a **256 × 256 × 64** array named `M1`. The three dimensions correspond to the x, y, and depth indices. The repository contains the source code only.

The default model uses a horizontal grid of 256 × 256 observation points at `z = -0.1`, with depth positive downward. Inclination varies from −10° to 10° along the x index, and declination varies over the same range along the y index.

| MATLAB command | Method | Output file | Output variable |
| --- | --- | --- | --- |
| `BTTB_forward` | Fast BTTB convolution | `BtMag1.mat` | `BtMag1` |
| `Sum_forward` | Direct summation | `True1.mat` | `True1` |

Both scripts produce a 256 × 256 magnetic anomaly map. Running either script overwrites its output file.

> **Before comparing the methods**, check the source cells included in each calculation. As supplied, `Sum_forward.m` uses `for an = 1:1`, so it processes only the first x slice of the model. `BTTB_forward.m` processes the full volume. For a full-volume comparison, change the loop to `for an = 1:a` and use the same input model and grid for both methods. Full direct summation can be computationally expensive.

## Visualization and model generation

| Script | Purpose | Required input |
| --- | --- | --- |
| [`ID_Plot.m`](ID_Plot.m) | Plots the inclination and declination distributions in degrees and exports `I_plot.png` and `D_plot.png`. | Angle ranges defined in the script |
| [`Result_Plot.m`](Result_Plot.m) | Plots the BTTB magnetic anomalies and the pointwise absolute differences between the two methods for four models, in nanoteslas (nT). | `BtMag1.mat` through `BtMag4.mat` and `True1.mat` through `True4.mat` |
| [`Medium_Model.m`](Medium_Model.m) | Generates and visualizes a random three-dimensional magnetization model. The default output is `M4.mat` with variable `M4`. | Model parameters defined in the script |

For Model 1, the absolute difference at each observation point is `abs(BtMag1 - True1)`. The same calculation applies to Models 2–4. Both main scripts are configured for Model 1, so prepare the remaining three pairs of results separately before running `Result_Plot.m`.
