# BTTB_Forward

MATLAB tools for computing magnetic anomalies from a three-dimensional grid of
uniformly magnetized rectangular prisms. The software separates six geometric
kernels from source-dependent directional weights. On a regular grid each
kernel matrix has block Toeplitz with Toeplitz blocks (BTTB) structure, so
its action can be evaluated by two-dimensional FFT convolution.

## Quick start

Download and extract the repository or clone it with Git.

```sh
git clone https://github.com/ZuQiang123/BTTB_Forward.git
```

Set the MATLAB current folder to `BTTB_Forward`. No build, additional
toolbox or separate data download is needed for the demo.

```matlab
[fast,direct,maxAbs] = run_demo();
test_synthetic
```

The first command returns two 16 × 12 maps and their maximum absolute
difference in nT. The second checks the bundled model, predicted amplitude
range, remanence, a second rectangular grid and a zero model. Expect four
`PASS` lines from the test and `All synthetic checks passed.` Both commands
run without plotting or writing files.

**[Open the user guide](TUTORIAL.md)** for inputs, options, a plotting
example, full-size model generation, output files and troubleshooting.

## Choosing a workflow

| Task | Entry point | What it does |
| --- | --- | --- |
| Compare both methods on a small volume | [run_demo.m](run_demo.m) | Computes all layers with the same source weights for both methods. Accepts an optional remanence ratio. |
| Generate a deterministic input | [synthetic_model.m](synthetic_model.m) | Returns two offset bodies in a zero background. The default array is also stored as `M` in [synthetic_demo.mat](synthetic_demo.mat). |
| Run regression checks | [test_synthetic.m](test_synthetic.m) | Validates the fixture and checks the two predictions against a numerical tolerance. |
| Model a full 256 × 256 × 64 grid | [BTTB_forward.m](BTTB_forward.m) | Uses [Kernel_Mag.m](Kernel_Mag.m), reflection symmetries and FFTs to produce `BtMag1.mat`. |
| Evaluate the original direct sum | [Sum_forward.m](Sum_forward.m) | Calls [prism_m.m](prism_m.m) and [myfun2.m](myfun2.m) to evaluate the eight prism corners. Writes `True1.mat`. |
| Generate a random medium | [Medium_Model.m](Medium_Model.m) | Constructs and visualizes a correlated magnetization field. |
| Export maps | [ID_Plot.m](ID_Plot.m) and [Result_Plot.m](Result_Plot.m) | Export direction maps and four pairs of anomaly and absolute difference maps. |

**Important for comparisons.** The original main scripts load a full-size
`M1.mat`. The FFT script processes the entire grid. The direct script is
configured for the first x slice only. Use `run_demo` for a matched-volume
comparison. The original scripts clear variables and can overwrite outputs.
Use the isolated working directory in the [tutorial](TUTORIAL.md).

## Software and computing resources

- **Environment.** Tested with MATLAB R2024b on 64-bit Windows. The example
  uses base MATLAB, double precision and CPU computation. A MATLAB license is
  required. A GPU, parallel pool and external libraries are unnecessary.
  Use a graphics-capable session for interactive plots.
- **Small example.** 1,152 prisms, 192 receivers and a 32 × 24 FFT grid.
  The input array uses 9 KiB. The six real kernels for one layer use 36 KiB.
  Allow additional memory for MATLAB and its FFT workspace.
- **Original full grid.** The input uses 32 MiB. Six real double arrays
  of size 512 × 512 × 64 require 768 MiB together. FFT buffers, intermediate
  results, MATLAB itself and graphics add to this figure. Allow several GiB
  of free RAM. These figures are array sizes, not measured peak memory.
- **Scaling.** For N cells per horizontal layer and L layers on matched
  grids, full direct summation scales as O(LN²). FFT convolution scales as
  O(LN log N) for a fixed number of kernels. The small demo streams layers,
  while the original FFT script stores kernels for all layers.

## Data and scope of verification

The included example is a newly generated synthetic test. The generator
and test file can be used independently of any external dataset.
Both methods use the same source-local projection convention. The tests
check numerical consistency for that convention. They do not establish
accuracy against field observations.

The original four research models, their saved results, the regional survey
data and performance benchmark records are outside this distribution.
The examples demonstrate the computational workflow and do not regenerate
the exact published or manuscript figures and timings.

## License

The software and accompanying documentation are distributed under the
[MIT License](LICENSE). Copyright © 2026 ZuQiang123.
