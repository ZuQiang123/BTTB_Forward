# User guide and test cases

Start MATLAB in the repository root. For a command-line check, run
`matlab -batch "test_synthetic"` from that directory. A failed assertion
causes the batch command to exit with an error.

## 1. Compare two methods on the same grid

```matlab
S = load('synthetic_demo.mat','M');
assert(isequal(S.M,synthetic_model()))
[fast,direct,maxAbs] = run_demo(S.M);
```

The fixture contains one real double array named `M`, with dimensions
16 × 12 × 6 and values in A/m. Two offset rectangular bodies have
magnitudes of 1.5 and 2.5 A/m in a zero background. The shallow body
intersects the first x slice and the deeper body is displaced along both
horizontal axes. The deterministic generator needs no input files or seed.

The first, second and third indices represent x, y and depth. The cells
are 1 km cubes. Positive z points down, the top face is at z = 0 km and
receivers are at z = −0.1 km above the cell centers. Inclination varies
linearly from −10° to +10° along x and declination follows the same range
along y. Both calculations assign the local projection direction to each
source cell. A receiver-dependent projection would define a different
calculation when the directions vary.

| Input or output | Meaning |
| --- | --- |
| `M` | Finite, nonnegative, real 3D double array of induced magnetization magnitudes. Each horizontal dimension must have at least two cells. |
| `Q` | Optional nonnegative scalar double. Remanent magnitude divided by induced magnitude, default 0. Remanence has inclination 45° and declination 0°. |
| `fast` | FFT prediction in nT, size nx × ny. Only one layer of geometric kernels is stored at a time. |
| `direct` | Analytical sum in nT for the same volume. Zero-magnitude cells are skipped. |
| `maxAbs` | Largest pointwise absolute difference in nT. |

The default prediction spans approximately −390.781858 to 334.930846 nT.
The two methods must agree within `1e-8 + 1e-10 * max(abs(direct(:)))` nT.
This is a numerical regression tolerance for the examples. It does not
estimate physical measurement uncertainty.

## 2. Add remanence and plot the predictions

```matlab
M = synthetic_model();
[fast,direct,maxAbs] = run_demo(M,0.5);
figure
tiledlayout(1,3)
maps = {fast,direct,abs(fast-direct)};
labels = {'FFT (nT)','Direct (nT)','Absolute difference (nT)'};
for k = 1:3
    nexttile
    imagesc(maps{k}.')
    axis image
    axis xy
    colorbar
    xlabel('x index')
    ylabel('y index')
    title(labels{k})
    if k <= 2
        clim([min(direct(:)) max(direct(:))])
    end
end
```

The transpose puts the first array index along the horizontal axis.
To change the dimensions, try `run_demo(synthetic_model([11 9 5]),0.3)`.
The generator takes three integer dimensions of at least four cells each.
The demo limits the product of receiver and source counts to 50 million
to avoid accidentally launching an expensive direct sum.

## 3. Use the original full-size FFT script

Use a new MATLAB session. The original scripts clear workspace variables
and write files in the current folder. The commands below create a new
temporary directory for these outputs and keep the checkout on the path.

```matlab
addpath(pwd)
workDir = tempname;
mkdir(workDir)
cd(workDir)
disp(pwd)
M1 = synthetic_model([256 256 64]);
save('M1.mat','M1')
BTTB_forward
S = load('BtMag1.mat','BtMag1');
assert(isequal(size(S.BtMag1),[256 256]))
assert(all(isfinite(S.BtMag1(:))))
```

The expected output is a 256 × 256 anomaly map in nT and a figure.
The larger grid uses the same fractional body locations as the small
example. The physical extent increases because the cell dimensions stay
fixed. To use another model, provide a 256 × 256 × 64 double array named
`M1` in `M1.mat`. Return to the checkout by selecting it as the current
folder in MATLAB.

**Scope of direct summation.** The original `Sum_forward.m` uses
`for an = 1:1`, so `True1.mat` covers only the first x slice.
For a full-volume comparison use `run_demo` on a small grid. To run
the full sum at 256 × 256 × 64, a working copy of that loop would
need `for an = 1:a`. That calculation involves 274,877,906,944
source–receiver pairs and can take many hours. Keep results from the
two scopes in different folders.

## 4. Interpret outputs from the plotting scripts

- `ID_Plot` exports inclination and declination in degrees to
  `I_plot.png` and `D_plot.png`.
- `Medium_Model` generates a random medium with the current random
  stream. It saves `M4.mat` and `myplot4.png`. The 3D rendering can
  create many graphics objects. For an explicitly seeded run use
  `rng(1,'twister')` before invoking the script.
- `Result_Plot` expects four pairs of 256 × 256 maps. For j = 1 to 4,
  supply `BtMagj.mat` and `Truej.mat` with matching variable names,
  replacing j by its number. Each pair must use the same volume and
  directions. The script exports `M1_plot.png` through `M4_plot.png`
  and `Mis1_plot.png` through `Mis4_plot.png`. The difference color
  scales saturate at 3 × 10⁻¹⁰ nT. Use the arrays for exact maxima.

## Troubleshooting

If MATLAB cannot find a function, use `which run_demo -all` and check
that all files come from the same checkout. If `M1.mat` is missing,
use Section 3 or return to the self-contained demo. If memory is
limited, use the small example without plotting. The larger scripts
allocate different arrays from the demo and are unsuitable for timing
comparisons across different grids.
