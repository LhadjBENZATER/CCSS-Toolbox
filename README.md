# CCSS-Toolbox

**Cooperative compressive spectrum sensing in MATLAB and Python**  
Hadj Abdelkader Benzater · Version 0.1.0 · MIT

[![MATLAB and Python validation](https://github.com/LhadjBENZATER/CCSS-Toolbox/actions/workflows/validate.yml/badge.svg)](https://github.com/LhadjBENZATER/CCSS-Toolbox/actions/workflows/validate.yml)

[**Explore the phase study**](https://lhadjbenzater.github.io/ccss.html) · [MATLAB File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/185686-ccss-toolbox-cooperative-compressive-spectrum-sensing) · [Software DOI 10.5281/zenodo.25845846](https://doi.org/10.5281/zenodo.25845846)

## Companion data and experiments

[Telecommunications Lab](https://lhadjbenzater.github.io/lab.html) · [Benchmark Explorer](https://lhadjbenzater.github.io/benchmark.html) · [CCSS-Benchmark v0.1.0](https://doi.org/10.5281/zenodo.25846617)

The toolbox phase study uses 100 paired synthetic trials per condition. The separate CCSS-Benchmark dataset has 200 held-out trials per condition and includes shared noise, gain errors and I/Q image leakage. Cite the [software](https://doi.org/10.5281/zenodo.25845846) for the solver and the [dataset](https://doi.org/10.5281/zenodo.25846617) for the benchmark results.

## Run the toolbox

Run a paired comparison of multivector reduced-set matching pursuit (MRMP) and simultaneous orthogonal matching pursuit (SOMP). Switch leave-one-out virtual data synthesis (VDS) on or off. Inspect the support each method returns before scoring it.

**Start without installing anything.** [Run the interactive report online](https://lhadjbenzater.github.io/ccss.html) or open [the offline report](results/CCSS_Phase_Study.html) from the extracted archive. Select a method, metric and measurement SNR. Both versions display precomputed results and can export the summary table.

![Four-receiver MRMP simulation with aligned and reversed receiver phases](docs/phase-study.png)

### What changes when two receiver phases reverse?

In this synthetic example, each receiver contributes a noisy copy of the same sparse spectrum. VDS averages the other three receivers. Aligned signal copies add coherently. With two copies reversed, the average has one third of the original amplitude. The noise variance falls by the same factor of three in both cases. The per-channel SNR therefore shifts by +4.77 dB or −4.77 dB, respectively.

| Four receivers at −5 dB | Method | Mean F1 | Mean F1 with VDS | Paired change ± 1 SE |
|---|---|---:|---:|---:|
| Aligned | MRMP | 0.602 | 0.873 | +0.272 ± 0.019 |
| Aligned | SOMP | 0.790 | 0.910 | +0.120 ± 0.014 |
| Two phases reversed | MRMP | 0.608 | 0.300 | −0.308 ± 0.019 |
| Two phases reversed | SOMP | 0.808 | 0.248 | −0.560 ± 0.022 |

Figures come from the included 100-trial Python pilot. Changes use unrounded means. Inspect [the experiment design](docs/METHODS.md) before drawing conclusions. There are no measured RF signals here. Both solvers know the true sparsity.

## MATLAB

[Download the archive](https://github.com/LhadjBENZATER/CCSS-Toolbox/archive/refs/heads/main.zip), extract it, set the MATLAB current folder to the folder containing this README, and run the following commands. The reference solver uses maxk and lsqminnorm. Target MATLAB R2017b or newer with base MATLAB.

~~~matlab
check_ccss                       % Shared fixture, reference and smoke tests
scores = demo_ccss_toolbox();    % 20 paired trials, plotted
~~~

For a single frame, use the package interface.

~~~matlab
addpath('matlab')
[A,x,W] = ccss.synthetic(7,128,64,6,4);
Y0 = (A*x)*ones(1,4);
Y = Y0 + sqrt(mean(abs(Y0(:)).^2)*10^(5/10))*W;
r = ccss.recover(A,ccss.vds(Y),6,'MRMP');
disp(ccss.metrics(x~=0,r.mask))
~~~

The MATLAB demo draws its own samples with Twister. The included CSV tables come from Python with PCG64. Use check_ccss to compare fixed inputs across languages. See the [validation runs](https://github.com/LhadjBENZATER/CCSS-Toolbox/actions/workflows/validate.yml) for results. The preserved source is [here](matlab/+ccss/+reference/fct_MRMP.m).

## Python

From this folder with Python 3.10 or newer, install NumPy if needed. SciPy enables the optional shared MAT-file test. For development, install with python -m pip install -e ".[fixtures]".

~~~sh
python -m pip install numpy scipy
python -m unittest discover -s tests -v
python -m ccss.pilot --out runs/pilot --seed 20261231 --trials 100
python -m examples.build_report runs/pilot
~~~

These commands leave the supplied results intact and create a new HTML report under runs/pilot. A single simulation frame is also accessible from Python.

~~~python
from ccss import generate, mrmp, somp, vds, metrics, topk
from ccss.pilot import observe
A, x, W = generate(seed=7)
Y = observe(A, x, W, [1, 1, 1, 1], -5)
for solver in (mrmp, somp):
    for data in (Y, vds(Y)):
        fit = solver(A, data, 6)
        print(solver.__name__, fit.support, metrics(x != 0, topk(fit.x, 6)))
        print(fit.trace[-1])
~~~

## Reuse and citation

- [Trial-level CSV](results/trials.csv), [paired means and standard errors](results/summary.csv), [run manifest](results/manifest.json).
- [Methods and data dictionary](docs/METHODS.md), [roadmap](docs/ROADMAP.md), [provenance](THIRD_PARTY.md).
- [MRMP reference project](https://github.com/LhadjBENZATER/Multivector-Redused-set-Matching-Pursuit) and [associated EUSIPCO paper](https://doi.org/10.23919/EUSIPCO63237.2025.11226247).
- For the software, cite Hadj Abdelkader Benzater (2026). *CCSS-Toolbox: Cooperative Compressive Spectrum Sensing in MATLAB and Python* (v0.1.0). Zenodo. [10.5281/zenodo.25845846](https://doi.org/10.5281/zenodo.25845846). See the [MIT license](LICENSE) and the [original solver notice](matlab/+ccss/+reference/LICENSE).
