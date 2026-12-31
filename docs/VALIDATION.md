# Validation

[MATLAB and Python workflow results](https://github.com/LhadjBENZATER/CCSS-Toolbox/actions/workflows/validate.yml) are recorded for each tested commit.

## Shared input

Run check_ccss in the extracted folder. This checks the VDS transformation, all four combinations of solver and mixing, complex coefficients and support masks on one MAT fixture. It then checks a noiseless example and runs a small MATLAB demonstration. The fixture comes from examples/make_fixture.py. In MATLAB, run demo_ccss_toolbox to plot new realizations.

## Python

Run python -m unittest discover -s tests -v. The 14 tests include complex adjoints, VDS covariance, support overrun, silence, input validation and 48 comparisons with a second implementation using a pseudoinverse.

## Experiment

The pilot uses 100 independent trials and 4,800 solver calls. See results/manifest.json for versions and seed. The workflow reruns the experiment and checks all 24 summary rows. The browser test covers both solvers, all six measurement SNRs and five metrics on two screen sizes. This validates implementation behavior on synthetic data. There are no measured hardware results.
