# Methods and data dictionary

## Trial design

Each independent trial draws a real Gaussian dictionary A of size 64 × 128 and normalizes every column to unit Euclidean norm. Six distinct bins are sampled uniformly without replacement. Each occupied bin has unit magnitude with a uniform random phase. Across four receivers the spectrum is x multiplied by gains g. Measurements follow Y = (Ax)g + σW. Entries of W are independent circular complex Gaussian variables with expected squared magnitude one. There is no hardware model.

We compare g = [1,1,1,1] with g = [1,−1,1,−1]. For each desired measurement SNR in decibels, σ² equals the mean squared magnitude of the clean measurements times 10^(−SNR/10). The SNR target uses expected noise power. Realized SNR fluctuates. Within one trial the dictionary, true bins, base signal and standardized noise are shared across all six SNRs and both cases. A trial is the independent sampling unit. The 4,800 solver calls represent 100 independent draws.

The pilot tests sensitivity to phase under controlled extremes. It does not model arbitrary fading, different receiver dictionaries, clock offsets, unknown sparsity, correlated front-end noise or RF calibration. To generalize the finding, sweep continuous phase offsets and repeat with held-out experimental recordings.

## VDS

Mix Y on the right by B = (11ᵀ − I)/(L − 1). For equal independent input noise, the output covariance per measurement row is σ²BᵀB. Output variance is σ²/(L − 1), and correlation between distinct output receivers is (L − 2)/(L − 1). At L = 4, this correlation is 2/3. These virtual outputs reuse the same data. They do not constitute additional independent sensors.

Aligned receiver gains are an eigenvector of B with eigenvalue one. Zero-sum gains give eigenvalue −1/(L − 1). Thus the two per-receiver SNR ratios in this example are 3 and 1/3. The scores evaluate support shared across receivers. Directly comparing mixed coefficients to unmixed ground truth would be inappropriate.

## Solvers and scoring

- MRMP follows the upstream fct_MRMP implementation. Compute absolute correlations with the conjugate-transposed dictionary, normalize per receiver by the column peak plus double precision epsilon, and pool the largest max(1, round(bk K)) entries in column-major order. Admit rows above threshold a. Fit the union by minimum-norm least squares, keep at most K coefficients per column, and update the residual. Stop at K iterations, residual norm below 10⁻¹⁰, or at least K nonzero rows in the union. The Python port terminates an empty, unchanging update early. Numerical ties and numerical rank choices can differ across solvers.
- At K = 6 and bk = 0.65 the pool has four entries, matching the receiver count. Ordinary nonzero per-channel maxima are near one, so the 0.70 threshold generally admits every pooled entry. This setting cannot establish the value of tuning the admission threshold.
- SOMP selects the unused row with greatest cross-receiver correlation energy and refits by least squares after each selection. For one receiver it reduces to OMP. No VDS is applied inside either solver.
- For reporting only, rank rows by the sum of squared coefficient magnitudes over receivers. Choose K bins, breaking ties by the smaller index. This can fill a short support with zero-score bins. Inspect raw support before reporting. A silent frame requires a calibrated detector.
- Bin Pd = TP/K. Bin Pf = FP/(N−K). F1 = 2TP/(2TP+FP+FN). Exact recovery equals one if the masks match. Under top-K scoring, Pd = precision = F1 and Pf = K(1−Pd)/(N−K). These are linked metrics. They do not establish operation at a prescribed false-alarm rate.
- The paired change is the mean of within-trial differences, VDS minus original. SE uses the sample standard deviation of these differences divided by the square root of the trial count. It is a Monte Carlo standard error. An observed zero SE for a saturated binary metric does not establish certainty.

## Files and reproducibility

| Field | Meaning |
|---|---|
| trial | Zero-based draw ID. Pair methods and transformations by trial, scenario and SNR. |
| case | aligned or balanced, encoding the gains above |
| snr_db | Target measurement SNR before VDS |
| solver, vds | MRMP or SOMP, 0 for original and 1 for averaged inputs |
| union_size | Raw count of rows containing any nonzero coefficient |
| iterations | Number of completed solver updates |
| tp, fp, fn | Counts on the K-bin report |
| pd, pf, f1, exact | Metrics defined above |
| *_raw, *_vds, *_delta, *_se | Means without and with VDS, paired mean change, and SE of that change |

Python uses zero-based indices and MATLAB uses one-based indices. The shared fixture stores logical masks to avoid translating indices. Rebuild with python -m examples.make_fixture using SciPy. The committed figure can be regenerated using python -m examples.figure with Matplotlib. Numerical last digits may depend on the machine and BLAS implementation. For exact environment details see results/manifest.json and docs/VALIDATION.md.
