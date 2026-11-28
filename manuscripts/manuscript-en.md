% Recovering Composite-Index Weights from Remote-Sensing-Array Experiments: Estimand-Scale Controls, Explanation-Target Discordance and Spatial-Protocol Stress

**Authors:** Shanrui Wu, Zijian Cheng, Jianrong Rao, Zizheng Zhou, Yi
Wang, Yue Shi and Daqing Wang\*\
**Affiliations:** National Defense Engineering College, Army Engineering
University of PLA, No. 88 Houbiaoying Road, Qinhuai District, Nanjing
210007, China\
**Corresponding author:** Daqing Wang (email: wangdaqing3@163.com)\
**Article type:** Original Research Article (proposed; adapt to the
target journal)

## Abstract

**Objective.** Estimated weights, predictive performance and post-hoc
explanations of remote-sensing composite indices need not refer to the
same parameter object. This study separates same-scale finite-sample
recovery, diagnostic discordance and spatial-protocol stress in a
controlled benchmark without equating finite-sample errors with
statistical identifiability.

**Methods.** An empirical array of 771 tiles and 13 channels was
combined with five controlled response mechanisms. Six frozen model
classes were compared under random-pixel, tile-group, tile-disjoint
spatial-block and NLI-selected multivariate-shift protocols. Five
independent split/response replicates added 600 fits; 450 additional
fits evaluated 1-, 2- and 4-tile buffers. Relative baselines, paired
contrasts, explanation-only repeats, multistart optimization and
train–test distance diagnostics were prespecified.

**Results.** For the primary linear, monotonic-link and
nonlinear-additive analyses in Table 1, median direct RMSE across five
independent data–response replicates ranged from 0.000685 to 0.004338;
median RMSE normalized by the uniform-weight baseline was 0.019–0.123.
Random-forest median test $R^{2}$ was 0.952 for interactions and
0.956 for the hybrid mechanism, while permutation-diagnostic cosine was
only 0.408 and 0.526. Explanation-only cosine SD was smaller than
across-fit SD in 55 of 60 matched groups. For the original three-
mechanism core records, 132 threshold-screened records represented 90
unique fits. Buffer 4 increased minimum train–test separation to five
tiles but retained only 1.44%–6.62% of original training tiles; linear
random-forest median $R^{2}$ declined from 0.920 at buffer 0 to 0.775.
Thus wider separation also changed spatial support. Multistart
optimization did not remove degradation for three-level responses, but
did not establish an identifiability boundary.

**Conclusions.** Recovery depends on the estimand, disclosed structure,
sample information and split protocol. Post-hoc diagnostics quantify
parameter error only when they share the claimed scale and target.
Prediction, direct recovery and main-effect or permutation attribution
should be reported separately.

**Keywords:** remote-sensing composite index; finite-sample recovery;
explanation target; known-truth benchmark; spatial-block validation;
covariate shift; diagnostic discordance

## 1. Introduction

Composite indices transform multiple environmental channels into
comparable scores and are widely used in land-cover assessment,
environmental zoning and remote-sensing geoscience. Weighted summation
and the analytic hierarchy process are common [1,2], but prior
weighting, sensitivity analysis and result interpretation address
different questions. Statistical importance may denote predictive
contribution, perturbation response, conditional main effects or actual
generating coefficients [3,4,20,21,23]. These quantities need not
agree under correlated inputs, interactions or non-compensatory
mechanisms. High test $R^{2}$, therefore, does not by itself
demonstrate recovery of generating weights.

Known-truth benchmarks make it possible to separate these questions.
Synthetic responses and sanity checks have been used to examine
explanation targets [5–8,22], and Mamalakis et al. directly
established a known-truth attribution dataset and evaluation workflow
for geoscientific regression [8]. Correlated inputs alter gradients,
connection strengths, tree splits and permutation explanations [9,10],
while geoscientific studies of correlated features and superpixels show
that attribution varies with evaluation conditions [11]. Spatial
holdout, covariate shift and stress tests further expose protocol
dependence [12–15]. The contribution here is not the first known-truth
XAI benchmark, but a traceable matrix combining direct structural
recovery, estimand concordance, spatial protocols and explanation-algorithm
variability.

We address three research questions. RQ1: under explicit mechanisms,
fixed configurations and finite samples, can same-scale estimators
recover generating parameters with small error relative to a uniform
weight vector? RQ2: to what extent are differences between post-hoc
diagnostics and generating coefficients governed by explanation target,
vector processing, explanation-only variability and threshold choice?
RQ3: how do random-pixel, tile-group, tile-disjoint spatial-block,
buffered spatial-block and NLI-selected joint-distribution protocols
alter prediction, recovery and diagnostic conclusions?

The corresponding propositions are deliberately falsifiable. P1 predicts
that a same-scale estimator will have direct RMSE below that of the
uniform vector, $NRMSE_{u}<1$, while not requiring one frozen estimator
to dominate every alternative. P2 predicts that, after a model is fixed,
explanation-only variability will usually be smaller than variability
across independent fits; exceptions remain possible. P3 predicts that
increasing spatial separation will change recovery and prediction while
also reducing usable training support, so a buffer cannot be interpreted
as a monotonic improvement control. These propositions are evaluated by
relative errors and paired contrasts, matched explanation repeats, and
buffer/distance diagnostics rather than by an identifiability theorem.

These questions are not framed as global or local
statistical-identifiability theorems. Identifiability concerns whether
distinct parameters can generate the same observational distribution,
whereas our primary measurements are recovery errors under finite data,
specified algorithms and optimization procedures. We therefore
distinguish “finite-sample recovery error” from “diagnostic
discordance,” describe the spatial protocol as “tile-disjoint index
separation,” and the selection protocol as “NLI-selected multivariate
distribution shift.” All cross-model statements are restricted to frozen
configurations and tested mechanisms; they do not concern the best
attainable performance of an algorithm family or universal complexity
advantages.

## 2. Materials and methods

### 2.1. Empirical domain and verifiable metadata

The benchmark uses the archived common_domain.npz array: 771
non-overlapping tiles, each $13 \times 128 \times 128$, containing
12,632,064 valid pixels. Array shape, masks, grid row/column indices and
a SHA-256 digest were used to verify file identity and split
construction. The digest is
2D16B1DEC086341B1423307857C8058AD318E462E5F5389A5F4CBD5D2CCDC43F.

The channel order is NLI, NBD, NCLAY, NSAL, NAI, NSI, NCUR, NDW, NWDI,
NSAR, NLST, NVFI and NLULC. The criterion groups are enrichment
conditions, hydrological cycling, ecological status and human activity.
NAI was previously called NRI in some code; NAI is used throughout, with
the alias disclosed. Channel ranges, quantiles, groups, source products,
temporal support and formulas are listed in Table S11.

The common-domain NPZ stores only tile indices, but its source 13-band
GeoTIFF, TaiXi_13indicators_30m.tif, retains the spatial reference. The
CRS is WGS 84 (EPSG:4326), and the north-up affine transform is

\[
\begin{aligned}
x &= 0.00026949458523585647\,c + 119.30767833518078,\\
y &= -0.00026949458523585647\,r + 24.95978000078932,
\end{aligned}
\]

where $c$ and $r$ are source-raster column and row indices; the rotation
terms are zero. The raster is 6,280 columns by 11,348 rows and has 13
float32 bands. For a tile with indices $(GR,GC)$ and within-tile pixel
indices $(i,j)$, where $i,j=0,\ldots,127$,

\[
r=128\,GR+i,\qquad c=128\,GC+j.
\]

Substitution into the affine transform gives the longitude and latitude
of every pixel. Table S19 reports all 771 tile edge bounds and centers;
the common-domain union spans 120.170061–120.997948°E and
21.958688–24.890789°N. Dynamic Landsat, Sentinel-1 and Dynamic World
inputs were composited over 2022–2023; SRTM, OpenLandMap and
engineering-geological inputs are static ancillary layers.

The common analysis grid has a nominal 30 m cell size, but this does not
mean that every source has 30 m native information. Sentinel-1 and
Dynamic World are 10 m products, OpenLandMap soil layers are 250 m, and
the 1:250,000 geological layer is a vector product. These layers were
resampled or rasterized to the common grid. Coordinate mapping is
therefore available, but the buffer and nearest-distance analyses remain
expressed in tile units because no projected metric or geodesic distance
conversion was performed.

Pearson correlations and VIFs were computed on a fixed audit sample of
200,000 pixels [24,25]. The NAI–NSI correlation was 0.929435, the
correlation-matrix condition number was 90.772255, maximum VIF was
8.537735, and five principal components explained 90.04% of total
variance [26]. VIF depends on scale and the intercept, and the
condition number is scale-dependent; both are dependence diagnostics
rather than stand-alone identifiability criteria.

### 2.2. Two estimand layers and comparison rules

The first layer is **same-scale direct parameter recovery**. Ridge and
Elastic Net were fitted after training-only standardization, and their
coefficients were back-transformed to the original channel scale by
dividing by the training-feature standard deviations. These coefficients
are directly comparable with $w$ only for the linear response
$y = Xw + \varepsilon$; neither ordinary estimator was given a simplex
constraint. Non-negativity and unit-sum constraints were imposed only on
the structured oracle. The oracle provides direct RMSE under all five
mechanisms, including the monotonic link. Raw linear coefficients under
nonlinear, interaction or hybrid responses are not treated as direct
weight estimates.

The second layer is **post-hoc diagnostic discordance**. Raw linear
coefficients, GAM main-effect standard deviations, input connection
strengths, mean absolute MLP gradients, tree impurity decrease,
permutation RMSE increase and oracle branch weights retain their native
definitions. Except in same-scale cases, cosine, rank correlation or
top-k overlap with the generating vector denotes diagnostic agreement,
not parameter recovery on the original scale.

For descriptive comparison, the primary transformation is positive-part
normalization. For a raw diagnostic $a = (a_{1},\ldots,a_{p})$ and
target $w$,

$$
q_{j}(a) = \frac{max(a_{j},0)}{\sum_{k = 1}^{p}\max(a_{k},0)},\quad\quad j = 1,\ldots,p.
$$

We report $cos(q(a),w)$ and Spearman correlation. This transformation
truncates negative entries and discards sign and some scale information.
Spearman correlation uses the ranks of raw $a$ and $w$, but still
ignores magnitudes. Table S5 therefore reports signed cosine, centered
cosine, positive-normalized cosine and negative-entry counts, preventing
truncation-induced changes from being described as recovery failures.

Under interactions, main-effect-only diagnostics omit cross terms and
cannot represent the complete generating mechanism [3,7]. GAM
component scales depend on input scaling and distribution; permutation
importance depends on the perturbation protocol; gradient attribution is
local; impurity importance depends on split selection and the number of
trees. We do not implement purified fANOVA. Functional branch summaries
are descriptive and are not orthogonal causal effects.

### 2.3. Generating mechanisms

All mechanisms share

$$
w = (0.15,0.10,0.06,0.04,0.10,0.10,0.03,0.05,0.13,0.08,0.06,0.06,0.04)^{T},
$$

Here, $X$ is the matrix of the 13 channels and $\varepsilon$ is
zero-mean Gaussian response noise. The vector $w$ is non-negative and
sums to one. The responses are:

1.  Linear: $y = Xw + \varepsilon$.

2.  Monotonic link: $y = expit((Xw - 0.64)/0.05) + \varepsilon$, where
    $expit(z) = 1/(1 + e^{- z})$.

3.  Nonlinear additive:
    $y = \sum_{j}^{}{}w_{j}x_{j}^{p_{j}} + \varepsilon$, with powers
    fixed at $(1,0.5,1.5,2,1,0.5,1.5,2,1,0.5,1.5,2,1)$ in the channel
    order given in Section 2.1.

4.  Interactions:
    $y = Xw + 0.8x_{NAI}x_{NSI} - 0.5x_{NLI}x_{NLST} + 0.4x_{NDW}x_{NWDI} + \varepsilon$.

5.  Hybrid minimum branch:
    $y = 0.5Xw + 0.5min(x_{NLI},x_{NWDI}) + \varepsilon$. This is not
    globally non-compensatory; it contains both a linear branch and a
    non-compensatory minimum branch.

Outside dedicated noise experiments, Gaussian noise was generated as
$\varepsilon\sim\mathcal{N}(0,\sigma_{\varepsilon}^{2})$, with
$\sigma_{\varepsilon} = 0.20SD(f(X)_{train})$ calculated separately
from the noise-free training response of each split/response replicate.
Generating parameters and response seeds were fixed before fitting.
Controlled responses are not field-measured groundwater truth, and no
external AHP or RCI materials are introduced.

### 2.4. Split protocols and effective replication

The random-pixel protocol samples pixels without replacement. The
tile-group protocol randomly assigns 20% of tiles to validation, 20% to
test and the remainder to training. The spatial-block protocol forms
blocks of $4 \times 4$ adjacent tiles and randomly assigns 20% of
blocks to validation, 20% to test and the remainder to training. For the
NLI-selected shift protocol, blocks are ordered by mean NLI; the
highest-NLI 20% form the test set, while validation and training blocks
are randomly partitioned from the remainder. This response-independent
selection alters the joint distribution. It is not simple high-end
extrapolation: train and test NLI may cover the same range, while
probability mass and multivariate support differ.

Each split used at most 12,000 training, 6,000 validation and 12,000
test samples. The external validation partition was evaluated but was
not used to tune the frozen core configurations. MLP early stopping used
an internal 15% split of the training partition; test responses were not
used in fitting, configuration selection or early stopping. Selection
variables were disclosed, and neither generating weights nor test
responses were available to the models.

The original core matrix comprised five mechanisms, four protocols, six
model classes and three algorithm seeds: 360 fits. It contained only 20
mechanism–protocol data–response instances. The three seeds quantify
initialization variability for deterministic data and responses, not
three independent sampling replicates. We therefore added five
independent split/response replicates, using split seeds
20270001–20270005, response seeds 20280001–20280005 and model seed 101.
Each mechanism–protocol combination now has five independent fits,
giving 600 new fits. Primary summaries report medians and
minimum–maximum ranges across those five replicates.

Five additional repeated spatial partitions treat the partition as the
experimental unit. Noise, sample-size, discretization and
joint-distribution stress conditions each have five response or sampling
replicates. Explanation-only variability was measured by holding fitted
models fixed while changing GAM component subsampling and permutation
seeds. These five explanation repeats involve no model refitting and are
separated from initialization variability.

A second spatial sensitivity analysis used buffer widths of 0, 1, 2 and
4 tiles around every validation and test tile. A training tile was
removed when its Chebyshev grid distance from any held-out tile was no
greater than the buffer width. Buffer 0 reused the original five
split/response spatial-block fits; buffers 1, 2 and 4 added 450 fits
(five mechanisms, six models and five repeats). Held-out tile identities
and validation/test samples were unchanged. Noise SD remained the value
calculated from the clean response in the buffer-0 training split, and
the same standard-normal sequence was reused, so held-out responses were
identical across buffers. Only the training pool and a prespecified
training-sample seed changed. The nearest train-to-validation and
train-to-test Chebyshev distances and retained-tile fractions were saved.
These are grid-index diagnostics in units of 128-pixel tiles, not
calibrated geographic distances.

To quantify remaining dependence, PC1 and all 13 channels were
summarized by pair correlations at Chebyshev distances 1–8 tiles. This
descriptive correlogram is not a fitted variogram, a spatial-independence
test or independent-region validation. Buffer widths and stopping rules
were fixed before inspecting the outcomes; reduced spatial coverage at
larger buffers is reported rather than discarded.

### 2.5. Models and oracle information

Configurations were frozen. Ridge used $\alpha = 1.0$; Elastic Net
used $\alpha = 0.001$, l1_ratio = 0.2 and at most 5,000 iterations.
The GAM used cubic splines with five knots per channel, linear
extrapolation and Ridge penalty $\alpha = 1.0$ [19]. The MLP had two
hidden layers with 32 and 16 tanh units and used Adam with
$\alpha = 0.0001$, batch size 256, initial learning rate 0.001, at
most 400 iterations, early stopping, internal validation fraction 0.15,
$n_{iter\_ no\_ change} = 25$ and tolerance $10^{- 5}$. Random
forest used 160 trees, max_features = 0.8 and min_samples_leaf = 2
[17]. Ridge, Elastic Net and MLP used training-fitted standardization;
GAM and random forest used the original channels. Implementations used
scikit-learn [18], SciPy [27] and NumPy [28,29]. “BP” is written
as MLP because backpropagation is the training algorithm, not an
attribution method or separate model family.

The oracle is not a general-purpose estimator. It receives the known
link, powers, interaction pairs or minimum branch and estimates only
explicit simplex weights and a small number of coefficients. All 13
powers are fixed for the nonlinear-additive response; interaction forms
are known; the minimum branch and 0.5/0.5 mixture are fixed. Oracle
parameters were fitted by SLSQP with analytic gradients, at most 500
iterations and $ftol = 10^{- 12}$. Table S7 lists known quantities,
fixed quantities, estimated parameters, objectives and optimizers for
every mechanism.

Each new oracle fit used four random starts and one warm start derived
from positive-normalized Ridge coefficients. Loss, iterations and
convergence were saved for every start, and the solution with minimum
training loss was selected. Multistart optimization and analytic
gradients reduce single-start ambiguity but prove neither global
optimality nor statistical identifiability. Reaching the 500-iteration
limit is retained as an optimization warning rather than silently
treated as ordinary convergence.

### 2.6. Outcomes and stress designs

Prediction is summarized by

$$
R^{2} = 1 - \frac{\sum_{i}^{}(y_{i} - {\widehat{y}}_{i})^{2}}{\sum_{i}^{}(y_{i} - \bar{y})^{2}},\quad\quad RMSE = \sqrt{n^{- 1}\sum_{i}^{}(y_{i} - {\widehat{y}}_{i})^{2}}.
$$

Same-scale parameter estimators are evaluated by

$$
{RMSE}_{direct}(\widehat{w},w) = \sqrt{\frac{1}{p}\sum_{j = 1}^{p}({\widehat{w}}_{j} - w_{j})^{2}}.
$$

Absolute RMSE is interpreted against two naive vectors: the uniform
weight vector $u=(1/p,\ldots,1/p)$ and the zero vector. For the same-scale
estimators only,

$$
NRMSE_{u}=\frac{RMSE_{direct}(\widehat{w},w)}{RMSE_{direct}(u,w)},\qquad
Skill_{u}=1-NRMSE_{u}.
$$

Thus $NRMSE_{u}<1$ is improvement over uniform weights, not proof of
identifiability or superiority to another estimator. Zero-vector NRMSE,
signed cosine and raw-vector Spearman correlation are retained alongside
it. For five independent fitted vectors $\widehat{w}^{(r)}$, the
mean-vector decomposition

$$
\frac{1}{p}\sum_{j=1}^{p}\frac{1}{5}\sum_{r=1}^{5}(\widehat{w}_{j}^{(r)}-w_{j})^{2}
=\frac{1}{p}\sum_{j=1}^{p}(\overline{\widehat{w}}_{j}-w_{j})^{2}
+\frac{1}{p}\sum_{j=1}^{p}\frac{1}{5}\sum_{r=1}^{5}(\widehat{w}_{j}^{(r)}-\overline{\widehat{w}}_{j})^{2}
$$

separates regularization/structural bias from replicate variance. This
finite-replicate decomposition is descriptive; it is not an unbiased
population-variance estimate.

Where clean-function predictions are identifiable, we additionally
report RMSE between $f$ and $\widehat{f}$, avoiding confusion
between response-variance changes and absolute-error changes.

Diagnostic outcomes include positive-normalized, signed and centered
cosine, Spearman rank correlation, top-1 hit and top-3 overlap.
Explanations used up to 3,000 test samples, and permutation importance
was averaged over two permutation repeats. The original “high
prediction–low alignment” screen, $R^{2} \geq 0.80$ and cosine
$< 0.90$, is an operational description, not a universal failure
criterion. We repeat the screen for all nine combinations of $R^{2}$
thresholds 0.80, 0.85 and 0.90 and cosine thresholds 0.80, 0.90 and
0.95, distinguishing record counts from unique fits.

Stress conditions include noise ratios 0.05, 0.20, 1.00 and 2.00;
training sizes 250, 1000, 4000 and 12,000; continuous, three-level and
five-level responses; and empirical versus independently permuted
channels. Independent permutation disrupts dependence, covariate support
and marginal-rank coupling simultaneously. It is therefore a
joint-distribution intervention, not a pure collinearity dose–response
axis. Three-level responses additionally receive single-start,
multistart, warm-start and tolerance checks.

For each same-scale mechanism–protocol–model group, the five
split/response replicates were resampled 10,000 times with replacement
(seed 20300001) to obtain percentile-bootstrap intervals for the median.
For the linear mechanism, Ridge, Elastic Net and oracle RMSEs were also
paired by replicate. I report the median paired difference, its
bootstrap interval and $d_z=mean(\Delta)/SD(\Delta)$. With only five
pairs these intervals are coarse and $d_z$ is descriptive; neither is a
high-power significance test. Explanation-only and across-fit cosine SDs
were compared only for matched GAM, MLP and random-forest groups; rows
without an explanation-only counterpart were excluded. Table S13 maps
every original and added analysis population to its mechanisms,
protocols, models, replicate unit, fit count, diagnostic-record count,
tables and figures.

## 3. Results

### 3.1. Numerical traceability and direct recovery

All 5,166 original implementation checks passed, covering row counts,
predictive $R^{2}$, diagnostic cosine, correlations and derived
summaries. Revision outputs separately preserve fit records, every
optimization start, diagnostic vectors and a run summary; 26 additional
consistency checks recomputed cosine and direct RMSE from 11,700 raw
vectors. These checks establish internal numerical consistency, not the
correctness of every narrative configuration statement. Figure 1 shows
empirical channel dependence and the actual tile-disjoint block
assignment.

![](C:/Users/莫名的wsr/Desktop/论文台西/论文权重可识别性/figures/final/fig1.png)

Figure 1. Empirical channel dependence and tile-disjoint spatial
blocking. Grid indices establish non-overlap, not statistical spatial
independence.

The five independent repeats produced 600 fits and 900 model–diagnostic
records. Across Table 1, median direct RMSE ranged from 0.000685 to
0.004338, with a maximum individual-fit value of 0.005409. For the
linear mechanism, Ridge direct RMSE was 0.001072 under random-pixel
splitting and 0.001563 under spatial blocking; oracle values were
0.001239 and 0.001211. Monotonic-link oracle values were 0.001167 and
0.001804, and nonlinear-additive values were 0.001082 and 0.001140.
Five-replicate ranges show why a very small error from one sample should
not be interpreted as a stability guarantee.

**Table 1. Same-scale direct recovery across five independent
split/response replicates.** Entries are direct-RMSE median [minimum,
maximum]. Ordinary Ridge and Elastic Net enter this table only for the
linear mechanism.

| **Mechanism** | **Protocol** | **Ridge** | **Elastic Net** | **Oracle reference** |
|:---|:---|---:|---:|---:|
| Linear | Random pixel | 0.001072 [0.000532, 0.001666] | 0.003905 [0.003728, 0.004092] | 0.001239 [0.000447, 0.001803] |
| Linear | Tile group | 0.001423 [0.000619, 0.001495] | 0.004338 [0.003860, 0.004929] | 0.000887 [0.000754, 0.001415] |
| Linear | Tile-disjoint blocks | 0.001563 [0.001043, 0.002026] | 0.004241 [0.003763, 0.005409] | 0.001211 [0.001060, 0.002316] |
| Linear | NLI-selected shift | 0.001292 [0.000785, 0.001539] | 0.003886 [0.003455, 0.005166] | 0.001056 [0.000921, 0.001118] |
| Monotonic link | Random pixel | — | — | 0.001167 [0.000635, 0.001875] |
| Monotonic link | Tile group | — | — | 0.001143 [0.000804, 0.003118] |
| Monotonic link | Tile-disjoint blocks | — | — | 0.001804 [0.001154, 0.002347] |
| Monotonic link | NLI-selected shift | — | — | 0.001400 [0.001014, 0.001472] |
| Nonlinear additive | Random pixel | — | — | 0.001082 [0.000758, 0.001525] |
| Nonlinear additive | Tile group | — | — | 0.000685 [0.000507, 0.000965] |
| Nonlinear additive | Tile-disjoint blocks | — | — | 0.001140 [0.001003, 0.001494] |
| Nonlinear additive | NLI-selected shift | — | — | 0.000847 [0.000810, 0.001131] |

![](C:/Users/莫名的wsr/Desktop/论文台西/论文权重可识别性/figures/final/fig2.png)

Figure 2. Same-scale direct parameter recovery and test prediction. Top
panels show RMSE normalized by the uniform-vector RMSE (dashed line = 1);
bottom panels show test $R^{2}$. Points are five independent
split/response replicates, vertical bars are observed ranges, and larger
symbols are medians. Uniform-vector and zero-vector RMSEs were 0.035385
and 0.084671, respectively.

For the 20 same-scale groups represented in Table 1, median
$NRMSE_{u}$ ranged from 0.019 to 0.123, equivalent to uniform-relative
skill of 0.877–0.981; median signed cosine ranged from 0.99938 to
0.99997, and raw-vector Spearman correlation was 0.98756. These relative
measures show improvement over a naive constant allocation without
removing the need to report absolute errors (Table S14).

The bootstrap intervals are intentionally shown as coarse five-point
summaries. For example, random-pixel Ridge median RMSE was 0.001072 with
a percentile interval of [0.000532, 0.001666], and the corresponding
oracle interval was [0.000447, 0.001803]. With five resampled values,
interval endpoints often coincide with observed order statistics; they
are not asymptotic confidence guarantees.

Paired contrasts qualify the apparent estimator ordering. Ridge-minus-
oracle median RMSE differences were −0.000008 under random-pixel
splitting (bootstrap interval [−0.000167, 0.000084]) and −0.000017 under
spatial blocking ([−0.000291, 0.000381]); all four protocol intervals
crossed zero and $d_z$ ranged from −0.435 to 0.512. In contrast, Elastic
Net exceeded oracle RMSE in all five pairs for every protocol, with
paired median differences of 0.002705–0.003123 and $d_z$ of 4.106–7.530.
This is evidence about the present frozen configurations, not a general
model-family ranking (Table S15).

The decomposition further separates error sources. In the linear
mechanism, bias accounted for 86.8%–96.7% of Elastic Net MSE, compared
with 9.2%–48.1% for Ridge and 8.8%–47.6% for the oracle. Thus the larger
Elastic Net RMSE was predominantly systematic shrinkage/sparsity bias,
whereas Ridge and oracle errors more often contained a larger replicate-
variance component (Table S15).

These results support a conditional finite-sample statement: small
recovery errors can be obtained when the estimand matches the generating
parameter, structural constraints are informative and current sample
information is sufficient. They do not support the converse claim that
weights are identifiable under every mechanism, model or sample size.
Protocol differences combine split composition, sample information and
optimization and cannot be attributed solely to spatial distance.

### 3.2. Diagnostic discordance and threshold dependence

The revision preserves five data–response instances for every
mechanism–protocol combination; all 120 model–mechanism–protocol
combinations are listed in Table S2. Prediction metrics are counted once
per fit, whereas prespecified primary diagnostics enter the diagnostic
summary. Remaining diagnostics, rank correlations and top-k outcomes are
retained in Table S3 and raw CSVs. Algorithm seeds are therefore not
miscounted as sampling replicates, and favourable diagnostics are not
selectively reported.

The original screening population comprised the linear, monotonic-link
and nonlinear-additive core records, not all five mechanisms. Under the
original screen of $R^{2} \geq 0.80$ and positive-normalized cosine
$< 0.90$, 132 model–diagnostic records represented 90 unique fits. A
cosine threshold of 0.80 yielded 90 records and 54 unique fits; a
threshold of 0.95 yielded 180 records and 108 unique fits. At
$R^{2} \geq 0.85$ or 0.90 with cosine $< 0.90$, there were 114
records and 81 unique fits. Thus, 132 is a threshold- and
transformation-specific screening count, not the number of independently
failed models or an identifiability boundary.

**Table 2. Discordance-count sensitivity under positive-normalized
cosine for the original linear, monotonic-link and nonlinear-additive
core records.** Entries are records/unique fits.

| $R^{2}$ **threshold** | **Cosine \<0.80** | **Cosine \<0.90** | **Cosine \<0.95** |
|---:|---:|---:|---:|
| 0.80 | 90/54 | 132/90 | 180/108 |
| 0.85 | 72/45 | 114/81 | 162/99 |
| 0.90 | 72/45 | 114/81 | 162/99 |

Signed cosine also yielded 132 records under the original threshold
combination, whereas centered cosine yielded 209 records and 129 unique
fits. These differences arise from centering and positive-part
truncation rather than new model failures. Cosine must therefore be
reported with its transformation and threshold.

With fitted models held fixed, input connection strength and impurity
decrease were deterministic in the current implementation (repeat SD =
0). Median within-group cosine SDs across 20 mechanism–protocol groups
were 0.000376 for MLP gradients, 0.004214 for MLP permutation, 0.003210
for GAM components and 0.003260 for random-forest permutation. The
largest group SD, 0.056756, occurred for random-forest permutation. This
variability arises from subsampling or permutation, not model
reinitialization.

Across the 60 groups with a matched explanation-only counterpart,
explanation-only cosine SD was smaller than across-fit SD in 55 groups;
the median SD ratio was 0.283. The five exceptions were four GAM groups
and one random-forest permutation group, all under NLI-selected joint
shift. Thus P2 is supported as a frequent rather than universal pattern.
Unmatched diagnostics were not counted as additional independent fits
(Table S16).

![](C:/Users/莫名的wsr/Desktop/论文台西/论文权重可识别性/figures/final/fig3.png)

Figure 3. Within-model diagnostic vectors for linear Ridge, interaction
MLP and hybrid-minimum random forest under the original random-pixel
partition. All rows use positive-part normalization and the same 0–1
colour scale. Cell numbers are omitted for legibility at 160-mm width;
complete values are in Table S6. Differences among rows represent
different explanation targets, not independent parameter-recovery
errors.

### 3.3. Interactions and the hybrid minimum branch

Across five random-pixel replicates, random-forest median test $R^{2}$
for interactions was 0.952, but permutation-diagnostic cosine was
0.408; corresponding MLP values were 0.960 and 0.705, while
oracle main-branch cosine was 0.990. For the hybrid mechanism,
random-forest and MLP median $R^{2}$ were 0.956 and 0.959, with
primary-diagnostic cosine 0.526 and 0.745; oracle linear-branch
cosine was 0.998. These are estimand contrasts, not model-family
rankings.

Under interactions, linear coefficients, GAM main effects, MLP gradients
and random-forest permutation vectors estimate different targets.
Main-effect-only vectors omit the three cross terms; permutation mixes
marginal and conditional information; gradients depend on input
location. Work on purified interaction effects shows why “main-effect
importance” and “total importance” require explicit decomposition
targets [16]. Low cosine in Figure 4 should therefore not be labelled
uniformly as weight-recovery failure.

For the original core partitions, branch diagnostics further clarify the
hybrid minimum mechanism. Under spatial blocking, the NLI minimum branch
was active for approximately 99.43% of training and 98.56% of test
pixels; under joint shift, the proportions were 99.57% and 97.56%. This
small change in branch activation cannot alone explain performance
changes. NWDI-active pixels were rare but had relatively high RMSE,
indicating a localized branch-error phenomenon.

For the original core spatial-block partition, a descriptive,
non-orthogonal branch decomposition gave minimum-branch variance of
approximately 0.015160 and correlation with total response of
approximately 0.973937, compared with linear-main-branch variance of
approximately 0.000837. This supports retaining the distinction between
oracle linear-branch weights and importance for the complete response.
These quantities depend on branch correlation and covariate
distribution; they are neither causal effects nor purified fANOVA
components.

![](C:/Users/莫名的wsr/Desktop/论文台西/论文权重可识别性/figures/final/fig4.png)

Figure 4. Prediction and diagnostic discordance for interactions and the
hybrid minimum branch across five split/response replicates. Columns are
test $R^{2}$, primary-diagnostic cosine and diagnostic-to-target RMSE;
rows are mechanisms. GAM, MLP, random forest and the structured oracle
are shown under random-pixel, tile-group, tile-disjoint-block and
NLI-selected protocols. Main-effect, branch, gradient, component-scale
and permutation vectors are different estimands; no accuracy ranking is
implied.

### 3.4. Spatial replication and NLI-selected joint shift

The five spatial partitions are plotted individually in Figure 5; the
partition, not the number of tiles within a partition, is the replicate
unit. Tile-disjoint splitting guarantees non-overlapping tile indices,
but spatial autocorrelation, within-block similarity and cross-block
leakage may remain. It does not establish spatial independence or
universal geographic transferability.

For the original core partitions, NLI selection changed multivariate
composition substantially. Under spatial blocking, train/test NLI means
were 0.562167/0.677198 with standardized mean difference 0.500198. Under
NLI-selected shift, they were 0.516400/0.899623 with standardized mean
difference 1.789533. Both train and test NLI covered approximately
0.32–0.90; probability-mass reweighting and multivariate support changed
rather than simple range exceedance. NAI, NSI and other channels shifted
concurrently; complete ranges, means and out-of-range proportions are
given in Table S9.

In the original three-seed core analysis of the hybrid minimum
mechanism, test-response variance decreased from approximately 0.013008
under spatial blocking to 0.001564 under joint shift, a factor of about
8.3. Oracle RMSE changed from approximately 0.021536 to 0.021188, and
clean-function RMSE from 0.000809 to 0.001112. MLP $R^{2}$ decreased
from 0.960145 to 0.639696, whereas RMSE changed only from 0.022769 to
0.023732. The large $R^{2}$ decrease therefore does not imply a
proportionate increase in absolute prediction error. Relative to spatial
blocking, the median cross-model $\Delta R^{2}$ was approximately
−0.441, while $\Delta RMSE$ ranged from approximately −0.000348 to
0.006334. Both scales show why response variance is necessary context.

The completed buffer analysis adds 450 fits without changing any
held-out response. Minimum nearest train-to-holdout distances increased
from 1 tile at buffer 0 to 2, 3 and 5 tiles at buffers 1, 2 and 4;
corresponding medians of the within-repeat nearest-distance medians were
3, 5 and 16 tiles. This separation came at a substantial coverage cost:
the median retained training-tile count was 270, 100 and 19, compared
with 438 at buffer 0. Buffer 4 retained only 1.44%–6.62% of original
training tiles across repeats, although the fixed sample size of 12,000
remained available. PC1 pair correlation declined from 0.898 at distance
1 to 0.157 at distance 8; the median across the 13 channels declined
from 0.861 to 0.119. Dependence therefore persists beyond the original
one-tile nearest distance and cannot be removed by declaration (Table
S18).

Direct recovery was non-monotone. Linear Ridge median RMSE was 0.001563,
0.001113, 0.001305 and 0.002845 at buffers 0, 1, 2 and 4; corresponding
Elastic Net values were 0.004241, 0.004063, 0.003925 and 0.004844, and
oracle values were 0.001211, 0.001163, 0.001286 and 0.001530. Buffer 1
sometimes improved recovery, but buffer 4 generally reversed that gain.
The nonlinear-additive oracle was comparatively stable (0.001140,
0.001088, 0.001113 and 0.001136), whereas interaction-oracle RMSE rose
from 0.012313 at buffer 0 to 0.021910 at buffer 4. These differences
combine distance, spatial support and training composition; they are not
a pure distance–response law (Table S17).

Prediction showed the same support trade-off. Random-forest median
$R^{2}$ for the linear mechanism changed from 0.920 to 0.916, 0.876 and
0.775 across buffers 0, 1, 2 and 4; for the hybrid mechanism it changed
from 0.945 to 0.945, 0.941 and 0.811. Hybrid MLP $R^{2}$ changed from
0.958 to 0.958, 0.957 and 0.895, while clean-function RMSE increased
from 0.00626 to 0.02491. P3 is therefore supported as protocol and
support sensitivity, not as proof that wider buffers monotonically
improve estimation or prediction.

![](C:/Users/莫名的wsr/Desktop/论文台西/论文权重可识别性/figures/final/fig5.png)

Figure 5. Spatial separation and joint-shift diagnostics. (A) Direct
RMSE for Ridge and the oracle under five independent tile-disjoint
partitions. (B,C) Median changes and observed ranges in test $R^{2}$ and
absolute RMSE after NLI-selected joint shift relative to spatial blocks.
(D) Direct-RMSE medians and five-replicate ranges for linear Ridge,
Elastic Net and oracle at buffer widths 0, 1, 2 and 4 tiles. Buffer
widths change both nearest distance and training support; panel D is not
a monotonic distance–response estimate.

### 3.5. Noise, sample size, discretization and joint-distribution stress

Increasing noise generally reduced recoverable response information,
whereas larger samples improved same-scale recovery and some diagnostic
outcomes, with mechanism- and estimand-specific magnitudes. Figure 6
uses trajectories for noise and sample size, but categorical points with
five-replicate intervals for discretization and joint-distribution
interventions.

For three-level responses, the original oracle outcome was not a
single-start artifact. Under random-pixel splitting, both original and
multistart median test $R^{2}$ were approximately 0.496417,
positive-normalized cosine was approximately 0.492481 and direct RMSE
was approximately 0.138885. Under spatial blocking, corresponding values
were approximately 0.488639, 0.483566 and 0.141630. Training losses were
also essentially unchanged. Single-start artifacts can therefore be
removed as the original explanation, but the justified conclusion
remains narrower: degradation persists under the current squared-error
objective, discrete information and frozen structure. This neither
proves statistical non-identifiability nor excludes different behaviour
under other objectives or model classes.

Independent channel permutation measures joint-distribution disruption
rather than increasing collinearity alone. Because marginal ranks,
support and dependence change together, we do not fit a “collinearity
dose–response” law or treat this intervention as interchangeable with
noise or sample size.

![](C:/Users/莫名的wsr/Desktop/论文台西/论文权重可识别性/figures/final/fig6.png)

Figure 6. Noise, sample size, response discretization and
joint-distribution stress for linear Ridge, MLP and the structured
oracle. Points and ranges summarize five replicates under random-pixel
and tile-disjoint-block protocols; independent-column stress uses random
pixels only. The response is positive-normalized cosine. Black crosses
are the additional multistart oracle check for three-level responses.
Independent permutation is a joint-distribution intervention, not a pure
collinearity dose–response axis.

## 4. Discussion

### 4.1. Supported and unsupported conclusions

The first conclusion is restricted to finite-sample recovery and is
conditional: same-scale estimators recovered several generating
parameters with quantifiable errors under disclosed structures and fixed
configurations, while protocol and response information altered those
errors. The second is estimand-dependent: post-hoc vectors can differ
from generating coefficients and from one another, and truncation and
thresholds alter low-alignment counts. The third is protocol-dependent:
spatial index separation, joint shift and discretization alter
evaluation outcomes, but $R^{2}$ must be interpreted with RMSE and
response variance.

The experiments do not prove global or local statistical
identifiability, derive sample-complexity bounds or establish the best
attainable performance of any model family. Multistart optimization is
not a global-optimality proof; tile-disjoint splitting is not a
spatial-independence test; oracle structure cannot be transferred to an
ordinary black-box model. These restrictions define the scope of the
claims.

### 4.2. Relation to nearest-neighbour studies

Mamalakis et al. established a known-truth neural-attribution benchmark
for geoscience [8]; Krell et al. examined correlated features in
geoscientific neural attribution [11]; Sweet et al. showed that
evaluation strategy affects process-model importance [15]. Lengerich
et al. clarified main and purified effects through functional
decomposition [16]. Our increment is combinational and falsifiable
rather than a new identification theory. P1 was supported by
$NRMSE_{u}<1$ for all 20 Table 1 groups, while Ridge–oracle paired
intervals crossing zero prevented an unnecessary estimator hierarchy.
P2 was supported in 55 of 60 matched groups, with five NLI-shift
exceptions retained. P3 is evaluated by the buffer, nearest-distance and
correlogram evidence in Section 3.4, including loss of training support.
Table S12 compares input types, truth objects, spatial protocols and
outputs study by study; Table S13 makes the corresponding analysis
populations auditable.

### 4.3. Reporting recommendations

Applied studies should first declare the estimand: generating parameter,
pure main effect, local gradient, conditional predictive contribution or
perturbation importance. They should then disclose known structure and
estimator scale, reporting direct parameter RMSE only for same-scale
quantities. Split construction, effective replicate unit, covariate
support and response variance should be explicit. $R^{2}$, RMSE and,
where available, clean-function error should be reported together.
Finally, cosine and rank outcomes require vector-processing rules,
negative-entry handling, thresholds and unique-fit counts, with
explanation-only repeats separated from model initialization.

A single main-effect vector cannot summarize interactions and
non-compensatory branches. Total functional contribution requires a
target-matched decomposition or conditional explanation with branch
correlation disclosed. Fixed-weight recovery requires a model with the
corresponding parameter scale rather than reverse interpretation of an
arbitrary post-hoc vector from a high-performing black box.

### 4.4. Limitations

The empirical domain is a single masked, region-specific dataset. Its
WGS 84 CRS and affine transform permit coordinate mapping, but they do
not establish geographic extrapolation or independent-region validation.
Responses are controlled constructions, not field truth. Five mechanisms
and six frozen configurations cannot cover all links, interactions,
temporal models, spatial statistical models or explanation algorithms.
Five independent data–response replicates improve uncertainty
description but provide no asymptotic guarantee; percentile-bootstrap
intervals from five values are discrete and often endpoint-driven.
Spatial buffers remove nearby training tiles but simultaneously shrink
and redistribute training support, while the observed correlogram
confirms remaining dependence beyond one tile. Neither buffers nor grid
correlations establish geographic independence.
The MLP uses only the current two-hidden-layer (32,16) tanh
configuration, and tree and GAM configurations were not optimized
exhaustively. The oracle receives substantial generating information and
serves estimand and optimization diagnosis rather than deployment.

This is therefore a methodological stress test and reporting framework,
not an empirical groundwater-enrichment assessment. Regional application
requires source metadata, spatial referencing, measured responses,
independent-region validation and an estimand tied to the scientific
question.

## 5. Conclusions

For RQ1, same-scale estimators showed quantifiable finite-sample
recovery under the tested linear, monotonic-link, fixed-power additive
and other disclosed structures, with errors varying by protocol and
response information; all 20 Table 1 groups improved on the uniform
baseline. For RQ2, differences between post-hoc diagnostics
and generating coefficients must be interpreted through explanation
target, vector transformation and threshold; 132 records did not
represent 132 independent model failures. For RQ3, tile-disjoint
blocking, spatial buffers and NLI-selected joint shift changed
evaluation outcomes. Wider buffers increased nearest distance but also
reduced spatial support, so neither independence nor monotonic
improvement can be inferred. Response variance and RMSE should accompany
$R^{2}$.

Weight interpretation in remote-sensing composite indices should
therefore define the estimand first, select models and diagnostics
second, and evaluate under spatial and distributional protocols matched
to the target. High predictive performance is not a substitute for
direct recovery or target-matched explanation assessment.

## Data and code availability

Revision materials include fixed configurations, split indices, original
result CSVs, 600 independent split/response fits, 450 nonzero-buffer
fits, diagnostic vectors, explanation repeats, multistart records,
uncertainty and paired-comparison tables, buffer/distance diagnostics,
supplementary tables and reproducible scripts. The large common-domain
array is supplied separately and read through `--data`, avoiding
machine-specific absolute paths. Source-product provenance, temporal
support, CRS and affine metadata are listed in Tables S11 and S19, together
with the archived source-GeoTIFF and spatial-reference mapping. Public
repository, release, licence and DOI for this weight-identifiability project
remain author-supplied submission items: [To be completed].

## Author contributions

[To be completed using CRediT.]

## Conflicts of interest

[To be completed.]

## Funding

[To be completed.]

## Acknowledgements

[To be completed.]

## References

[1] Greco S, Ishizaka A, Tasiou M, Torrisi G. On the methodological
framework of composite indices: a review of the issues of weighting,
aggregation, and robustness. *Social Indicators Research*, 2019, 141:
61–94. https://doi.org/10.1007/s11205-017-1832-9.

[2] Saaty T L. Decision making with the analytic hierarchy process.
*International Journal of Services Sciences*, 2008, 1(1): 83–98.
https://doi.org/10.1504/IJSSCI.2008.017590.

[3] Molnar C, König G, Herbinger J, et al. General pitfalls of
model-agnostic interpretation methods for machine learning models. In:
*xxAI 2020*, LNCS 13200. Cham: Springer, 2022: 39–68.
https://doi.org/10.1007/978-3-031-04083-2_4.

[4] Rudin C. Stop explaining black box machine learning models for
high stakes decisions and use interpretable models instead. *Nature
Machine Intelligence*, 2019, 1: 206–215.
https://doi.org/10.1038/s42256-019-0048-x.

[5] Yang M, Kim B. Benchmarking attribution methods with relative
feature importance. *arXiv*, 2019: 1907.09701.
https://arxiv.org/abs/1907.09701.

[6] Hooker S, Erhan D, Kindermans P J, et al. A benchmark for
interpretability methods in deep neural networks. *NeurIPS*, 2019, 32:
9734–9745.

[7] Gevaert C M. Explainable AI for earth observation: a review
including societal and regulatory perspectives. *International Journal
of Applied Earth Observation and Geoinformation*, 2022, 112: 102869.
https://doi.org/10.1016/j.jag.2022.102869.

[8] Mamalakis A, Ebert-Uphoff I, Barnes E A. Neural network
attribution methods for problems in geoscience: a novel synthetic
benchmark dataset. *Environmental Data Science*, 2022, 1: e8.
https://doi.org/10.1017/eds.2022.7.

[9] Tolomei G, Silvestri F, Haines A, et al. Interpretable predictions
of tree-based ensembles via actionable feature tweaking. *KDD*, 2017:
465–474. https://doi.org/10.1145/3097983.3098039.

[10] Sundararajan M, Taly A, Yan Q. Axiomatic attribution for deep
networks. *ICML*, PMLR 70, 2017: 3319–3328.

[11] Krell E, Mamalakis A, King S A, Tissot P, Ebert-Uphoff I. The
influence of correlated features on neural network attribution methods
in geoscience. *Environmental Data Science*, 2025, 4: e29.
https://doi.org/10.1017/eds.2025.19.

[12] Roberts D R, Bahn V, Ciuti S, et al. Cross-validation strategies
for data with temporal, spatial, hierarchical, or phylogenetic
structure. *Ecography*, 2017, 40: 913–929.
https://doi.org/10.1111/ecog.02881.

[13] Meyer A P, Ley D, Srinivas S, Lakkaraju H. On minimizing the
impact of dataset shifts on actionable explanations. *Proceedings of the
39th Conference on Uncertainty in Artificial Intelligence*, PMLR 216,
2023: 1434–1444. https://proceedings.mlr.press/v216/meyer23a.html.

[14] Ploton P, Mortier F, Réjou-Méchain M, et al. Spatial validation
reveals poor predictive performance of large-scale ecological mapping
models. *Nature Communications*, 2020, 11: 4540.
https://doi.org/10.1038/s41467-020-18321-y.

[15] Sweet L-B, Müller C, Anand M, Zscheischler J. Cross-validation
strategy impacts the performance and interpretation of machine learning
models. *Artificial Intelligence for the Earth Systems*, 2023, 2(4):
e230026. https://doi.org/10.1175/AIES-D-23-0026.1.

[16] Lengerich B, Tan S, Chang C H, et al. Purifying interaction
effects with the functional ANOVA: an efficient algorithm for recovering
identifiable additive models. *AISTATS*, PMLR 108, 2020: 2402–2412.

[17] Breiman L. Random forests. *Machine Learning*, 2001, 45: 5–32.
https://doi.org/10.1023/A:1010933404324.

[18] Pedregosa F, Varoquaux G, Gramfort A, et al. Scikit-learn:
machine learning in Python. *Journal of Machine Learning Research*,
2011, 12: 2825–2830.

[19] Hastie T J, Tibshirani R J. Generalized additive models.
*Statistical Science*, 1986, 1(3): 297–318.
https://doi.org/10.1214/ss/1177013604.

[20] Lundberg S M, Lee S I. A unified approach to interpreting model
predictions. *NeurIPS*, 2017, 30: 4765–4774.

[21] Ancona M, Ceolini E, Öztireli C, et al. Towards better
understanding of gradient-based attribution methods for deep neural
networks. *ICLR*, 2018.

[22] Adebayo J, Gilmer J, Muelly M, et al. Sanity checks for saliency
maps. *NeurIPS*, 2018, 31: 9505–9515.

[23] Samek W, Montavon G, Lapuschkin S, et al. Explaining deep neural
networks and beyond: a review of methods and applications. *Proceedings
of the IEEE*, 2021, 109(3): 247–278.
https://doi.org/10.1109/JPROC.2021.3060483.

[24] Montgomery D C, Peck E A, Vining G G. *Introduction to Linear
Regression Analysis*. 5th ed. Hoboken: Wiley, 2012.

[25] O’Brien R M. A caution regarding rules of thumb for variance
inflation factors. *Quality & Quantity*, 2007, 41: 673–690.
https://doi.org/10.1007/s11135-006-9018-6.

[26] Jolliffe I T. *Principal Component Analysis*. 2nd ed. New York:
Springer, 2002.

[27] Virtanen P, Gommers R, Oliphant T E, et al. SciPy 1.0:
fundamental algorithms for scientific computing in Python. *Nature
Methods*, 2020, 17: 261–272. https://doi.org/10.1038/s41592-019-0686-2.

[28] Oliphant T E. *A Guide to NumPy*. USA: Trelgol Publishing, 2006.

[29] Harris C R, Millman K J, van der Walt S J, et al. Array
programming with NumPy. *Nature*, 2020, 585: 357–362.
https://doi.org/10.1038/s41586-020-2649-2.
