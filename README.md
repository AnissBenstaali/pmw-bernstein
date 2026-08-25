# A Theoretical Refinement of the Adaptive Step in Private Multiplicative Weights

**Mohamed Aniss Benstaali — Final-Year Project (PFE), August 2026**

[Read the complete paper](paper/pmw-bernstein-theoretical-refinement.pdf)

## About this work

I developed this work during my final-year project on differential privacy for medical and healthcare data. My starting point was a question that appears naturally when sensitive data are queried repeatedly: how can we answer a sequence of adaptively chosen statistical queries while controlling the information revealed about each individual?

I study this question through the Private Multiplicative Weights framework. PMW maintains a public hypothesis distribution and uses it to answer queries. When the hypothesis is sufficiently accurate, its prediction can be released directly. When the prediction is inaccurate, the mechanism obtains a private numerical answer and updates the hypothesis.

The privacy mechanisms used in the report are standard. I use Sparse Vector to identify the rounds that require correction and the Gaussian mechanism to release a numerical answer on those rounds. My main focus is the update itself. I analyze a step size that adapts to both the estimated query error and the variance of the query under the current hypothesis.

## Research question

Let $p$ denote the empirical distribution of a private dataset and let $h_t$ be the public hypothesis at round $t$. For a normalized linear query $q_t:\mathcal X\rightarrow[0,1]$, I write

```math
\mu_t = \mathbb E_{h_t}[q_t],
\qquad
a_t = \mathbb E_p[q_t],
```

and define the absolute prediction error and the hypothesis variance by

```math
e_t = |\mu_t-a_t|,
\qquad
v_t = \mathrm{Var}_{h_t}(q_t).
```

On a difficult round, the private numerical answer gives an estimate $\widehat e_t$ of the current error. I consider the adaptive step

```math
\eta_t
=
\log\!\left(1+\frac{\widehat e_t}{v_t}\right).
```

The central question of the report is whether this variance-adaptive choice gives a measurable improvement in the multiplicative-weights potential, and what this implies for the total number of hypothesis updates.

## Mechanism

I work with a private dataset of fixed size $n$ and substitution adjacency: two datasets are adjacent when they differ in one row. Since every query takes values in $[0,1]$, both the numerical query and the screening statistic have sensitivity at most $1/n$.

At each round, the mechanism proceeds as follows:

1. I compute the hypothesis prediction $\mu_t$ and the variance $v_t$.
2. A pure differentially private Sparse Vector screen classifies the round as easy or difficult.
3. On an easy round, the mechanism publishes $\mu_t$ and keeps the hypothesis unchanged.
4. On a difficult round, it publishes a Gaussian-perturbed answer $y_t$ and forms

```math
\widehat d_t=\mu_t-y_t,
\qquad
\widehat e_t=|\widehat d_t|,
\qquad
\widehat s_t=\mathrm{sign}(\widehat d_t).
```

5. I update the hypothesis according to

```math
h_{t+1}(x)
=
\frac{h_t(x)\exp(-\eta_t\widehat s_t q_t(x))}
     {\sum_{x'\in\mathcal X}h_t(x')
     \exp(-\eta_t\widehat s_tq_t(x'))}.
```

The mechanism has a hard cutoff of $C$ difficult rounds. I include this stopping rule explicitly in both the algorithm and the utility statement so that the privacy budget and the published transcript are treated consistently.

## What I prove

I use the Kullback–Leibler divergence

```math
\Phi_t=\mathrm{KL}(p\|h_t)
```

as a potential function. I first derive a variance-sensitive lower bound on the progress of a single multiplicative-weights update. For the idealized error $e_t$, the step

```math
\eta_t^\star
=
\log\!\left(1+\frac{e_t}{v_t}\right)
```

is the unique maximizer of that lower bound. The private mechanism uses the plug-in version obtained by replacing $e_t$ with $\widehat e_t$.

Suppose that the private estimate has the correct sign and satisfies

```math
\widehat e_t\in\left[\frac{e_t}{2},\frac{3e_t}{2}\right].
```

I prove the one-step decrease

```math
\Phi_t-\Phi_{t+1}
\geq
\frac{3}{8}\frac{e_t^2}{v_t+e_t}.
```

Summing this inequality over the set $U$ of update rounds gives the global weighted-energy bound

```math
\sum_{t\in U}\frac{e_t^2}{v_t+e_t}
\leq
\frac{8}{3}\mathrm{KL}(p\|r),
```

where $r=h_1$ is the public full-support prior.

This inequality leads to two update regimes. Without an additional relation between variance and error, I obtain

```math
|U|
\leq
\frac{40}{3}
\frac{\mathrm{KL}(p\|r)}{\alpha^2}.
```

If the update rounds satisfy the local Bernstein-type relation

```math
v_t\leq B e_t,
```

then I obtain the faster bound

```math
|U|
\leq
\frac{16}{3}(B+1)
\frac{\mathrm{KL}(p\|r)}{\alpha}.
```

The distinction is therefore between the usual $O(1/\alpha^2)$ update count and an $O(1/\alpha)$ count when the local variance is controlled by the discrepancy being corrected.

## Privacy and accuracy statement

I separate the privacy analysis from the potential analysis. The Sparse Vector component receives a budget $\varepsilon_{\mathrm{sv}}$, while the numerical releases receive a total budget $(\varepsilon_{\mathrm{num}},\delta)$. By adaptive sequential composition, the complete interactive mechanism is

```math
(\varepsilon_{\mathrm{sv}}+\varepsilon_{\mathrm{num}},\delta)
\text{-differentially private}.
```

I then give explicit high-probability conditions for the Laplace and Gaussian noise. On the calibrated event, the private error estimate has the sign and relative accuracy required by the potential argument, and every answer published before the cutoff is $\alpha$-accurate. I also derive strict non-exhaustion conditions under which the mechanism processes the entire adaptive transcript rather than reaching the cutoff early.

For a uniform prior, I use

```math
\mathrm{KL}(p\|r)
=
\log|\mathcal X|-H(p)
\leq
\log|\mathcal X|,
```

which gives a public, data-independent quantity for selecting a sufficient cutoff.

## Connection with healthcare data

My broader motivation is the private analysis of healthcare information. Medical datasets often support repeated aggregate questions concerning cohorts, diagnoses, treatments, outcomes, or rare events. These questions can be selected adaptively because the result of one analysis often determines the next question.

The theoretical model in this report is independent of a particular dataset. This makes the result applicable to normalized counting and statistical queries in different domains while preserving the healthcare motivation of my PFE. Indicator queries provide a useful example. If $q_t=\mathbf 1_A$ for an event $A$, then

```math
v_t=\mu_t(1-\mu_t)\leq\mu_t.
```

When the empirical frequency of the event is appreciably larger than its mass under the current hypothesis, the Bernstein-type relation follows. This connects the fast update regime to rare-event queries, which are common in medical and epidemiological analysis.

## Organization of the paper

I organize the report in five main stages. I first define the data model, adjacency relation, adaptive analyst, and query sensitivity. I then present the complete PMW–Bernstein mechanism and its privacy accounting. The central part develops the one-step potential analysis and the global weighted-energy inequality. After that, I calibrate the screening and numerical noise events. I conclude by combining these elements into a complete privacy–utility theorem and interpreting the Bernstein-type condition.

## Citation

If you refer to this work, please use the following citation:

> Mohamed Aniss Benstaali. *A Theoretical Refinement of the Adaptive Step in Private Multiplicative Weights*. Final-Year Project report, École Nationale Supérieure d'Informatique, August 2026.

```bibtex
@techreport{benstaali2026pmwbernstein,
  author      = {Mohamed Aniss Benstaali},
  title       = {A Theoretical Refinement of the Adaptive Step in Private Multiplicative Weights},
  institution = {École Nationale Supérieure d'Informatique},
  year        = {2026},
  month       = aug
}
```
