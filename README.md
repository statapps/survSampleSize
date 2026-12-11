# Sample size for a two-arm RCT with piecewise exponential survival

**Live app:** https://bingshu-power-surv.share.connect.posit.cloud

**Backup (Shinylive, runs in your browser):** https://statapps.github.io/survSampleSize/

<img src="qr/app-qr.png" alt="QR code linking to the live app" width="180">

A Shiny app that computes the sample size and power of a two-arm randomized trial with a time-to-event endpoint.

- **Control-arm survival** comes from landmark rates such as S(3) and S(5). One landmark gives an exponential model; two or more give a piecewise exponential model.
- **Treatment effect** assumes proportional hazards and is set by a hazard ratio.
- **Trial type:** superiority (H0: HR = 1) or non-inferiority (H0: HR >= margin M vs H1: HR = expected HR).
- **Accrual** is a maximum rate (all sites active, log-scale input) times the percentage of sites active in (0,6], (6,12], (12,18], (18,24] and 24+ months, with optional dropout.
- **Interim analyses** (optional) use Lan-DeMets or Hwang-Shih-DeCani alpha spending, plus an optional non-binding futility boundary.

The required number of events uses the Schoenfeld formula, with a group-sequential inflation factor when interim analyses are added. Group-sequential boundaries were cross-checked against `rpact`.

Run locally:

```r
shiny::runApp()
```

Deployed with Posit Connect Cloud, which reads `manifest.json`.
