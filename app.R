# Sample size / power for a two-arm RCT with a time-to-event endpoint
# - Control-arm survival: exponential (1 landmark S(t)) or piecewise exponential (2+ landmarks)
# - Treatment arm: proportional hazards, h1(t) = HR * h0(t)
# - Piecewise-constant accrual: (0,6], (6,12], (12,18], (18,24], (24, inf) months
# - Optional exponential dropout
# - Required events: Schoenfeld (1981) log-rank formula, inflated for group sequential designs
# - Optional interim analyses at chosen event fractions: alpha-spending efficacy boundaries
#   (Lan-DeMets OBF / Pocock, Hwang-Shih-DeCani) and optional non-binding beta-spending futility
#
# Run with: shiny::runApp("survival_ss_app")

library(shiny)

# ---------------------------------------------------------------- engine ----

ACC_BREAKS <- c(0, 6, 12, 18, 24, Inf)   # months

# Piecewise hazards from landmark survival probabilities (times in months)
pw_hazards <- function(times, surv) {
  o <- order(times); times <- times[o]; surv <- surv[o]
  t0 <- c(0, head(times, -1)); s0 <- c(1, head(surv, -1))
  data.frame(start = t0, end = times,
             hazard = -log(surv / s0) / (times - t0))
}
# The last hazard extends beyond the last landmark.
cumhaz_fun <- function(hz) {
  starts <- hz$start; h <- hz$hazard
  Hs <- c(0, cumsum(h * (hz$end - hz$start)))   # H at each start
  function(t) {
    j <- findInterval(t, starts)
    Hs[j] + h[j] * (t - starts[j])
  }
}
haz_fun <- function(hz) function(t) hz$hazard[findInterval(t, hz$start)]

# Cumulative incidence of the event (in the presence of exponential dropout eta)
# as a function of follow-up time; computed once on a fine grid.
event_cdf <- function(hz, HR, eta, horizon = 600, dt = 0.02) {
  H <- cumhaz_fun(hz); h <- haz_fun(hz)
  g <- seq(0, horizon, by = dt)
  dens <- HR * h(g) * exp(-HR * H(g) - eta * g)
  cum <- c(0, cumsum((head(dens, -1) + tail(dens, -1)) / 2 * dt))
  approxfun(g, cum, rule = 2)
}

accrual_rate <- function(rates) function(u) rates[findInterval(u, ACC_BREAKS, rightmost.closed = TRUE)]

n_enrolled <- function(A, rates) {
  len <- pmax(0, pmin(A, ACC_BREAKS[-1]) - ACC_BREAKS[-6])
  sum(rates * len)
}

# Expected events by calendar time Tm, accrual over [0, A]
expected_events <- function(A, Tm, rates, F0, F1, p1) {
  pieces <- lapply(seq_len(5), function(k) {
    lo <- ACC_BREAKS[k]; hi <- min(A, ACC_BREAKS[k + 1], Tm)
    if (hi <= lo || rates[k] == 0) return(c(0, 0))
    e0 <- integrate(function(u) F0(Tm - u), lo, hi, subdivisions = 500)$value
    e1 <- integrate(function(u) F1(Tm - u), lo, hi, subdivisions = 500)$value
    rates[k] * c((1 - p1) * e0, p1 * e1)
  })
  colSums(do.call(rbind, pieces))   # c(control, treatment)
}

schoenfeld_events <- function(alpha, sides, power, HR, p1) {
  za <- qnorm(1 - alpha / sides); zb <- qnorm(power)
  (za + zb)^2 / (p1 * (1 - p1) * log(HR)^2)
}
power_from_events <- function(D, alpha, sides, HR, p1) {
  pnorm(sqrt(D * p1 * (1 - p1)) * abs(log(HR)) - qnorm(1 - alpha / sides))
}

# ------------------------------------------------- group sequential engine ----
# Canonical joint distribution: Z_k ~ N(delta * sqrt(t_k), 1), corr(Z_j, Z_k) = sqrt(t_j / t_k),
# t_k = information (event) fraction, delta = |log HR| * sqrt(Dmax * p1 * (1 - p1)).
# Boundary-crossing probabilities by recursive numerical integration
# (Armitage, McPherson & Rowe 1969; Jennison & Turnbull 2000, ch. 19).

spend <- function(t, total, type, gamma = -4) {
  switch(type,
    OF  = 2 - 2 * pnorm(qnorm(1 - total / 2) / sqrt(t)),          # Lan-DeMets O'Brien-Fleming
    P   = total * log(1 + (exp(1) - 1) * t),                       # Lan-DeMets Pocock
    HSD = if (abs(gamma) < 1e-8) total * t else
            total * (1 - exp(-gamma * t)) / (1 - exp(-gamma)))     # Hwang-Shih-DeCani
}

simpson_w <- function(m, h) h / 3 * c(1, rep(c(4, 2), length.out = m - 2), 1)

# state = NULL before analysis 1, else list(z grid, weight*density, t)
gs_upper <- function(st, tk, b, delta) {
  if (is.null(st)) return(pnorm(b - delta * sqrt(tk), lower.tail = FALSE))
  d <- tk - st$t
  sum(st$wg * pnorm((b * sqrt(tk) - st$z * sqrt(st$t) - delta * d) / sqrt(d), lower.tail = FALSE))
}
gs_lower <- function(st, tk, a, delta) {
  if (!is.finite(a)) return(0)
  if (is.null(st)) return(pnorm(a - delta * sqrt(tk)))
  d <- tk - st$t
  sum(st$wg * pnorm((a * sqrt(tk) - st$z * sqrt(st$t) - delta * d) / sqrt(d)))
}
gs_advance <- function(st, tk, a, b, delta, m = 301) {
  mu <- delta * sqrt(tk)
  lo <- max(a, mu - 8); hi <- min(b, mu + 8)
  if (hi <= lo) return(list(z = mu, wg = 0, t = tk))
  z <- seq(lo, hi, length.out = m)
  dens <- if (is.null(st)) dnorm(z - mu) else {
    d <- tk - st$t
    M <- outer(-st$z * sqrt(st$t) - delta * d, z * sqrt(tk), "+") / sqrt(d)
    sqrt(tk / d) * colSums(st$wg * dnorm(M))
  }
  list(z = z, wg = simpson_w(m, z[2] - z[1]) * dens, t = tk)
}

# Probabilities of crossing each bound, for given bounds and drift
gs_probs <- function(t, a, b, delta) {
  K <- length(t); up <- lo <- numeric(K); st <- NULL
  for (k in seq_len(K)) {
    up[k] <- gs_upper(st, t[k], b[k], delta)
    lo[k] <- if (k < K) gs_lower(st, t[k], a[k], delta) else 1 - sum(up) - sum(lo[-K])
    if (k < K) st <- gs_advance(st, t[k], a[k], b[k], delta)
  }
  list(up = up, lo = lo)
}

# Efficacy bounds via alpha spending (computed ignoring futility = non-binding futility),
# optional futility bounds via beta spending; solves the drift for the target power.
gs_design <- function(t, alpha1, beta, sfu, gu, sfl, gl) {
  K <- length(t)
  if (K == 1) {
    b <- qnorm(1 - alpha1); delta <- b + qnorm(1 - beta)
    return(list(t = 1, a = b, b = b, delta = delta, alpha_cum = alpha1))
  }
  # efficacy bounds under H0
  acum <- spend(t, alpha1, sfu, gu); inc <- diff(c(0, acum))
  b <- numeric(K); st <- NULL
  for (k in seq_len(K)) {
    f <- function(x) gs_upper(st, t[k], x, 0) - inc[k]
    b[k] <- if (inc[k] < 1e-12) 8 else uniroot(f, c(-5, 12), tol = 1e-10)$root
    if (k < K) st <- gs_advance(st, t[k], -Inf, b[k], 0)
  }
  # futility bounds (depend on delta) and power
  fut_bounds <- function(delta) {
    a <- rep(-Inf, K); a[K] <- b[K]
    if (sfl == "none") return(a)
    binc <- diff(c(0, spend(t, beta, sfl, gl))); st <- NULL
    for (k in seq_len(K - 1)) {
      if (binc[k] < 1e-12) a[k] <- -Inf
      else if (gs_lower(st, t[k], b[k], delta) <= binc[k]) a[k] <- b[k]
      else a[k] <- uniroot(function(x) gs_lower(st, t[k], x, delta) - binc[k],
                           c(-20, b[k]), tol = 1e-10)$root
      st <- gs_advance(st, t[k], a[k], b[k], delta)
    }
    a
  }
  pw <- function(delta) sum(gs_probs(t, fut_bounds(delta), b, delta)$up)
  delta <- uniroot(function(d) pw(d) - (1 - beta), c(0.01, 20), tol = 1e-8)$root
  list(t = t, a = fut_bounds(delta), b = b, delta = delta, alpha_cum = acum)
}

# Main design solver
#   HR:  expected hazard ratio (trt / ctl) under H1; drives the event projections
#   HR0: hazard ratio under H0: 1 for superiority, the margin M for non-inferiority
#   ia:  information fractions of the interim analyses (numeric(0) = no interim)
design <- function(times_m, surv, HR, alpha, sides, power, ratio, rates,
                   dropout_annual, mode, minfu, acc_dur,
                   ia = numeric(0), sfu = "OF", gu = -4, sfl = "none", gl = -2, HR0 = 1) {
  hz <- pw_hazards(times_m, surv)
  eta <- if (dropout_annual > 0) -log(1 - dropout_annual) / 12 else 0
  F0 <- event_cdf(hz, 1, eta); F1 <- event_cdf(hz, HR, eta)
  p1 <- ratio / (1 + ratio)
  eff <- abs(log(HR) - log(HR0))            # effect size on the log-HR scale
  Dfix <- schoenfeld_events(alpha, sides, power, HR / HR0, p1)
  gsd <- gs_design(c(ia, 1), alpha / sides, 1 - power, sfu, gu, sfl, gl)
  D <- gsd$delta^2 / (p1 * (1 - p1) * eff^2)
  Dceil <- ceiling(D)
  totE <- function(A, Tm) sum(expected_events(A, Tm, rates, F0, F1, p1))

  if (mode == "accrual") {          # given minimum follow-up, solve accrual duration
    f <- function(A) totE(A, A + minfu) - Dceil
    Amax <- 480
    if (f(Amax) < 0) stop("Required events cannot be reached within 40 years of accrual. Increase accrual rates or follow-up.")
    A <- uniroot(f, c(1e-6, Amax), tol = 1e-6)$root
    Tm <- A + minfu
  } else {                          # given accrual duration, solve study duration
    A <- acc_dur
    f <- function(Tm) totE(A, Tm) - Dceil
    if (f(A + 600) < 0) stop("With this accrual duration, too few patients enroll to ever observe the required events. Lengthen accrual or increase rates.")
    Tm <- if (f(A) >= 0) A else uniroot(f, c(A, A + 600), tol = 1e-6)$root
  }
  N <- n_enrolled(A, rates)
  ev <- expected_events(A, Tm, rates, F0, F1, p1)

  # Interim analyses: event targets, calendar times (under H1), enrollment
  K <- length(gsd$t)
  Dk <- gsd$t * Dceil
  Tk <- c(vapply(Dk[-K], function(d) uniroot(function(x) totE(A, x) - d, c(1e-6, Tm), tol = 1e-6)$root, numeric(1)), Tm)
  Nk <- sapply(Tk, function(x) n_enrolled(min(x, A), rates))
  delta_c <- eff * sqrt(Dceil * p1 * (1 - p1))     # drift at the rounded-up events
  pr1 <- gs_probs(gsd$t, gsd$a, gsd$b, delta_c)
  pr0 <- gs_probs(gsd$t, gsd$a, gsd$b, 0)
  stop_p <- function(pr) c(pr$up[-K] + pr$lo[-K], 1 - sum(pr$up[-K] + pr$lo[-K]))
  se <- 1 / sqrt(Dk * p1 * (1 - p1))
  # observed HR at which Z equals z (Z > 0 points from HR0 towards the expected HR)
  hr_at <- function(z) if (HR < HR0) HR0 * exp(-z * se) else HR0 * exp(z * se)
  bounds <- data.frame(
    k = seq_len(K), t = gsd$t, Dk = Dk, Tk = Tk, Nk = Nk,
    b = gsd$b, p_nom = pnorm(gsd$b, lower.tail = FALSE), hr_b = hr_at(gsd$b),
    a = ifelse(seq_len(K) < K & is.finite(gsd$a), gsd$a, NA),
    alpha_cum = gsd$alpha_cum,
    pow_cum = cumsum(pr1$up), fut_cum1 = cumsum(c(pr1$lo[-K], 0))[seq_len(K)])
  bounds$hr_a <- ifelse(is.na(bounds$a), NA, hr_at(ifelse(is.na(bounds$a), 0, bounds$a)))
  bounds$fut_cum1[K] <- NA

  list(hz = hz, HR = HR, HR0 = HR0, eff = eff, eta = eta, p1 = p1, D = D, Dceil = Dceil, Dfix = Dfix, A = A, Tm = Tm,
       N = N, N1 = N * p1, N0 = N * (1 - p1), ev = ev, F0 = F0, F1 = F1,
       rates = rates, alpha = alpha, sides = sides, power = power,
       mode = mode, minfu = minfu, totE = totE,
       gsd = gsd, K = K, bounds = bounds,
       power_achieved = sum(pr1$up),
       ED1 = sum(stop_p(pr1) * Dk), ED0 = sum(stop_p(pr0) * Dk),
       ET1 = sum(stop_p(pr1) * Tk), alpha_eff = sum(gs_probs(gsd$t, rep(-Inf, K), gsd$b, 0)$up),
       sfl = sfl)
}

# Power of the design's boundaries for a given number of final events
gs_power_at <- function(r, Dmax) {
  delta <- r$eff * sqrt(Dmax * r$p1 * (1 - r$p1))
  sum(gs_probs(r$gsd$t, r$gsd$a, r$gsd$b, delta)$up)
}

# --------------------------------------------------------------------- UI ----

acc_labels <- c("(0, 6] m", "(6, 12] m", "(12, 18] m", "(18, 24] m", "(24 m, +)")
# Accrual = maximum rate x percentage of sites active in each interval
rmax_default <- 20                          # patients/month with all sites active
pct_defaults <- c(10, 20, 40, 80, 100)      # % of sites active
# log10 slider value -> patients/month, rounded the same way the slider displays it
log_rate <- function(x) { v <- 10^x; if (v >= 10) round(v) else round(v, 1) }

ui <- fluidPage(
  titlePanel("Sample size: two-arm RCT, piecewise exponential survival (PH)"),
  # Show the log-scale slider's value and tick labels in patients/month
  tags$script(HTML("
    $(document).on('shiny:connected', function() {
      ['rmax'].forEach(function(id) {
        var s = $('#' + id).data('ionRangeSlider');
        if (s) s.update({grid_num: 6, prettify: function(x) {
          var v = Math.pow(10, x);
          return v >= 10 ? Math.round(v) : Math.round(v * 10) / 10;
        }});
      });
    });")),
  sidebarLayout(
    sidebarPanel(width = 4,
      h4("Test"),
      fluidRow(
        column(6, sliderInput("alpha", "Alpha", min = 0.005, max = 0.20, value = 0.05, step = 0.005)),
        column(6, radioButtons("sides", "Sided", c("Two-sided" = 2, "One-sided" = 1), inline = FALSE))
      ),
      sliderInput("power", "Power", min = 0.50, max = 0.99, value = 0.80, step = 0.01),
      radioButtons("trial", "Trial type", c("Superiority" = "sup", "Non-inferiority" = "ni"), inline = TRUE),
      conditionalPanel("input.trial == 'ni'",
        numericInput("margin", "Non-inferiority margin M (HR, trt / ctl)", 1.3, min = 1.01, max = 5, step = 0.01),
        helpText("H0: HR >= M vs H1: HR = expected HR. The test is one-sided at alpha / sides,",
                 "so two-sided 0.05 equals one-sided 0.025.")),
      fluidRow(
        column(6, numericInput("HR", "Hazard ratio (trt / ctl)", 0.70, min = 0.05, max = 5, step = 0.01)),
        column(6, numericInput("ratio", "Allocation trt : ctl", 1, min = 0.1, max = 10, step = 0.1))
      ),
      hr(),
      h4("Control-arm survival S(t)"),
      helpText("1 point gives an exponential model; 2 or more give a piecewise exponential model with",
               "a constant hazard between consecutive points. The last hazard continues after the last point."),
      fluidRow(
        column(6, radioButtons("tunit", "Time unit", c("Years" = "y", "Months" = "m"), inline = TRUE)),
        column(6, numericInput("npts", "Number of points", 2, min = 1, max = 10, step = 1))
      ),
      uiOutput("surv_rows"),
      hr(),
      h4("Accrual"),
      # log scale, 1 to 1000 patients/month: the slider value is log10(rate)
      sliderInput("rmax", "Maximum accrual rate, all sites active (patients / month, log scale)",
                  min = 0, max = 3, value = round(log10(rmax_default), 3), step = 0.001),
      helpText("Percentage of sites active in each interval; accrual rate = maximum rate × percentage."),
      lapply(1:5, function(k)
        sliderInput(paste0("pct", k), acc_labels[k], min = 0, max = 100, value = pct_defaults[k],
                    step = 5, post = "%")),
      uiOutput("acc_rates_txt"),
      hr(),
      h4("Design"),
      radioButtons("mode", NULL,
                   c("Solve accrual duration (given min. follow-up)" = "accrual",
                     "Solve study duration (given accrual duration)" = "study")),
      conditionalPanel("input.mode == 'accrual'",
        numericInput("minfu", "Minimum follow-up after last patient (months)", 24, min = 0, step = 1)),
      conditionalPanel("input.mode == 'study'",
        numericInput("accdur", "Accrual duration (months)", 24, min = 0.5, step = 1)),
      sliderInput("dropout", "Annual dropout probability (both arms)", min = 0, max = 0.5, value = 0, step = 0.01),
      hr(),
      h4("Interim analyses"),
      numericInput("nia", "Number of interim analyses", 2, min = 0, max = 5, step = 1),
      conditionalPanel("input.nia > 0",
        helpText("Timing as a fraction of the total (final) number of events, e.g. 0.33 and 0.67."),
        uiOutput("ia_rows"),
        selectInput("sfu", "Efficacy boundary (alpha spending)",
                    c("Lan-DeMets O'Brien-Fleming" = "OF", "Lan-DeMets Pocock" = "P",
                      "Hwang-Shih-DeCani" = "HSD")),
        conditionalPanel("input.sfu == 'HSD'",
          numericInput("gu", "HSD gamma (efficacy)", -4, min = -20, max = 5, step = 0.5)),
        selectInput("sfl", "Futility boundary (non-binding beta spending)",
                    c("None" = "none", "Hwang-Shih-DeCani" = "HSD",
                      "Lan-DeMets O'Brien-Fleming type" = "OF")),
        conditionalPanel("input.sfl == 'HSD'",
          numericInput("gl", "HSD gamma (futility)", -2, min = -20, max = 5, step = 0.5))
      )
    ),
    mainPanel(width = 8,
      tabsetPanel(id = "tabs", selected = "Enrollment & events",
        tabPanel("Boundaries",
                 plotOutput("p_bounds", height = 380),
                 tableOutput("bounds"),
                 helpText("Z > 0 favours treatment. Two-sided alpha is split as alpha/2 on each side; the efficacy",
                          "boundary shown is for benefit. Futility is non-binding: the efficacy boundaries keep",
                          "type I error at alpha even if a futility boundary is ignored. Calendar times and",
                          "enrollment assume the design hazards (H1).")),
        tabPanel("Survival curves", plotOutput("p_surv", height = 420)),
        tabPanel("Enrollment & events", plotOutput("p_enroll", height = 420)),
        tabPanel("Power vs N", plotOutput("p_power", height = 420)),
        tabPanel("Accrual rates", plotOutput("p_rates", height = 420))
      ),
      br(),
      uiOutput("msg"),
      fluidRow(
        column(6, h4("Design summary"), tableOutput("summary")),
        column(6, h4("Control-arm piecewise hazards"), tableOutput("hazards"))
      ),
      hr(),
      p(style = "color: #555; font-size: 0.9em;",
        HTML(paste0(
          "This App is developed by ",
          "<a href='https://phs.queensu.ca/faculty-research/bingshu-chen' target='_blank'>Bingshu E. Chen</a>, ",
          "<a href='https://www.ctg.queensu.ca' target='_blank'>Canadian Cancer Trials Group</a>, ",
          "Queen's University, Kingston, Ontario, Canada.")))
    )
  )
)

# ----------------------------------------------------------------- server ----

server <- function(input, output, session) {

  default_t <- c(3, 5, 7, 10, 12, 15, 18, 20, 25, 30)
  default_s <- c(0.70, 0.60, 0.52, 0.45, 0.40, 0.35, 0.30, 0.28, 0.24, 0.20)

  output$surv_rows <- renderUI({
    k <- max(1, min(10, as.integer(input$npts %||% 1)))
    lapply(seq_len(k), function(i) {
      # keep values the user already typed when the number of rows changes
      tv <- isolate(input[[paste0("t", i)]]) %||% default_t[i]
      sv <- isolate(input[[paste0("s", i)]]) %||% default_s[i]
      fluidRow(
        column(6, numericInput(paste0("t", i), paste0("Time t", i), tv, min = 0, step = 0.5)),
        column(6, numericInput(paste0("s", i), paste0("S(t", i, ")"), sv, min = 0, max = 1, step = 0.01))
      )
    })
  })

  surv_input <- reactive({
    k <- max(1, min(10, as.integer(input$npts %||% 1)))
    t <- sapply(seq_len(k), function(i) input[[paste0("t", i)]] %||% NA)
    s <- sapply(seq_len(k), function(i) input[[paste0("s", i)]] %||% NA)
    validate(need(all(!is.na(t)) && all(!is.na(s)), "Enter every survival time and probability."))
    validate(need(all(t > 0), "Survival times must be > 0."),
             need(!anyDuplicated(t), "Survival times must be distinct."),
             need(all(s > 0 & s < 1), "Survival probabilities must be strictly between 0 and 1."))
    o <- order(t); t <- t[o]; s <- s[o]
    validate(need(all(diff(s) < 0), "S(t) must strictly decrease as t increases."))
    list(t = t, s = s, t_m = if (input$tunit == "y") t * 12 else t)
  })

  output$ia_rows <- renderUI({
    k <- max(0, min(5, as.integer(input$nia %||% 0)))
    if (k == 0) return(NULL)
    lapply(seq_len(k), function(i)
      numericInput(paste0("ia", i), sprintf("IA %d: fraction of total events", i),
                   round(i / (k + 1), 2), min = 0.01, max = 0.99, step = 0.01))
  })

  ia_input <- reactive({
    k <- max(0, min(5, as.integer(input$nia %||% 0)))
    if (k == 0) return(numeric(0))
    f <- sapply(seq_len(k), function(i) input[[paste0("ia", i)]] %||% NA)
    validate(need(all(!is.na(f)), "Enter a timing for every interim analysis."),
             need(all(f > 0 & f < 1), "Interim timings must be strictly between 0 and 1."),
             need(all(diff(f) > 0), "Interim timings must strictly increase."))
    f
  })

  acc_rates <- reactive({
    log_rate(input$rmax) * sapply(1:5, function(k) input[[paste0("pct", k)]]) / 100
  })

  output$acc_rates_txt <- renderUI({
    r <- acc_rates()
    helpText(strong("Accrual rates (patients / month): "),
             paste(sprintf("%s %g", acc_labels, signif(r, 3)), collapse = ";  "))
  })

  observeEvent(input$trial, {
    updateNumericInput(session, "HR",
      label = if (input$trial == "ni") "Expected HR (trt / ctl)" else "Hazard ratio (trt / ctl)",
      value = if (input$trial == "ni" && isTRUE(input$HR < 0.9)) 1 else
              if (input$trial == "sup" && isTRUE(input$HR == 1)) 0.7 else input$HR)
  }, ignoreInit = TRUE)

  res <- reactive({
    si <- surv_input()
    ia <- ia_input()
    rates <- acc_rates()
    ni <- identical(input$trial, "ni")
    HR0 <- if (ni) input$margin else 1
    validate(need(input$HR > 0, "Hazard ratio must be > 0."),
             need(ni || input$HR != 1, "Hazard ratio must be different from 1."),
             need(!ni || (!is.na(HR0) && HR0 > 1), "The non-inferiority margin M must be > 1."),
             need(!ni || input$HR < HR0, "The expected HR must be below the non-inferiority margin M."),
             need(input$ratio > 0, "Allocation ratio must be > 0."),
             need(rates[5] > 0 || input$mode == "study",
                  "The (24 m, +) percentage must be > 0 when solving for accrual duration (accrual may need to run past 24 months)."))
    out <- tryCatch(
      design(si$t_m, si$s, input$HR, input$alpha, as.numeric(input$sides), input$power,
             input$ratio, rates, input$dropout, input$mode, input$minfu, input$accdur,
             ia = ia, sfu = input$sfu %||% "OF", gu = input$gu %||% -4,
             sfl = input$sfl %||% "none", gl = input$gl %||% -2, HR0 = HR0),
      error = function(e) e)
    validate(need(!inherits(out, "error"), if (inherits(out, "error")) conditionMessage(out) else ""))
    out$si <- si
    out
  })

  output$msg <- renderUI({
    si <- surv_input()
    model <- if (length(si$t) == 1) "Exponential (constant hazard)" else
      sprintf("Piecewise exponential with %d hazard pieces", length(si$t))
    hyp <- if (identical(input$trial, "ni"))
      sprintf("Non-inferiority: H0: HR ≥ %g vs H1: HR = %g.", input$margin, input$HR) else
      sprintf("Superiority: H0: HR = 1 vs H1: HR = %g.", input$HR)
    div(class = "alert alert-info", strong("Control-arm model: "), model,
        "; treatment hazard = HR × control hazard (proportional hazards).", br(),
        strong("Hypotheses: "), hyp)
  })

  output$summary <- renderTable({
    r <- res()
    tab <- data.frame(
      Quantity = c(if (r$K > 1) "Required events, final analysis" else "Required events (Schoenfeld)",
                   "Total sample size N",
                   "  Treatment arm", "  Control arm",
                   "Accrual duration (months)", "Study duration to final analysis (months)",
                   "Min. follow-up (months)",
                   "Expected events at final: control", "Expected events at final: treatment",
                   "Power"),
      Value = c(sprintf("%d  (%.2f)", r$Dceil, r$D),
                sprintf("%d  (%.1f)", ceiling(r$N), r$N),
                sprintf("%.1f", r$N1), sprintf("%.1f", r$N0),
                sprintf("%.2f", r$A), sprintf("%.2f", r$Tm),
                sprintf("%.2f", r$Tm - r$A),
                sprintf("%.1f", r$ev[1]), sprintf("%.1f", r$ev[2]),
                sprintf("%.3f", r$power_achieved))
    )
    if (r$K > 1) tab <- rbind(tab, data.frame(
      Quantity = c("Events for a fixed design (no IA)", "Inflation factor (events)",
                   "Expected events under H1", "Expected events under H0",
                   "Expected time to stop under H1 (months)"),
      Value = c(sprintf("%.1f", r$Dfix), sprintf("%.4f", r$D / r$Dfix),
                sprintf("%.1f", r$ED1), sprintf("%.1f", r$ED0), sprintf("%.1f", r$ET1))))
    tab
  }, striped = TRUE, bordered = TRUE)

  output$bounds <- renderTable({
    r <- res(); b <- r$bounds; K <- r$K
    fmt <- function(x, d) ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
    out <- data.frame(
      Analysis = c(if (K > 1) paste("IA", seq_len(K - 1)), "Final"),
      `Info frac` = fmt(b$t, 3),
      Events = fmt(b$Dk, 1),
      `Month (H1)` = fmt(b$Tk, 1),
      `N enrolled` = fmt(b$Nk, 1),
      `Efficacy Z` = fmt(b$b, 3),
      `Nominal p (1-sided)` = formatC(b$p_nom, format = "g", digits = 3),
      `HR at efficacy` = fmt(b$hr_b, 3),
      `Cum. alpha spent` = formatC(b$alpha_cum, format = "g", digits = 3),
      `Cum. P(efficacy | H1)` = fmt(b$pow_cum, 3),
      check.names = FALSE)
    if (r$sfl != "none" && K > 1) {
      out$`Futility Z` <- fmt(b$a, 3)
      out$`HR at futility` <- fmt(b$hr_a, 3)
      out$`Cum. P(futility | H1)` <- fmt(b$fut_cum1, 3)
    }
    out
  }, striped = TRUE, bordered = TRUE, align = "l")

  output$p_bounds <- renderPlot({
    r <- res(); b <- r$bounds
    fin_a <- b$a[!is.na(b$a)]
    yl <- range(c(b$b, fin_a, 0, -1), finite = TRUE) + c(-0.3, 0.3)
    plot(b$Dk, b$b, type = "b", pch = 19, lwd = 2, col = "#1b9e77", ylim = yl,
         xlim = c(0, max(b$Dk) * 1.05),
         xlab = "Cumulative events", ylab = "Z statistic (positive favours treatment)",
         main = if (r$K > 1) "Group sequential boundaries" else "Fixed design: single analysis")
    text(b$Dk, b$b, sprintf("%.2f", b$b), pos = 3, col = "#1b9e77")
    if (length(fin_a)) {
      ka <- which(!is.na(b$a))
      lines(c(b$Dk[ka], b$Dk[r$K]), c(b$a[ka], b$b[r$K]), type = "b", pch = 17, lwd = 2, col = "#d95f02")
      text(b$Dk[ka], b$a[ka], sprintf("%.2f", b$a[ka]), pos = 1, col = "#d95f02")
    }
    abline(h = 0, col = "grey70")
    legend("topright", c("Efficacy", if (length(fin_a)) "Futility (non-binding)"),
           col = c("#1b9e77", if (length(fin_a)) "#d95f02"), pch = c(19, if (length(fin_a)) 17),
           lwd = 2, bty = "n")
  })

  output$hazards <- renderTable({
    r <- res(); hz <- r$hz
    unit <- if (input$tunit == "y") 12 else 1
    u <- if (input$tunit == "y") "y" else "m"
    lab <- sprintf("(%g, %g] %s", hz$start / unit, hz$end / unit, u)
    lab[nrow(hz)] <- sprintf("(%g %s, +)", hz$start[nrow(hz)] / unit, u)
    data.frame(Interval = lab,
               `Hazard / month` = sprintf("%.4f", hz$hazard),
               `Hazard / year` = sprintf("%.4f", hz$hazard * 12),
               check.names = FALSE)
  }, striped = TRUE, bordered = TRUE)

  output$p_surv <- renderPlot({
    r <- res(); si <- r$si
    unit <- if (input$tunit == "y") 12 else 1
    H <- cumhaz_fun(r$hz)
    tmax <- max(si$t_m) * 1.4
    tt <- seq(0, tmax, length.out = 600)
    plot(tt / unit, exp(-H(tt)), type = "l", lwd = 2, col = "#2c7fb8", ylim = c(0, 1),
         xlab = if (unit == 12) "Time (years)" else "Time (months)", ylab = "Survival probability",
         main = "Control (input) and treatment (PH) survival")
    lines(tt / unit, exp(-r$HR * H(tt)), lwd = 2, col = "#d95f0e")
    points(si$t, si$s, pch = 19, cex = 1.4, col = "#2c7fb8")
    text(si$t, si$s, sprintf("S(%g)=%.2f", si$t, si$s), pos = 4, cex = 0.85)
    abline(v = si$t, lty = 3, col = "grey60")
    legend("topright", c("Control", sprintf("Treatment (HR = %.2f)", r$HR)),
           col = c("#2c7fb8", "#d95f0e"), lwd = 2, bty = "n")
  })

  output$p_enroll <- renderPlot({
    r <- res()
    tt <- seq(0, r$Tm * 1.15, length.out = 250)
    enr <- sapply(tt, function(x) n_enrolled(min(x, r$A), r$rates))
    evs <- sapply(tt, function(x) r$totE(r$A, x))
    plot(tt, enr, type = "l", lwd = 2, col = "#2c7fb8", ylim = c(0, max(enr) * 1.05),
         xlab = "Calendar time from study start (months)", ylab = "Count",
         main = "Expected cumulative enrollment and events")
    lines(tt, evs, lwd = 2, col = "#d95f0e")
    abline(h = r$Dceil, lty = 2, col = "#d95f0e")
    abline(v = c(r$A, r$Tm), lty = 3, col = "grey40")
    mtext(c("end of accrual", "final"), side = 3, at = c(r$A, r$Tm), line = 0.1, cex = 0.8)
    if (r$K > 1) {
      b <- r$bounds[-r$K, ]
      segments(b$Tk, 0, b$Tk, b$Dk, lty = 2, col = "#7570b3")
      points(b$Tk, b$Dk, pch = 19, col = "#7570b3")
      text(b$Tk, b$Dk, paste0("IA", b$k), pos = 2, col = "#7570b3", cex = 0.9)
    }
    legend("topleft", c("Enrolled", "Expected events", "Required events"),
           col = c("#2c7fb8", "#d95f0e", "#d95f0e"), lwd = c(2, 2, 1), lty = c(1, 1, 2), bty = "n")
  })

  output$p_power <- renderPlot({
    r <- res()
    # vary accrual duration (and hence N); keep the min. follow-up (mode 1) or study duration (mode 2) design rule
    As <- seq(r$A * 0.3, r$A * 2, length.out = 60)
    pts <- t(sapply(As, function(A) {
      Tm <- if (r$mode == "accrual") A + r$minfu else max(r$Tm, A)
      E <- r$totE(A, Tm)
      c(N = n_enrolled(A, r$rates), pow = gs_power_at(r, E))
    }))
    plot(pts[, "N"], pts[, "pow"], type = "l", lwd = 2, col = "#2c7fb8", ylim = c(0, 1),
         xlab = "Total sample size N", ylab = "Power",
         main = if (r$mode == "accrual") sprintf("Power vs N (min. follow-up fixed at %g months)", r$minfu)
                else sprintf("Power vs N (analysis at month %.1f)", r$Tm))
    abline(h = r$power, lty = 2, col = "grey40"); abline(v = r$N, lty = 2, col = "grey40")
    points(r$N, gs_power_at(r, r$totE(r$A, r$Tm)), pch = 19, col = "#d95f0e", cex = 1.4)
  })

  output$p_rates <- renderPlot({
    r <- res()
    xmax <- max(30, r$A * 1.1)
    br <- c(0, 6, 12, 18, 24, xmax)
    plot(NA, xlim = c(0, xmax), ylim = c(0, max(r$rates) * 1.15 + 1e-9),
         xlab = "Calendar time (months)", ylab = "Patients / month", main = "Accrual rate profile")
    rect(br[-6], 0, br[-1], r$rates, col = "#a6bddb", border = "white")
    rect(0, 0, r$A, max(r$rates) * 1.15, col = NA, border = "#d95f0e", lty = 2)
    text(r$A, max(r$rates) * 1.1, sprintf("accrual ends: %.1f m", r$A), pos = 2, col = "#d95f0e")
  })
}

`%||%` <- function(a, b) if (is.null(a)) b else a

shinyApp(ui, server)
