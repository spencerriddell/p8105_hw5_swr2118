P8105 Homework 5 — spencerriddell
================

- [Problem 1 — Birthday problem
  simulation](#problem-1--birthday-problem-simulation)
  - [Function and simulation](#function-and-simulation)
  - [Plot and comments](#plot-and-comments)
- [Problem 2 — Power for a one-sample
  t-test](#problem-2--power-for-a-one-sample-t-test)
  - [Simulation](#simulation)
  - [Power vs effect size](#power-vs-effect-size)
  - [Estimates overall and conditional on
    rejection](#estimates-overall-and-conditional-on-rejection)
- [Problem 3 — Homicides in large U.S.
  cities](#problem-3--homicides-in-large-us-cities)
  - [Load and describe raw data](#load-and-describe-raw-data)
  - [Create city_state and summarize totals and
    unsolved](#create-city_state-and-summarize-totals-and-unsolved)
  - [Baltimore, MD: estimate unsolved proportion and
    CI](#baltimore-md-estimate-unsolved-proportion-and-ci)
  - [prop.test for each city and tidy
    results](#proptest-for-each-city-and-tidy-results)
  - [Plot: estimated proportions and 95% CIs by
    city](#plot-estimated-proportions-and-95-cis-by-city)

``` r
library(tidyverse)
library(broom)
library(glue)
library(scales)
```

# Problem 1 — Birthday problem simulation

Suppose there are 365 equally likely birthdays (ignoring leap years). We
want the probability that at least two people share a birthday in a
group of size `n`.

## Function and simulation

``` r
# Returns TRUE if there is at least one shared birthday in a group of size n
shared_birthday <- function(n, days_in_year = 365) {
  bdays <- sample.int(days_in_year, size = n, replace = TRUE)
  any(duplicated(bdays))
}

# For a given n, estimate probability via Monte Carlo with 'reps' simulations
estimate_prob_shared <- function(n, reps = 10000L) {
  mean(replicate(reps, shared_birthday(n)))
}
```

``` r
group_sizes <- 2:50

p1_results <-
  tibble(group_size = group_sizes) |>
  mutate(prob_shared = map_dbl(group_size, estimate_prob_shared))

p1_results
```

    ## # A tibble: 49 × 2
    ##    group_size prob_shared
    ##         <int>       <dbl>
    ##  1          2      0.0022
    ##  2          3      0.0074
    ##  3          4      0.0133
    ##  4          5      0.0257
    ##  5          6      0.0381
    ##  6          7      0.0552
    ##  7          8      0.0723
    ##  8          9      0.0908
    ##  9         10      0.116 
    ## 10         11      0.146 
    ## # ℹ 39 more rows

## Plot and comments

``` r
ggplot(p1_results, aes(x = group_size, y = prob_shared)) +
  geom_line(color = "#2C7FB8", linewidth = 1) +
  geom_point(color = "#253494") +
  geom_hline(yintercept = 0.5, linetype = 2, color = "gray40") +
  annotate("text", x = 23, y = 0.52, label = "0.5 probability", hjust = 0, size = 4) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_x_continuous(breaks = seq(0, 50, by = 5)) +
  labs(
    x = "Group size (n)",
    y = "Probability of at least one shared birthday",
    title = "Birthday paradox: probability rises quickly with group size"
  ) +
  theme_minimal(base_size = 13)
```

<div class="figure" style="text-align: center">

<img src="Homework5_files/figure-gfm/p1-plot-1.png" alt="Estimated probability of ≥1 shared birthday vs group size (10,000 sims per n)" width="100%" />
<p class="caption">

Estimated probability of ≥1 shared birthday vs group size (10,000 sims
per n)
</p>

</div>

The probability increases rapidly with group size; it exceeds 50% near n
≈ 23, illustrating the classic “birthday paradox.”

# Problem 2 — Power for a one-sample t-test

## Simulation

``` r
simulate_t_experiment <- function(mu, n = 30, sigma = 5, reps = 5000L, alpha = 0.05) {
  # Simulate 'reps' datasets and run t.test against 0
  tibble(rep_id = seq_len(reps)) |>
    mutate(
      x = map(rep_id, ~ rnorm(n, mean = mu, sd = sigma)),
      t_out = map(x, ~ t.test(.x, mu = 0)),
      tidy = map(t_out, broom::tidy)
    ) |>
    select(rep_id, tidy) |>
    unnest(tidy) |>
    transmute(
      mu_true = mu,
      rep_id,
      mu_hat = estimate,          # sample mean
      p_value = p.value,
      reject = p_value < alpha
    )
}

mu_vals <- 0:6

p2_raw <-
  map_dfr(mu_vals, simulate_t_experiment)

p2_raw
```

    ## # A tibble: 35,000 × 5
    ##    mu_true rep_id  mu_hat p_value reject
    ##      <int>  <int>   <dbl>   <dbl> <lgl> 
    ##  1       0      1  0.642   0.600  FALSE 
    ##  2       0      2  1.21    0.153  FALSE 
    ##  3       0      3 -1.76    0.0560 FALSE 
    ##  4       0      4 -0.0233  0.981  FALSE 
    ##  5       0      5  0.394   0.637  FALSE 
    ##  6       0      6  0.615   0.478  FALSE 
    ##  7       0      7 -0.366   0.697  FALSE 
    ##  8       0      8  0.476   0.543  FALSE 
    ##  9       0      9  0.139   0.871  FALSE 
    ## 10       0     10  2.24    0.0265 TRUE  
    ## # ℹ 34,990 more rows

## Power vs effect size

``` r
p2_power <-
  p2_raw |>
  group_by(mu_true) |>
  summarise(power = mean(reject), .groups = "drop")

ggplot(p2_power, aes(x = mu_true, y = power)) +
  geom_line(color = "#1B9E77", linewidth = 1) +
  geom_point(size = 2, color = "#1B9E77") +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  scale_x_continuous(breaks = mu_vals) +
  labs(
    x = "True mean μ",
    y = "Power (Pr[reject H0])",
    title = "Power increases with effect size"
  ) +
  theme_minimal(base_size = 13)
```

<div class="figure" style="text-align: center">

<img src="Homework5_files/figure-gfm/p2-power-1.png" alt="Power (proportion of rejections) vs true mean μ" width="100%" />
<p class="caption">

Power (proportion of rejections) vs true mean μ
</p>

</div>

Power increases with effect size: larger deviations from 0 are more
likely to be detected at fixed n and σ.

## Estimates overall and conditional on rejection

``` r
p2_est_overall <-
  p2_raw |>
  group_by(mu_true) |>
  summarise(mu_hat_avg = mean(mu_hat), .groups = "drop")

p2_est_reject <-
  p2_raw |>
  filter(reject) |>
  group_by(mu_true) |>
  summarise(mu_hat_avg_reject = mean(mu_hat), .groups = "drop")

p2_estimates <- p2_est_overall |>
  left_join(p2_est_reject, by = "mu_true")

p2_estimates
```

    ## # A tibble: 7 × 3
    ##   mu_true mu_hat_avg mu_hat_avg_reject
    ##     <int>      <dbl>             <dbl>
    ## 1       0    -0.0125           -0.0808
    ## 2       1     1.00              2.26  
    ## 3       2     2.00              2.62  
    ## 4       3     3.00              3.19  
    ## 5       4     3.99              4.02  
    ## 6       5     5.01              5.01  
    ## 7       6     6.02              6.02

``` r
ggplot() +
  geom_line(
    data = p2_est_overall,
    aes(x = mu_true, y = mu_hat_avg, color = "Overall"),
    linewidth = 1
  ) +
  geom_point(
    data = p2_est_overall,
    aes(x = mu_true, y = mu_hat_avg, color = "Overall"),
    size = 2
  ) +
  geom_line(
    data = p2_est_reject,
    aes(x = mu_true, y = mu_hat_avg_reject, color = "Conditional on reject"),
    linewidth = 1
  ) +
  geom_point(
    data = p2_est_reject,
    aes(x = mu_true, y = mu_hat_avg_reject, color = "Conditional on reject"),
    size = 2
  ) +
  scale_color_manual(values = c("Overall" = "#7570B3", "Conditional on reject" = "#D95F02")) +
  scale_x_continuous(breaks = mu_vals) +
  labs(
    x = "True mean μ",
    y = "Average of μ̂",
    color = "",
    title = "Average estimates overall vs only among rejections"
  ) +
  theme_minimal(base_size = 13)
```

<img src="Homework5_files/figure-gfm/p2-est-plot-1.png" width="100%" style="display: block; margin: auto;" />

The overall average of μ̂ is approximately unbiased (near the true μ).

The conditional average among rejections is upwardly biased relative to
μ for small to moderate μ (the “winner’s curse” or selection bias): only
extreme samples tend to reject, inflating the conditional mean.

# Problem 3 — Homicides in large U.S. cities

Data source: Washington Post’s homicide data.

## Load and describe raw data

``` r
wp_url <- "https://raw.githubusercontent.com/washingtonpost/data-homicides/master/homicide-data.csv"
local_path <- "data/homicide-data.csv"

if (!file.exists(local_path)) {
  download.file(wp_url, destfile = local_path, mode = "wb", quiet = TRUE)
}

homicides_raw <- readr::read_csv(local_path, show_col_types = FALSE)
glimpse(homicides_raw)
```

    ## Rows: 52,179
    ## Columns: 12
    ## $ uid           <chr> "Alb-000001", "Alb-000002", "Alb-000003", "Alb-000004", …
    ## $ reported_date <dbl> 20100504, 20100216, 20100601, 20100101, 20100102, 201001…
    ## $ victim_last   <chr> "GARCIA", "MONTOYA", "SATTERFIELD", "MENDIOLA", "MULA", …
    ## $ victim_first  <chr> "JUAN", "CAMERON", "VIVIANA", "CARLOS", "VIVIAN", "GERAL…
    ## $ victim_race   <chr> "Hispanic", "Hispanic", "White", "Hispanic", "White", "W…
    ## $ victim_age    <chr> "78", "17", "15", "32", "72", "91", "52", "52", "56", "4…
    ## $ victim_sex    <chr> "Male", "Male", "Female", "Male", "Female", "Female", "M…
    ## $ city          <chr> "Albuquerque", "Albuquerque", "Albuquerque", "Albuquerqu…
    ## $ state         <chr> "NM", "NM", "NM", "NM", "NM", "NM", "NM", "NM", "NM", "N…
    ## $ lat           <dbl> 35.09579, 35.05681, 35.08609, 35.07849, 35.13036, 35.151…
    ## $ lon           <dbl> -106.5386, -106.7153, -106.6956, -106.5561, -106.5810, -…
    ## $ disposition   <chr> "Closed without arrest", "Closed by arrest", "Closed wit…

The variables in the dataset include identifiers, victim demographics,
incident location (`city`, `state`, `lat`, `lon`), dates, and
`disposition` indicating case status. The number of rows equals total
homicide incidents in the 50 cities covered by the dataset.

## Create city_state and summarize totals and unsolved

``` r
unsolved_levels <- c("Closed without arrest", "Open/No arrest")

homicides_by_city <-
  homicides_raw |>
  mutate(city_state = glue("{city}, {state}")) |>
  group_by(city_state) |>
  summarise(
    total = n(),
    unsolved = sum(disposition %in% unsolved_levels),
    .groups = "drop"
  ) |>
  arrange(desc(unsolved / total))

homicides_by_city
```

    ## # A tibble: 51 × 3
    ##    city_state         total unsolved
    ##    <glue>             <int>    <int>
    ##  1 Chicago, IL         5535     4073
    ##  2 New Orleans, LA     1434      930
    ##  3 Baltimore, MD       2827     1825
    ##  4 San Bernardino, CA   275      170
    ##  5 Buffalo, NY          521      319
    ##  6 Miami, FL            744      450
    ##  7 Stockton, CA         444      266
    ##  8 Detroit, MI         2519     1482
    ##  9 Phoenix, AZ          914      504
    ## 10 Denver, CO           312      169
    ## # ℹ 41 more rows

## Baltimore, MD: estimate unsolved proportion and CI

``` r
baltimore <- homicides_by_city |>
  filter(city_state == "Baltimore, MD") |>
  slice(1)

baltimore_test <- prop.test(x = baltimore$unsolved, n = baltimore$total)

baltimore_tidy <- broom::tidy(baltimore_test)

baltimore_tidy |>
  transmute(
    city_state = "Baltimore, MD",
    estimate = estimate, conf.low = conf.low, conf.high = conf.high
  )
```

    ## # A tibble: 1 × 4
    ##   city_state    estimate conf.low conf.high
    ##   <chr>            <dbl>    <dbl>     <dbl>
    ## 1 Baltimore, MD    0.646    0.628     0.663

The estimated proportion of unsolved homicides in Baltimore, MD is
64.6%, with a 95% CI of 62.8% to 66.3%.

## prop.test for each city and tidy results

``` r
city_prop_tests <-
  homicides_by_city |>
  mutate(
    test = map2(unsolved, total, ~ prop.test(.x, .y)),
    test_tidy = map(test, broom::tidy)
  ) |>
  select(city_state, total, unsolved, test_tidy) |>
  unnest(test_tidy) |>
  transmute(
    city_state,
    total,
    unsolved,
    estimate,
    conf.low,
    conf.high
  )

city_prop_tests
```

    ## # A tibble: 51 × 6
    ##    city_state         total unsolved estimate conf.low conf.high
    ##    <glue>             <int>    <int>    <dbl>    <dbl>     <dbl>
    ##  1 Chicago, IL         5535     4073    0.736    0.724     0.747
    ##  2 New Orleans, LA     1434      930    0.649    0.623     0.673
    ##  3 Baltimore, MD       2827     1825    0.646    0.628     0.663
    ##  4 San Bernardino, CA   275      170    0.618    0.558     0.675
    ##  5 Buffalo, NY          521      319    0.612    0.569     0.654
    ##  6 Miami, FL            744      450    0.605    0.569     0.640
    ##  7 Stockton, CA         444      266    0.599    0.552     0.645
    ##  8 Detroit, MI         2519     1482    0.588    0.569     0.608
    ##  9 Phoenix, AZ          914      504    0.551    0.518     0.584
    ## 10 Denver, CO           312      169    0.542    0.485     0.598
    ## # ℹ 41 more rows

## Plot: estimated proportions and 95% CIs by city

Cities are ordered by the estimated unsolved proportion.

``` r
city_prop_tests_ordered <-
  city_prop_tests |>
  mutate(city_state = fct_reorder(city_state, estimate))

ggplot(city_prop_tests_ordered, aes(x = estimate, y = city_state)) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0, color = "gray50") +
  geom_point(color = "#2C3E50", size = 2) +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(
    x = "Estimated proportion unsolved (with 95% CI)",
    y = "City",
    title = "Unsolved homicide proportions across large U.S. cities"
  ) +
  theme_minimal(base_size = 12)
```

<div class="figure" style="text-align: center">

<img src="Homework5_files/figure-gfm/p3-plot-1.png" alt="Estimated proportion of unsolved homicides by city with 95% CIs" width="100%" />
<p class="caption">

Estimated proportion of unsolved homicides by city with 95% CIs
</p>

</div>
