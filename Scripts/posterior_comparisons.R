library(qs2)
library(here)
library(dplyr)
library(tidyr)
library(stringr)

abc31 <- qs_read(here("Data/Validation/abc_round3a.qs2"))
abc31$adj.values |>
  as.data.frame() |>
  select(starts_with("beta")) |>
  pivot_longer(everything(), names_to = "Parameter", values_to = "Value") |>
  mutate(
    season = if_else(str_detect(Parameter, "summer"), "summer", "winter")
  ) |>
  t.test(formula = Value ~ season, data = _)
abc31$adj.values |>
  as.data.frame() |>
  select(starts_with("beta")) |>
  pivot_longer(everything(), names_to = "Parameter", values_to = "Value") |>
  mutate(compartment = if_else(str_detect(Parameter, "S"), "S", "R")) |>
  t.test(formula = Value ~ compartment, data = _) |>
  identity()
abc31$adj.values |>
  as.data.frame() |>
  select(matches("^mortality.*[RS]", ignore.case = FALSE)) |>
  pivot_longer(everything(), names_to = "Parameter", values_to = "Value") |>
  mutate(
    season = if_else(str_detect(Parameter, "summer"), "summer", "winter")
  ) |>
  t.test(formula = Value ~ season, data = _) |>
  identity()
abc31$adj.values |>
  as.data.frame() |>
  select(matches("^mortality.*I", ignore.case = FALSE)) |>
  pivot_longer(everything(), names_to = "Parameter", values_to = "Value") |>
  mutate(
    season = if_else(str_detect(Parameter, "summer"), "summer", "winter")
  ) |>
  t.test(formula = Value ~ season, data = _) |>
  identity()
apply(abc31$adj.values, 2, quantile, probs = c(0.025, 0.975))
