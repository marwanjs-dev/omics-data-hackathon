# Before vs after the `gain` batch correction (X_train only).
# Run from the project root (the folder that contains data/), e.g. source() it in Positron.
# Produces two plots in the Plots pane.

library(tidyverse)

blue <- "#257de0"; grey <- "#9c9c9c"; ink <- "#191919"; ink2 <- "#666666"
theme_set(theme_minimal(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  panel.grid.major.y = element_blank(),
                  panel.grid.major.x = element_line(colour = "#ececec", linewidth = 0.3),
                  axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
                  plot.title = element_text(colour = ink, face = "bold"),
                  plot.subtitle = element_text(colour = ink2), plot.title.position = "plot",
                  strip.text = element_text(colour = ink, face = "bold", hjust = 0)))

x_train    <- read_csv("data/X_train.csv.gz", show_col_types = FALSE)
meta_train <- read_csv("data/meta_train.csv", show_col_types = FALSE)
probes     <- grep("_at$", names(x_train), value = TRUE)

train <- meta_train |>
  inner_join(x_train, by = "sample_id") |>
  mutate(experiment = str_extract(sample_id, "^REP\\.A\\d+"))

qc_compound <- "BRD-K60230970"   # MG-132
qc  <- train |> filter(compound == qc_compound)
lib <- train |> filter(compound != qc_compound)

# Gain per experiment: median slope of the experiment's MG-132 wells on the consensus MG-132 signature
M    <- as.matrix(qc[, probes])
cons <- apply(M, 2, median)
qc$gain_before <- apply(M, 1, \(r) coef(lm(r ~ cons))[2])

exp_gain <- qc |>
  summarise(exp_gain = median(gain_before), .by = experiment) |>
  arrange(exp_gain)
exp_levels <- exp_gain$experiment

correct_gain <- function(X, experiment) X / exp_gain$exp_gain[match(experiment, exp_gain$experiment)]

# ---- Plot 1: MG-132 wells, gain before vs after ---------------------------------------------
qc_long <- qc |>
  left_join(exp_gain, by = "experiment") |>
  mutate(gain_after = gain_before / exp_gain) |>
  select(sample_id, experiment, before = gain_before, after = gain_after) |>
  pivot_longer(c(before, after), names_to = "stage", values_to = "gain") |>
  mutate(stage = factor(stage, levels = c("before", "after"),
                        labels = c("Before correction", "After gain correction")),
         experiment = factor(experiment, levels = exp_levels))

qc_med <- qc_long |> summarise(gain = median(gain), .by = c(stage, experiment))

p1 <- ggplot(qc_long, aes(gain, experiment)) +
  geom_vline(xintercept = 1, colour = ink2, linetype = "dashed", linewidth = 0.3) +
  geom_point(colour = grey, size = 1.6, alpha = 0.6) +
  geom_point(data = qc_med, colour = blue, shape = "|", size = 6) +
  facet_wrap(~ stage) +
  coord_cartesian(xlim = c(0.6, 1.3)) +
  labs(title = "MG-132 control wells: experiments line up after gain correction",
       subtitle = "Each dot is one well; blue bar = experiment median. 1 = typical MG-132 strength. A few failed wells fall left of the axis",
       x = "gain (slope on the consensus MG-132 signature)", y = NULL)
print(p1)

# ---- Plot 2: library signatures, strength before vs after ------------------------------------
X_lib  <- as.matrix(lib[, probes])
X_corr <- correct_gain(X_lib, lib$experiment)

lib_strength <- tibble(experiment = factor(lib$experiment, levels = exp_levels),
                       before = sqrt(rowMeans(X_lib^2)),
                       after  = sqrt(rowMeans(X_corr^2)))

lib_long <- lib_strength |>
  mutate(id = row_number()) |>
  pivot_longer(c(before, after), names_to = "stage", values_to = "rms") |>
  mutate(stage = factor(stage, levels = c("before", "after")))

p2 <- ggplot(lib_long, aes(rms, experiment)) +
  geom_line(aes(group = id), colour = "#d9d9d9", linewidth = 0.3) +
  geom_point(aes(colour = stage), size = 1.3, alpha = 0.8) +
  scale_colour_manual(values = c(before = grey, after = blue),
                      labels = c("before correction", "after gain correction"), name = NULL) +
  scale_x_log10() +
  labs(title = "Library signatures in X_train: what the gain correction does to them",
       subtitle = "One linked pair per signature. Low-gain experiments (bottom) move right, high-gain ones (top) move left",
       x = "signature strength: RMS of z-scores over 978 probes (log scale)", y = NULL) +
  theme(legend.position = "top", legend.justification = "left")
print(p2)
