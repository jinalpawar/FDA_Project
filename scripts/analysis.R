library(tidyverse)
library(Matrix)
library(grpreg)
library(fda)
require(withr)
library(fda)
library(ggplot2)
library(gridExtra)
library(data.table)
source('scripts/varselect.R')

load("data/ca_weather.RData")
set.seed(123)

print(head(ca_weather_df))

# Number of unique observations
N <- length(unique(ca_weather_df$station))

# dependent function
y <- ca_weather_df$log10precip

#### PART ONE: DATA EXPLORATION ####

# Choosing some individuals to visualize at random
sample_ids <- withr::with_seed(1234, sample(ca_weather_df$station, 5))

# Choosing some colors
sample_colors <- c("#4477AA", "#EE6677", "#228833", "#CCBB44", "#AA3377")

# Adding a color and an alpha column
ca_weather_plot <- ca_weather_df |>
  mutate(
    color = as_factor(if_else(station %in% sample_ids, station, "Other"))
  )

ggplot(
  data = ca_weather_plot,
  mapping = aes(x = day, y = Temperature.C, col = color)
) +
  geom_line(aes(alpha = color), linewidth = 1) +
  scale_color_manual(
    values = setNames(
      c("gray", sample_colors),
      c("Other", as.character(sample_ids))
    )
  ) +
  scale_alpha_manual(
    values = setNames(
      c(0.7, rep(1, 5)),
      c("Other", as.character(sample_ids))
    )
  ) +
  xlab("Day") +
  ylab("Average Temperature") +
  ggtitle("(A)")

ggplot(
  data = ca_weather_plot,
  mapping = aes(x = day, y = log10precip, col = color)
) +
  geom_line(aes(alpha = color), linewidth = 1) +
  scale_color_manual(
    values = setNames(
      c("gray", sample_colors),
      c("Other", as.character(sample_ids))
    )
  ) +
  scale_alpha_manual(
    values = setNames(
      c(0.7, rep(1, 5)),
      c("Other", as.character(sample_ids))
    )
  ) +
  xlab("Day") +
  ylab("log10precip") +
  ggtitle("(B)")


# Preprocessing data
ca_weather_processed <- ca_weather_df |>
  dplyr::select(!c(log10precip)) |>    # remove Y from preprocessing
  relocate(station, day) |>
  rename(id = station, time = day) |>
  mutate(
    id = as.integer(factor(id)),
    time = as.numeric(time)
  ) |>
  arrange(id, time) |>
  as.data.frame() |>
  preprocess()

#### PART TWO: CHOOSING AMONGST PSEUDO & REAL COVARIATES ###

# Adding 15 simulated covariates
ca_weather_processed_c1 <- copy(ca_weather_processed) 
p=15
A<-matrix(0,N,p)
B<-matrix(0,N,p)

for(i in 1:N) {
  for(j in 1:p) {
    A[i,j]<-rnorm(1,0,2)
  }
}

for(i in 1:N) {
  for(j in 1:p) {
    B[i,j]<-rnorm(1,0,2)
  }
}

add_pseudocovariates <- function(i,j,t){
  A[i,j] * sqrt(2) * sin(pi*j*t/200) + B[i,j] * sqrt(2) * cos(pi*j*t/200)
}

for(i in 1:nrow(ca_weather_processed_c1))
  for(j in 5:19) {{
    ca_weather_processed_c1[i,j]<- add_pseudocovariates(ca_weather_processed_c1$id[i], (j-4),ca_weather_processed_c1$Temperature.C[i])
  }}


covs1 <- ca_weather_processed_c1 |>
  dplyr::select(!c(Precipitation.mm))

selection1 <- FLCM.select(
  y,
  covs1
)

print("Amongst Uncorrelated Pseudocovariates:")
print(selection1$selected)

#### PART THREE: CORRELATED COVARIATES
ca_weather_processed_c2 <- copy(ca_weather_processed) 
rho <- 0.9

add_corr_pseudocovariates <- function(a,b,Z1){
  rnorm(1, rho*(Z1 - a)/b, 1 - rho^2)
  }

for(i in 1:nrow(ca_weather_processed))
  for(j in 5:19) {{
    ca_weather_processed_c2[i,j]<- add_corr_pseudocovariates(mean(ca_weather_processed_c2$Temperature.C), sd(ca_weather_processed_c2$Temperature.C),ca_weather_processed_c2$Temperature.C[i])
  }}

covs2 <- ca_weather_processed_c2 |>
  dplyr::select(!c(Precipitation.mm))

selection2 <- FLCM.select(
  y,
  covs2
)
print("Amongst Correlated Pseudocovariates:")
print(selection2$selected)

#### PART FOUR: DISPLAY RESULTS

extract_flcm_coefs <- function(
  out,
  mydata,
  method = c("scad", "mcp"),
  grid_length = 200,
  include_intercept = FALSE
) {
  method <- match.arg(method)
  est <- out$estimated

  gamma <- if (method == "scad") est$gamma2 else est$gamma3
  M <- if (method == "scad") est$Mscad else est$Mmcp

  nbasis <- est$bbasis$nbasis
  nbasisint <- est$bbasisint$nbasis
  rng <- est$bbasis$rangeval
  t_grid <- seq(rng[1], rng[2], length.out = grid_length)

  cov_names <- names(mydata)[-c(1, 2)]
  p <- length(cov_names)

  # Drop grpreg's leading intercept scalar so indices align with `group`
  coefs_no_scalar <- gamma[-1]

  # Basis matrices evaluated on t_grid
  phi_cov <- eval.basis(t_grid, est$bbasis) %*% M
  phi_int <- eval.basis(t_grid, est$bbasisint)

  out_list <- list()

  if (include_intercept) {
    b0_coef <- coefs_no_scalar[seq_len(nbasisint)]
    out_list[[1]] <- data.frame(
      time = t_grid,
      estimate = as.vector(phi_int %*% b0_coef),
      term = "Intercept (beta_0)",
      selected = any(b0_coef != 0),
      stringsAsFactors = FALSE
    )
  }

  offset <- nbasisint
  for (j in seq_len(p)) {
    idx <- offset + seq_len(nbasis)
    bj_coef <- coefs_no_scalar[idx]
    offset <- offset + nbasis

    out_list[[length(out_list) + 1]] <- data.frame(
      time = t_grid,
      estimate = as.vector(phi_cov %*% bj_coef),
      term = cov_names[j],
      selected = any(bj_coef != 0),
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, out_list)
}

# Extract curves (switch method = "mcp" for grMCP)
df_coefs_mcp <- extract_flcm_coefs(
  selection1,
  covs1,
  method = "mcp",
  include_intercept = FALSE
)

df_coefs_scad <- extract_flcm_coefs(
  selection1,
  covs1,
  method = "scad",
  include_intercept = FALSE
)

df_coefs_mcp_corr <- extract_flcm_coefs(
  selection2,
  covs2,
  method = "mcp",
  include_intercept = FALSE
)

df_coefs_scad_corr <- extract_flcm_coefs(
  selection2,
  covs2,
  method = "scad",
  include_intercept = FALSE
)

# Option A: Plot all covariate curves in facets
# ggplot(df_coefs, aes(x = time, y = estimate)) +
#   geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
#   geom_line(linewidth = 0.9, color = "#1f77b4") +
#   facet_wrap(~term, scales = "free_y") +
#   labs(
#     title = "Estimated Functional Coefficients (grSCAD)",
#     x = "Time",
#     y = expression(hat(beta)[j](t))
#   ) +
#   theme_minimal()

# Option B: Plot ONLY non-zero (selected) covariate curves
df_selected <- subset(df_coefs_mcp, selected)
p1 <- ggplot(df_selected, aes(x = time, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1, color = "#d62728") +
  facet_wrap(~term, scales = "free_y") +
  labs(
    title = "Selected Functional Coefficients (MCP)",
    x = "Time",
    y = expression(hat(beta)[j](t))
  ) +
  theme_minimal()

df_selected <- subset(df_coefs_scad, selected)
p2 <- ggplot(df_selected, aes(x = time, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1, color = "#d62728") +
  facet_wrap(~term, scales = "free_y") +
  labs(
    title = "Selected Functional Coefficients (grSCAD)",
    x = "Time",
    y = expression(hat(beta)[j](t))
  ) +
  theme_minimal()

df_selected <- subset(df_coefs_mcp_corr, selected)
p3 <- ggplot(df_selected, aes(x = time, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1, color = "#d62728") +
  facet_wrap(~term, scales = "free_y") +
  labs(
    title = "Selected Functional Coefficients
(MCP with corr. pseudocovariates)",
    x = "Time",
    y = expression(hat(beta)[j](t))
  ) +
  theme_minimal()

df_selected <- subset(df_coefs_scad_corr, selected)
p4 <- ggplot(df_selected, aes(x = time, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1, color = "#d62728") +
  facet_wrap(~term, scales = "free_y") +
  labs(
    title = "Selected Functional Coefficients 
(grSCAD with corr. pseudocovariates)",
    x = "Time",
    y = expression(hat(beta)[j](t))
  ) +
  theme_minimal()

gridExtra::grid.arrange(p1, p2, p3, p4, nrow=2)

ggsave("sim_p1.svg", plot = p1)
ggsave("sim_p2.svg", plot = p2)
ggsave("sim_p3.svg", plot = p3)
ggsave("sim_p4.svg", plot = p4)
