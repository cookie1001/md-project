library(readr); library(dplyr); library(ggplot2); library(tidyr); library(viridis); library(mgcv); library(ggnewscale)
setwd("C:/Users/User/OneDrive/!!!!!uni/Y2Sem2/Topics In Computer Science/R-analysis")

# ---------------------------------------------------------------- data
p  <- read_csv("gp_export/full_profiles.csv")
e  <- read_csv("gp_export/evals_scored.csv")     # theta under rev4 + GP fit
ev <- read_csv("evals_pf6.csv")                  # raw observables per evaluation
ev2 <- ev |> mutate(f_ec = cn_ec / (cn_ec + cn_dmc))

noise <- 0.3                                     # seed-replicate spread at the optimum

# ---------------------------------------------------------------- highlighted points (final + charge test)
# labels as they appear in the CSVs -> legend text
hl_labels <- c(r9_m3 = "final", q078 = "charge")          # internal keys (put your fixed q078 label here)
hl_shapes <- c(final = 23, charge = 24)
hl_fills  <- c(final = "#e63946", charge = "#ffb703")
hl_text   <- c(final  = expression(bold(x)^"*"),            # x*  : final parameter set
               charge = expression(bold(x)[M]))             # x_M : charge test (q = 0.78)

highlight <- function(d) {
  k <- d |> filter(label %in% names(hl_labels)) |> mutate(pt = factor(hl_labels[label], levels = c("final", "charge")))
  list(new_scale_fill(),
       geom_point(data = k, aes(shape = pt), fill = "white", colour = "white", size = 3.0, stroke = 1.0, show.legend = FALSE),
       geom_point(data = k, aes(shape = pt, fill = pt), colour = "grey10", size = 2.1, stroke = 0.35),
       scale_shape_manual(values = hl_shapes, labels = hl_text, name = NULL),
       scale_fill_manual(values = hl_fills, labels = hl_text, name = NULL))
}
# ordinary evaluations on maps: small white dots with a dark edge, never the same colour as the background
run_pts <- function(d) geom_point(data = d, shape = 21, fill = "white", colour = "grey15", size = 1.4, stroke = 0.35)

# ---------------------------------------------------------------- 1. best-achievable theta per parameter
band <- p |> group_by(param) |> filter(min_theta <= min(min_theta) + noise) |>
  summarise(lo = min(x), hi = max(x), best_x = x[which.min(min_theta)], best = min(min_theta))
print(band)                                      # predicted optimal band per parameter

ggplot(p, aes(x, min_theta)) +
  geom_rect(data = band, aes(xmin = lo, xmax = hi, ymin = 0, ymax = Inf), inherit.aes = FALSE,
            fill = "steelblue", alpha = 0.15) +
  geom_line() +
  geom_hline(yintercept = 1, linetype = 3) +
  facet_wrap(~param, scales = "free_x") + scale_y_log10() +
  labs(x = NULL, y = expression(best~achievable~theta),
       caption = "Shaded: within 0.3 (run-to-run noise) of the best; dotted: theta = 1 (all targets within tolerance)") +
  theme_bw()

# ---------------------------------------------------------------- 2. near-optimal region, charge x anion-solvent scale
g <- read_csv("gp_export/full_q_scale__sigma_an_solv_scale.csv")
ggplot(g, aes(q_scale, sigma_an_solv_scale)) +
  geom_raster(aes(fill = min_theta <= min(min_theta) + noise)) +
  geom_contour(aes(z = min_theta), breaks = 1, colour = "black", linetype = 3) +
  scale_fill_manual(values = c(`FALSE` = "grey92", `TRUE` = "steelblue"), name = "near-optimal") +
  run_pts(e) +
  highlight(e) +
  labs(x = "Ion charge scale", y = "Anion–solvent σ scale") + theme_bw()

# ---------------------------------------------------------------- 3. model-free trade-offs with target bands
ggplot(ev2, aes(q_scale, density, colour = sigma_an_solv_scale)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.289*(1-0.005), ymax = 1.289*(1+0.005), alpha = 0.15) +
  geom_point(size = 1.8, alpha = 0.85) + highlight(ev2) +
  scale_colour_viridis_c(name = "anion–solvent\nσ scale") + labs(x = "Ion charge scale", y = "Density (g/cm³)") + theme_bw()

ggplot(ev2, aes(q_scale, cn_anion, colour = sigma_li_fp)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.15, ymax = 0.5, alpha = 0.15) +
  geom_hline(yintercept = 0.27, linetype = 2) +
  geom_point(size = 1.8, alpha = 0.85) + highlight(ev2) +
  scale_colour_viridis_c(name = "Li–F σ (Å)") + labs(x = "Ion charge scale", y = "Anions per Li (CN)") + theme_bw()

ggplot(ev2, aes(sigma_li_odmc - sigma_li_oec, f_ec, colour = q_scale)) +
  geom_hline(yintercept = 0.7037, linetype = 2) + geom_point(size = 1.8, alpha = 0.85) + highlight(ev2) +
  scale_colour_viridis_c(name = "charge\nscale") +
  labs(x = "σ Li–O(DMC) − σ Li–O(EC)  (Å)", y = "EC fraction of Li shell") + theme_bw()

# ---------------------------------------------------------------- 4. BO progress (q078 shown but not part of the BO's running best)
e2 <- e |> arrange(eval_id) |>
  mutate(best = cummin(ifelse(label == "q078", Inf, theta_now)))
ggplot(e2, aes(eval_id, theta_now)) + geom_point(aes(colour = factor(round)), size = 1.8, alpha = 0.85) +
  geom_step(aes(y = best)) + geom_hline(yintercept = 1, linetype = 3) + scale_y_log10() +
  highlight(e2) +
  labs(x = "Evaluation", y = "θ (rev4 objective)", colour = "Round") + theme_bw()

# ---------------------------------------------------------------- 5. surrogate fit: GP prediction against observed theta
ggplot(e, aes(theta_now, gp_mean)) + geom_abline(linetype = 2) + geom_point(aes(colour = factor(round)), size = 1.8, alpha = 0.85) +
  highlight(e) +
  scale_x_log10() + scale_y_log10() + labs(x = "Observed θ", y = "GP fit", colour = "Round") + theme_bw()

# ---------------------------------------------------------------- 6. GP best-achievable theta over every parameter pair
f <- list.files("gp_export", pattern = "^full_.*__.*\\.csv$", full.names = TRUE)
plot_pair <- function(file) {
  g <- read_csv(file, show_col_types = FALSE); ab <- names(g)[1:2]
  ggplot(g, aes(.data[[ab[1]]], .data[[ab[2]]])) +
    geom_raster(aes(fill = min_theta), interpolate = TRUE) +
    scale_fill_viridis_c(trans = "log10", option = "magma", direction = -1, name = "best θ") +
    geom_contour(aes(z = min_theta), breaks = c(0.3, 1, 3), colour = "white", linewidth = 0.3) +
    run_pts(e) +
    highlight(e) +
    coord_cartesian(expand = FALSE) + theme_bw()
}
for (x in f) print(plot_pair(x))

# ---------------------------------------------------------------- 7. smoothed observables with target tolerance
targets <- list(
  density  = c(1.289 * (1 - 0.005), 1.289 * (1 + 0.005)),   # ±0.5%
  cn_anion = c(0.15, 0.50),                                   # literature window
  f_ec     = c(0.7037 * (1 - 0.045), 0.7037 * (1 + 0.045)))   # ±4.5%

lab <- c(q_scale = "Ion charge scale", sigma_an_solv_scale = "Anion–solvent σ scale",
         sigma_li_fp = "σ Li–F (Å)", sigma_li_oec = "σ Li–O(EC) (Å)", sigma_li_odmc = "σ Li–O(DMC) (Å)",
         density = "Density (g cm⁻³)", cn_anion = "Anions per Li⁺", f_ec = "EC fraction of shell")

pred_grid <- function(y, a, b, n = 100) {
  fit  <- gam(reformulate(sprintf("te(%s, %s, k = 5)", a, b), y), data = ev2)
  grid <- expand_grid(!!a := seq(min(ev2[[a]]), max(ev2[[a]]), length = n),
                      !!b := seq(min(ev2[[b]]), max(ev2[[b]]), length = n))
  grid$pred <- as.numeric(predict(fit, grid)); grid
}

report_theme <- theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), legend.key.height = unit(0.8, "cm"), legend.key.width = unit(0.25, "cm"),
        legend.title = element_text(size = 8), panel.border = element_rect(fill = NA, colour = "grey70", linewidth = 0.3))

band_map <- function(y, a = "q_scale", b = "sigma_an_solv_scale") {
  g  <- pred_grid(y, a, b, n = 200); tb <- targets[[y]]
  ggplot(g, aes(.data[[a]], .data[[b]])) +
    geom_raster(aes(fill = pred), interpolate = TRUE) +
    scale_fill_viridis_c(name = lab[[y]]) +
    new_scale_fill() +                                                                   # separate fill scale for the mask
    geom_contour_filled(aes(z = pred), breaks = c(-Inf, tb[1], tb[2], Inf), alpha = 0.6, show.legend = FALSE) +
    scale_fill_manual(values = c("white", NA, "white"), na.value = NA, drop = FALSE) +
    geom_contour(aes(z = pred), colour = "white", linewidth = 0.25, alpha = 0.6, bins = 8) +
    geom_contour(aes(z = pred), breaks = tb, colour = "grey15", linewidth = 0.4) +
    run_pts(ev2) +
    highlight(ev2) +
    scale_x_continuous(lab[[a]], expand = c(0, 0)) + scale_y_continuous(lab[[b]], expand = c(0, 0)) +
    report_theme
}
band_map("density")
band_map("cn_anion", b = "sigma_li_fp")
band_map("f_ec", a = "sigma_li_oec", b = "sigma_li_odmc")

# ---------------------------------------------------------------- 8. where all three targets are met at once
feasible_map <- function(a = "q_scale", b = "sigma_an_solv_scale") {
  gs <- lapply(names(targets), function(y) {
    g <- pred_grid(y, a, b); tb <- targets[[y]]
    transmute(g, .data[[a]], .data[[b]], ok = pred >= tb[1] & pred <= tb[2], y = y)
  })
  n_ok <- bind_rows(gs) |> group_by(.data[[a]], .data[[b]]) |> summarise(n = sum(ok), .groups = "drop")
  ggplot(n_ok, aes(.data[[a]], .data[[b]])) +
    geom_raster(aes(fill = factor(n))) +
    scale_fill_manual(values = c(`0` = "grey95", `1` = "#c6dbef", `2` = "#6baed6", `3` = "#08519c"),
                      name = "targets met") +
    run_pts(ev2) +
    highlight(ev2) +
    scale_x_continuous(lab[[a]], expand = c(0, 0)) + scale_y_continuous(lab[[b]], expand = c(0, 0)) +
    report_theme
}
feasible_map()                                    # charge × anion–solvent scale
feasible_map(b = "sigma_li_fp")                   # charge × Li–F radius



params <- c("q_scale", "sigma_li_oec", "sigma_li_odmc", "sigma_li_fp", "sigma_an_solv_scale")
pairs  <- combn(params, 2, simplify = FALSE)             # all 10 pairs

# GP best-achievable theta, every pair (needs export_gp.py run with --full)
pdf("maps_best_theta.pdf", width = 4.2, height = 3.2)
for (x in f) print(plot_pair(x))
dev.off()                                                   # close the pdf left open by the error
par_pairs <- combn(c("q_scale", "sigma_li_oec", "sigma_li_odmc", "sigma_li_fp", "sigma_an_solv_scale"), 2, simplify = FALSE)
for (y in names(targets)) {
  pdf(sprintf("maps_%s.pdf", y), width = 4.2, height = 3.2)
  for (pr in par_pairs) print(band_map(y, a = pr[1], b = pr[2]))
  dev.off()
}

dir.create("maps", showWarnings = FALSE)

# GP best-achievable theta, one file per pair
for (x in f) {
  nm <- sub("^full_(.*)\\.csv$", "\\1", basename(x))
  ggsave(file.path("maps", sprintf("best_theta__%s.pdf", nm)), plot_pair(x), width = 4.2, height = 3.2)
}

# each target with its tolerance band, one file per pair
for (y in names(targets)) for (pr in par_pairs) {
  ggsave(file.path("maps", sprintf("%s__%s__%s.pdf", y, pr[1], pr[2])),
         band_map(y, a = pr[1], b = pr[2]), width = 4.2, height = 3.2)
}