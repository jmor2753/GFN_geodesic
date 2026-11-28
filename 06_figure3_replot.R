source("replot_setup.R")
source("geodesic_functions_corrected.R")

Y_LAB    <- "Geodesic / Euclidean distance"
FILL_LAB <- "Geo / Euc"

sens  <- read.csv(need(file.path(RESULTS_DIR, "sensitivity",
                                 "sensitivity_corrected_results.csv")))
spath <- readRDS(need(file.path(RESULTS_DIR, "sensitivity", "paths.rds")))

topology_of <- function(A, B) {
  ifelse(A == 0 & B == 0, "Flat",
  ifelse(A < 0 & B < 0, "Dome",
  ifelse(A > 0 & B > 0, "Bowl",
  ifelse(A * B < 0, "Saddle", "One-dimensional curvature"))))
}

key <- interaction(sens$A, sens$B, sens$scenario, drop = TRUE)
sensitivity_summary <- do.call(rbind, lapply(split(sens, key), function(d)
  data.frame(A = d$A[1], B = d$B[1], scenario = d$scenario[1],
             n = nrow(d),
             ratio_mean = mean(d$ratio_geo_chord),
             ratio_sd   = if (nrow(d) > 1) sd(d$ratio_geo_chord) else 0,
             ratio_max  = max(d$ratio_geo_chord))))
rownames(sensitivity_summary) <- NULL
sensitivity_summary$topology <- topology_of(sensitivity_summary$A,
                                            sensitivity_summary$B)
write.csv(sensitivity_summary, file.path(FIG_DIR, "Figure3_values.csv"),
          row.names = FALSE)

xc <- 5; yc <- 5
example_landscapes <- data.frame(
  example = c("1D curvature", "Dome", "Bowl", "Saddle"),
  A = c(0.20, -0.20, 0.20, -0.20),
  B = c(0,    -0.20, 0.20,  0.20))
endpoint_scenarios <- data.frame(
  scenario = c("Close points", "Far points"),
  x0 = c(4.5, 2), y0 = c(4.5, 2), x1 = c(5.5, 8), y1 = c(5.5, 8))

g0 <- expand.grid(x = seq(0, 10, by = 0.05), y = seq(0, 10, by = 0.05))
example_surfaces <- do.call(rbind, lapply(seq_len(nrow(example_landscapes)), function(i) {
  A <- example_landscapes$A[i]; B <- example_landscapes$B[i]
  data.frame(g0, P = A * g0$x^2 + B * g0$y^2 - 2 * A * xc * g0$x - 2 * B * yc * g0$y,
             example = example_landscapes$example[i])
}))

example_paths <- do.call(rbind, lapply(seq_len(nrow(example_landscapes)), function(i) {
  A <- example_landscapes$A[i]; B <- example_landscapes$B[i]
  do.call(rbind, lapply(seq_len(nrow(endpoint_scenarios)), function(j) {
    sc <- endpoint_scenarios$scenario[j]
    p <- spath[abs(spath$A - A) < 1e-9 & abs(spath$B - B) < 1e-9 &
               spath$scenario == sc, c("x", "y")]
    if (nrow(p) == 0) {
      q <- list(i = 25 * (A + B), a = A, b = B, c = -10 * A, d = -10 * B, e = 0)
      p <- geodesic(q, c(endpoint_scenarios$x0[j], endpoint_scenarios$y0[j]),
                    c(endpoint_scenarios$x1[j], endpoint_scenarios$y1[j]))$path
    }
    data.frame(x = p$x, y = p$y, example = example_landscapes$example[i],
               scenario = sc)
  }))
}))
example_paths$scenario <- factor(example_paths$scenario,
                                 levels = c("Close points", "Far points"))

endpoint_points <- do.call(rbind, lapply(example_landscapes$example, function(ex)
  data.frame(scenario = rep(endpoint_scenarios$scenario, 2),
             point = rep(c("Initial", "Final"), each = 2),
             x = c(endpoint_scenarios$x0, endpoint_scenarios$x1),
             y = c(endpoint_scenarios$y0, endpoint_scenarios$y1),
             example = ex)))
endpoint_points$scenario <- factor(endpoint_points$scenario,
                                   levels = c("Close points", "Far points"))

panel_A <- ggplot() +
  geom_tile(data = example_surfaces, aes(x = x, y = y, fill = P), colour = NA) +
  geom_contour(data = example_surfaces, aes(x = x, y = y, z = P),
               colour = "grey40", linewidth = 0.15) +
  geom_path(data = example_paths, aes(x = x, y = y, colour = scenario),
            linewidth = 0.8, alpha = 1) +
  geom_point(data = endpoint_points, aes(x = x, y = y, colour = scenario),
             size = 2.5, alpha = 1) +
  facet_wrap(~ example, nrow = 1) +
  scale_colour_manual(values = c("Close points" = "royalblue2",
                                 "Far points" = "tomato2")) +
  scale_fill_viridis_c() +
  coord_equal() +
  labs(x = "Nutrient 1", y = "Nutrient 2", fill = "Performance",
       colour = "Endpoint scenario") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "gray90"),
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 13),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12),
        legend.position = "bottom")

s2 <- sensitivity_summary
s2$n_curved_dimensions <- (s2$A != 0) + (s2$B != 0)
s2$curvature_per_dimension <- ifelse(s2$n_curved_dimensions == 0, 0,
                                     (abs(s2$A) + abs(s2$B)) / pmax(s2$n_curved_dimensions, 1))
topology_levels <- c("One-dimensional curvature", "Dome", "Bowl", "Saddle")
flat <- s2[s2$A == 0 & s2$B == 0, ]
flat_expanded <- do.call(rbind, lapply(topology_levels, function(t) {
  if (nrow(flat) == 0) return(NULL)
  f <- flat; f$topology <- t; f
}))
plot_b <- rbind(s2[!(s2$A == 0 & s2$B == 0), ], flat_expanded)
plot_b$topology[plot_b$topology == "One-dimensional curvature"] <- "1D curvature"
plot_b$topology <- factor(plot_b$topology,
                          levels = c("1D curvature", "Bowl", "Dome", "Saddle"))
plot_b$scenario <- factor(plot_b$scenario, levels = c("Close points", "Far points"))
plot_b <- plot_b[order(plot_b$topology, plot_b$scenario,
                       plot_b$curvature_per_dimension), ]

panel_sensitivity_line <- ggplot(plot_b, aes(x = curvature_per_dimension,
                                             y = ratio_mean, colour = scenario,
                                             group = scenario)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4) +
  geom_point(size = 3, alpha = 0.9, pch = 18) +
  geom_line(linewidth = 0.7, alpha = 0.8) +
  geom_errorbar(aes(ymin = ratio_mean - ratio_sd, ymax = ratio_mean + ratio_sd),
                width = 0.005, linewidth = 0.3, alpha = 0.7) +
  facet_grid(~ topology) +
  scale_colour_manual(values = c("royalblue2", "tomato2")) +
  scale_x_continuous(breaks = c(0, 0.05, 0.10, 0.15, 0.20), limits = c(0, 0.20)) +
  labs(x = "Curvature magnitude per curved dimension", y = Y_LAB,
       colour = "Landscape topology", shape = "Landscape topology") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "gray90"),
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 13),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12),
        legend.position = "bottom", aspect.ratio = 1)

panel_C <- ggplot(sensitivity_summary,
                  aes(x = factor(A), y = factor(B), fill = ratio_mean)) +
  geom_tile(colour = "white") +
  facet_wrap(~ scenario) +
  scale_fill_viridis_c(name = FILL_LAB) +
  labs(x = "Curvature in nutrient 1 (A)", y = "Curvature in nutrient 2 (B)") +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "gray90"),
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 13),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12),
        legend.position = "bottom", aspect.ratio = 1)

fig3 <- (panel_A / panel_sensitivity_line / panel_C) +
  plot_annotation(tag_levels = list(c("(a)", "(b)", "(c)"))) &
  theme(plot.tag = element_text(family = "serif", face = "italic", size = 22))

ggsave(file.path(FIG_DIR, "Figure 3.pdf"), fig3, width = 9, height = 11.65)
ggsave(file.path(FIG_DIR, "Figure 3.png"), fig3, width = 9, height = 11.65, dpi = 300)

cat("\nLargest geodesic/chord ratio by scenario (text value):\n")
print(merge(aggregate(cbind(largest_mean = ratio_mean) ~ scenario, sensitivity_summary, max),
            aggregate(cbind(largest_single = ratio_max) ~ scenario, sensitivity_summary, max)),
      row.names = FALSE, digits = 6)
