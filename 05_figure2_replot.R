source("replot_setup.R")

res   <- read.csv(need(file.path(RESULTS_DIR, "simulated",
                                 "simulated_landscapes_corrected.csv")))
paths <- readRDS(need(file.path(RESULTS_DIR, "simulated", "paths.rds")))
res   <- res[order(res$panel), ]

grid0 <- expand.grid(x = seq(0, 10, by = 0.05), y = seq(0, 10, by = 0.05))

landscape_panel <- function(r) {
  g <- grid0
  g$P <- r$a * g$x^2 + r$b * g$y^2 + r$c * g$x + r$d * g$y + r$e * g$x * g$y
  geo <- paths[paths$panel == r$panel, c("x", "y")]
  st  <- data.frame(x = seq(r$x0, r$x1, length.out = 100),
                    y = seq(r$y0, r$y1, length.out = 100))
  ggplot() +
    geom_tile(data = g, aes(x = x, y = y, fill = P), colour = NA) +
    geom_contour(data = g, aes(x = x, y = y, z = P), colour = "grey40",
                 linewidth = 0.2) +
    geom_path(data = geo, aes(x = x, y = y), colour = "red", linewidth = 0.7) +
    geom_path(data = st, aes(x = x, y = y), colour = "black",
              linetype = "dashed") +
    geom_point(data = data.frame(x = r$x0, y = r$y0), aes(x = x, y = y),
               colour = "white", size = 2) +
    geom_point(data = data.frame(x = r$x1, y = r$y1), aes(x = x, y = y),
               colour = "orange", size = 2) +
    scale_fill_viridis_c() +
    coord_equal() +
    theme_minimal() +
    theme(panel.grid = element_blank(), legend.position = "none")
}

panels <- lapply(seq_len(nrow(res)), function(k) landscape_panel(res[k, ]))
fig2 <- wrap_plots(panels, ncol = 8)

ggsave(file.path(FIG_DIR, "Figure2_Final_Geodesics.pdf"), fig2,
       width = 13, height = 10)
ggsave(file.path(FIG_DIR, "Figure2_Final_Geodesics.jpg"), fig2,
       width = 13, height = 10, dpi = 300)

cat("\nFigure 2 text values (mean, SD, SE):\n")
print(read.csv(need(file.path(RESULTS_DIR, "simulated", "summary.csv"))),
      row.names = FALSE, digits = 4)
cat("\nPaired signed-rank tests:\n")
print(read.csv(need(file.path(RESULTS_DIR, "simulated", "paired_tests.csv"))),
      row.names = FALSE, digits = 4)
