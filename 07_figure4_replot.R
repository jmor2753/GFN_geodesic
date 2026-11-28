source("replot_setup.R")
source("geodesic_functions_corrected.R")

LEE_WORKSPACE    <- "geodesic_revision_workspace_LeeData.RData"
FANSON_WORKSPACE <- "Fanson_geodesic_workspace.RData"

COMPARATOR       <- "area_between_geo_planar"
COMPARATOR_LABEL <- "Euclidean"
ERROR_BAR        <- "se"

LEE_CSV    <- "lee2008_drosophila.csv"
FANSON_CSV <- "Fansonetal2008AgeingCell-NoChoiceData.csv"

load_ws <- function(path) {
  if (!file.exists(path)) {
    message("Workspace not found: ", path,
            "\n  The background, peak region and centroids will be recomputed",
            " (needs the fields package; the peak region is random, so it",
            " will differ slightly from the accepted figure).")
    return(NULL)
  }
  env <- new.env()
  load(path, envir = env)
  env
}
get_ws <- function(env, name) {
  if (!is.null(env) && exists(name, envir = env, inherits = FALSE))
    get(name, envir = env, inherits = FALSE) else NULL
}

as_pc <- function(d) {
  d <- as.data.frame(d)
  if (all(c("PROT", "CARB") %in% names(d)))
    return(data.frame(PROT = as.numeric(d$PROT), CARB = as.numeric(d$CARB)))
  data.frame(PROT = as.numeric(d[[1]]), CARB = as.numeric(d[[2]]))
}

poly_centroid <- function(h) {
  x <- h$PROT; y <- h$CARB; j <- c(seq_along(x)[-1], 1L)
  cr <- x * y[j] - x[j] * y; A <- sum(cr) / 2
  data.frame(PROT = sum((x + x[j]) * cr) / (6 * A),
             CARB = sum((y + y[j]) * cr) / (6 * A))
}

tps_surface <- function(x, y, z, lambda) {
  if (!requireNamespace("fields", quietly = TRUE))
    stop("Install the fields package, or point the *_WORKSPACE settings ",
         "at the original workspaces.", call. = FALSE)
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  x <- x[ok]; y <- y[ok]; z <- z[ok]
  g <- expand.grid(CARB = seq(min(y), max(y), length.out = 150),
                   PROT = seq(min(x), max(x), length.out = 150))
  fit <- fields::Tps(cbind(x, y), z, lambda = lambda)
  g$tps <- as.numeric(predict(fit, cbind(g$PROT, g$CARB)))
  g <- g[in_hull(g$PROT, g$CARB, design_hull(x, y)), c("PROT", "CARB", "tps")]
  rownames(g) <- NULL
  g
}

study_data <- function(study) {
  if (study == "Lee") {
    lee <- read.csv(need(LEE_CSV), na.strings = c(".", "NA"))
    list(x = as.numeric(scale(lee$P_fixed)), y = as.numeric(scale(lee$C_fixed)),
         z = list(Lifespan = lee$lifespan, RR = lee$dailyeggs,
                  Lifetime = lee$lifetimeegg),
         mean_scale = FALSE, tps_lambda = 0.5)
  } else {
    fr <- read.csv(need(FANSON_CSV), stringsAsFactors = FALSE)
    ratios <- c("0:01" = 1, "1:00" = 0, "1:01" = 1/2, "1:02" = 2/3,
                "1:04" = 4/5, "1:08" = 8/9, "1:16" = 16/17)
    total <- fr$totaleaten * as.numeric(sub(" .*", "", fr$Food)) / 1000
    fr$Ceaten <- total * ratios[fr$Ratio]; fr$Peaten <- total - fr$Ceaten
    fr <- subset(fr, Ceaten >= 0 & Peaten >= 0)
    key <- interaction(fr$trial, fr$DietID, fr$replicate, fr$flyID, fr$Ratio,
                       fr$Food, drop = TRUE)
    fd <- do.call(rbind, lapply(split(fr, key), function(s)
      data.frame(lifespan = max(s$lifespan), eggs = sum(s$eggs),
                 P = sum(s$Peaten), C = sum(s$Ceaten))))
    z <- list(Lifespan = fd$lifespan, RR = fd$eggs / fd$lifespan,
              Lifetime = fd$eggs)
    list(x = as.numeric(scale(fd$P)), y = as.numeric(scale(fd$C)),
         z = lapply(z, scale_trait, method = "mean"),
         mean_scale = TRUE, tps_lambda = 0.15)
  }
}

WS_NAMES <- list(
  Lee = list(surface = "Leedt_Lifetimeeggsurface_fixed_scaled",
             hull = "hullLM_lifetimeegg_fixed",
             centroid = c(Lifetime = "lifetimeegg_centroid",
                          Lifespan = "Lifespan_centroid", RR = "RR_centroid")),
  Fanson = list(surface = "Fanson_lifetimeegg_surface",
                hull = "hull_fanson_lifetimeegg",
                centroid = c(Lifetime = "Fanson_lifetimeegg_centroid",
                             Lifespan = "Fanson_lifespan_centroid",
                             RR = "Fanson_dailyeggs_centroid")))

study_geometry <- function(study, ws_path, seed) {
  ref <- read.csv(need(file.path("paper_inputs", paste0(study, "_reference.csv"))))
  Q <- lapply(c(Lifespan = "Lifespan", RR = "RR", Lifetime = "Lifetime"), function(t)
    as.list(ref[ref$trait == t, c("i", "a", "b", "c", "d", "e")][1, ]))
  env <- load_ws(ws_path)
  nm  <- WS_NAMES[[study]]
  surface <- get_ws(env, nm$surface)
  hull    <- get_ws(env, nm$hull)
  cen     <- lapply(nm$centroid, function(n) get_ws(env, n))
  dat <- NULL
  if (is.null(surface)) {
    dat <- study_data(study)
    surface <- tps_surface(dat$x, dat$y, dat$z$Lifetime, dat$tps_lambda)
  }
  surface <- as.data.frame(surface)[, c("PROT", "CARB", "tps")]
  if (is.null(hull) || any(vapply(cen, is.null, logical(1)))) {
    if (is.null(dat)) dat <- study_data(study)
    set.seed(seed)
    design <- design_hull(dat$x, dat$y)
    peak_hull <- function(t) {
      pts <- peak_region(Q[[t]], design)
      h <- design_hull(pts$x, pts$y)
      data.frame(PROT = h$x, CARB = h$y)
    }
    hulls <- lapply(c(Lifetime = "Lifetime", Lifespan = "Lifespan", RR = "RR"), peak_hull)
    if (is.null(hull)) hull <- hulls$Lifetime
    for (t in names(cen)) if (is.null(cen[[t]])) cen[[t]] <- poly_centroid(hulls[[t]])
  }
  hull <- as_pc(hull)
  cen  <- lapply(cen, as_pc)
  pt <- function(t) c(cen[[t]]$PROT[1], cen[[t]]$CARB[1])
  geo <- lapply(c(Lifespan = "Lifespan", RR = "RR"), function(t)
    geodesic(Q$Lifetime, pt("Lifetime"), pt(t))$path)
  st  <- lapply(c(Lifespan = "Lifespan", RR = "RR"), function(t)
    straight_path(pt("Lifetime"), pt(t), 100))
  list(surface = surface, hull = hull, centroid = cen, geo = geo, straight = st)
}

map_theme <- theme_bw() +
  theme(panel.grid = element_blank(), aspect.ratio = 1.2,
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
        plot.subtitle = element_text(hjust = 0.5, size = 8),
        axis.text = element_text(size = 9, colour = "black"),
        axis.title = element_text(size = 12))

map_panel <- function(G, to, contour_breaks, title) {
  fill_to <- c(Lifespan = "steelblue2", RR = "firebrick2")[[to]]
  s <- G$surface
  contour <- if (is.null(contour_breaks))
    geom_contour(data = s, aes(x = PROT, y = CARB, z = tps), colour = "black",
                 linewidth = 0.08, inherit.aes = FALSE)
  else
    geom_contour(data = s, aes(x = PROT, y = CARB, z = tps), colour = "black",
                 breaks = contour_breaks, linewidth = 0.08, inherit.aes = FALSE)
  ggplot(s, aes(x = PROT, y = CARB, fill = tps)) +
    geom_tile(alpha = 0.9) +
    contour +
    scale_fill_distiller(palette = "Spectral", limits = range(s$tps)) +
    geom_polygon(data = G$hull, mapping = aes(x = PROT, y = CARB),
                 fill = "black", colour = "black", inherit.aes = FALSE,
                 alpha = 0.1, linewidth = 0.5) +
    geom_point(data = G$centroid$Lifetime, mapping = aes(x = PROT, y = CARB),
               pch = 21, fill = "orange", colour = "black",
               inherit.aes = FALSE, size = 3) +
    geom_point(data = G$centroid[[to]], mapping = aes(x = PROT, y = CARB),
               pch = 21, fill = fill_to, colour = "black",
               inherit.aes = FALSE, size = 3) +
    geom_path(data = G$geo[[to]], mapping = aes(x = x, y = y),
              colour = "indianred2", linewidth = 1, inherit.aes = FALSE) +
    geom_path(data = G$straight[[to]], mapping = aes(x = x, y = y),
              colour = "lightskyblue2", linetype = "dashed", linewidth = 0.7,
              inherit.aes = FALSE) +
    xlab("Protein intake (mg)") + ylab("Carbohydrate intake (mg)") +
    ggtitle(title, subtitle = "Landscape: Lifetime eggs") +
    map_theme
}

bar_values <- function(study) {
  f <- read.csv(need(file.path(RESULTS_DIR, study, "figure4_values.csv")))
  f <- f[f$measure %in% c("area_between_geo", COMPARATOR), ]
  f$Type <- factor(ifelse(f$measure == "area_between_geo", "Geodesic",
                          COMPARATOR_LABEL),
                   levels = c(COMPARATOR_LABEL, "Geodesic"))
  lab <- c("Lifespan-Lifetime" = "Lifespan\nvs\nLifetime eggs",
           "RR-Lifetime"       = "Lifetime eggs\nvs\nRepr. rate")
  if (!all(f$trait %in% names(lab)))
    stop("Unexpected trait labels in figure4_values.csv: ",
         paste(setdiff(unique(f$trait), names(lab)), collapse = ", "))
  f$Comparison <- factor(lab[f$trait], levels = unname(lab))
  f$avg <- f$mean
  f$err <- f[[ERROR_BAR]]
  f$study <- study
  f
}

bar_panel <- function(f) {
  ggplot(f, aes(x = Type, y = avg, fill = Type)) +
    facet_grid(~ Comparison) +
    geom_col(colour = "black", width = 0.9) +
    geom_errorbar(aes(ymin = avg - err, ymax = avg + err), width = 0.1) +
    ylab("Cost") + xlab("Type") +
    theme_linedraw() +
    theme(axis.text.y = element_text(size = 14),
          axis.text.x = element_text(size = 14, angle = 90, vjust = 0.5),
          axis.title  = element_text(size = 16),
          panel.grid  = element_blank(),
          legend.position = "none",
          aspect.ratio = 2,
          strip.background = element_rect(fill = "lavenderblush2"),
          strip.text = element_text(size = 13, colour = "black")) +
    scale_fill_manual("Type", values = setNames(c("lightskyblue2", "indianred2"),
                                                c(COMPARATOR_LABEL, "Geodesic")))
}

G_lee <- study_geometry("Lee",    LEE_WORKSPACE,    321908)
G_fan <- study_geometry("Fanson", FANSON_WORKSPACE, 321909)
b_lee <- bar_values("Lee")
b_fan <- bar_values("Fanson")

lee_m1 <- map_panel(G_lee, "Lifespan", seq(0, 100, by = 8), "Lifetime eggs vs Lifespan")
lee_m2 <- map_panel(G_lee, "RR",       seq(0, 100, by = 8), "Lifetime eggs vs Repr. rate")
fan_m1 <- map_panel(G_fan, "Lifespan", NULL, "Lifetime eggs vs Lifespan")
fan_m2 <- map_panel(G_fan, "RR",       NULL, "Lifetime eggs vs Repr. rate")
lee_b  <- bar_panel(b_lee)
fan_b  <- bar_panel(b_fan)

block_title <- function(tag, species) {
  wrap_elements(full = grid::grobTree(
    grid::textGrob(tag, x = 0.02, hjust = 0,
                   gp = grid::gpar(fontfamily = "serif", fontface = "italic", fontsize = 16)),
    grid::textGrob(species, x = 0.5,
                   gp = grid::gpar(fontface = "italic", fontsize = 12))))
}
lee_block <- block_title("(a)", "D. melanogaster") / (lee_m1 | lee_m2) / lee_b +
  plot_layout(heights = c(0.08, 1, 1.1))
fan_block <- block_title("(b)", "B. tryoni") / (fan_m1 | fan_m2) / fan_b +
  plot_layout(heights = c(0.08, 1, 1.1))
fig4 <- wrap_elements(full = lee_block) | wrap_elements(full = fan_block)

ggsave(file.path(FIG_DIR, "Figure4_NEW_combined.pdf"), fig4, width = 13, height = 9.5)
ggsave(file.path(FIG_DIR, "Figure4_NEW_combined.jpg"), fig4, width = 13, height = 9.5, dpi = 300)
ggsave(file.path(FIG_DIR, "Figure4_bars_Lee.pdf"),    lee_b, width = 4.5, height = 5)
ggsave(file.path(FIG_DIR, "Figure4_bars_Fanson.pdf"), fan_b, width = 4.5, height = 5)

vals <- rbind(b_lee, b_fan)[, c("study", "trait", "measure", "Type", "n",
                                "mean", "sd", "se")]
write.csv(vals, file.path(FIG_DIR, "Figure4_values_plotted.csv"), row.names = FALSE)
paths_out <- NULL
for (study in c("Lee", "Fanson")) {
  G <- if (study == "Lee") G_lee else G_fan
  for (t in names(G$geo))
    paths_out <- rbind(paths_out, data.frame(study = study, from = "Lifetime",
                                             to = t, x = G$geo[[t]]$x,
                                             y = G$geo[[t]]$y))
}
write.csv(paths_out, file.path(FIG_DIR, "Figure4_centroid_paths.csv"), row.names = FALSE)

cat("\nValues plotted in the Figure 4 bars (Lee divided by the trait mean):\n")
print(vals, row.names = FALSE, digits = 4)
cat("\nFold change, geodesic / comparator:\n")
fold <- do.call(rbind, lapply(split(vals, list(vals$study, vals$trait), drop = TRUE), function(d)
  data.frame(study = d$study[1], trait = d$trait[1],
             fold = d$mean[d$measure == "area_between_geo"] /
                    d$mean[d$measure == COMPARATOR])))
print(fold, row.names = FALSE, digits = 4)
