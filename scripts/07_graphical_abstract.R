library(ggplot2)
library(patchwork)

# 1. GGDSF Core Functions (Equations 8, 9, and 11 in the manuscript)
# PDF, see equation 9
dggdsf <- function(t, a, b, c, d) {
  z <- (t / a)^(b + d * t)
  g <- b + d * t + d * t * log(t / a)
  (exp(-z) * (t / a)^(c * (b + d * t)) * g) / (t * gamma(c))
}

# RF, see equation 8
rggdsf <- function(t, a, b, c, d) {
  z <- (t / a)^(b + d * t)
  pgamma(z, shape = c, lower.tail = FALSE)
}

# HRF, see equation 11
hggdsf <- function(t, a, b, c, d) {
  dggdsf(t, a, b, c, d) / rggdsf(t, a, b, c, d)
}

# Theme tailored for Elsevier (RESS) guidelines
theme_ress <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13, color = "#1B365D", hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "#4A5568", hjust = 0.5),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#E2E8F0", linewidth = 0.4),
    axis.title = element_text(face = "bold", size = 10.5, color = "#2D3748"),
    plot.background = element_rect(fill = "white", color = "#CBD5E0", linewidth = 0.8),
    plot.margin = margin(12, 12, 12, 12)
  )


# PANEL 1: Dynamic Shape Mechanism w(t) = b + dt
t1 <- seq(0, 5, length.out = 300)
df_p1 <- data.frame(
  t = rep(t1, 2),
  w = c(rep(1.2, length(t1)), 1.2 + 0.4 * t1),
  Model = factor(
    rep(c("Classical GGD: w(t) = b (Static)", "Proposed GGDSF: w(t) = b + dt (Dynamic)"), each = length(t1)),
    levels = c("Classical GGD: w(t) = b (Static)", "Proposed GGDSF: w(t) = b + dt (Dynamic)")
  )
)

p1 <- ggplot(df_p1, aes(x = t, y = w, color = Model, linetype = Model)) +
  geom_line(linewidth = 1.3) +
  scale_color_manual(values = c("#E53E3E", "#005A9C")) +
  scale_linetype_manual(values = c("dashed", "solid")) +
  annotate("label", x = 2.5, y = 2.95, 
           label = "4 Parameters: (a, b, c, d)\nAdmissibility: b >= a * d * exp(-2)", 
           fill = "#EBF8FF", color = "#1B365D", fontface = "bold", size = 3.5, label.padding = unit(0.4, "lines")) +
  labs(
    title = "1. Dynamic Shape Mechanism",
    subtitle = "Modeling accelerating cumulative damage",
    x = "Time t",
    y = "Shape Function w(t)"
  ) +
  ylim(0.15, 3.45) +
  theme_ress +
  theme(
    legend.position = c(0.50, 0.13),
    legend.title = element_blank(),
    legend.text = element_text(size = 9.5),
    legend.background = element_rect(fill = "white", color = "#E2E8F0", linewidth = 0.4)
  )


# PANEL 2: Multi-Phase Hazard Trajectories (Bathtub & W-shape from Figure 3)
t2 <- seq(0.05, 5.5, length.out = 400)
h_bathtub <- hggdsf(t2, a = 3.00, b = 0.30, c = 1.50, d = 0.40)
h_wshape  <- hggdsf(t2, a = 6.00, b = 0.38, c = 3.60, d = 0.45)
h_ggd     <- hggdsf(t2, a = 3.00, b = 0.45, c = 0.90, d = 0.00)

# Normalize hazard rates to [0, 1] to clearly compare curve shapes on a single panel
df_p2 <- data.frame(
  t = rep(t2, 3),
  h = c(h_bathtub / max(h_bathtub), h_wshape / max(h_wshape), h_ggd / max(h_ggd)),
  Shape = factor(
    rep(c("Flat-Bottomed Bathtub (GGDSF)", "W-Shaped / Start-up Shock (GGDSF)", "Monotonic DFR (Classical GGD)"), each = length(t2)),
    levels = c("Flat-Bottomed Bathtub (GGDSF)", "W-Shaped / Start-up Shock (GGDSF)", "Monotonic DFR (Classical GGD)")
  )
)

p2 <- ggplot(df_p2, aes(x = t, y = h, color = Shape, linetype = Shape)) +
  geom_line(linewidth = 1.3) +
  scale_color_manual(values = c("#005A9C", "#008080", "#E53E3E")) +
  scale_linetype_manual(values = c("solid", "dotdash", "dashed")) +
  labs(
    title = "2. Multi-Phase Hazard Trajectories",
    subtitle = "Captured with only 1 extra parameter (d)",
    x = "Time t",
    y = "Normalized Hazard Rate h(t)"
  ) +
  ylim(0, 1.05) +
  theme_ress +
  theme(
    legend.position = c(0.55, 0.80),
    legend.title = element_blank(),
    legend.text = element_text(size = 9.5),
    legend.background = element_rect(fill = alpha("white", 0.9), color = "#E2E8F0", linewidth = 0.4)
  )

# PANEL 3: Empirical Reliability Fit (Complete & Type-I Right-Censored Aarset Data)
aarset <- c(0.1, 0.2, 1, 1, 1, 1, 1, 2, 3, 6, 7, 11, 12, 18, 18, 18, 18, 18, 21, 32,
            36, 40, 45, 46, 47, 50, 55, 60, 63, 63, 67, 67, 67, 67, 72, 75, 79, 82,
            82, 83, 84, 84, 84, 85, 85, 85, 85, 85, 86, 86)

t3 <- seq(0.1, 90, length.out = 300)
# MLE parameters from Table 7 (Aarset Full and Aarset Censored at C = 75 weeks)
r_ggdsf_full <- rggdsf(t3, a = 83.2964, b = 1.5000, c = 0.3716, d = 0.0609)
r_ggdsf_cens <- rggdsf(t3, a = 98.9113, b = 4.8086, c = 0.1146, d = 0.0981)
r_ggd_full   <- rggdsf(t3, a = 97.5150, b = 10.0000, c = 0.0688, d = 0.0000)

df_p3_lines <- data.frame(
  t = rep(t3, 3),
  R = c(r_ggdsf_full, r_ggdsf_cens, r_ggd_full),
  Model = factor(
    rep(c("GGDSF Complete Fit (AIC = 446.1)",
          "GGDSF Type-I Censored Fit (C = 75w)",
          "Classical GGD Fit (AIC = 457.9)"), each = length(t3)),
    levels = c("GGDSF Complete Fit (AIC = 446.1)",
               "GGDSF Type-I Censored Fit (C = 75w)",
               "Classical GGD Fit (AIC = 457.9)")
  )
)

df_emp <- data.frame(
  t = sort(unique(aarset)),
  R = sapply(sort(unique(aarset)), function(x) mean(aarset > x))
)

p3 <- ggplot() +
  # Shaded region indicating Type-I right censoring beyond C = 75 weeks
  annotate("rect", xmin = 75, xmax = 96, ymin = 0, ymax = 1, fill = "#EDF2F7", alpha = 0.7) +
  geom_vline(xintercept = 75, linetype = "dotted", color = "#4A5568", linewidth = 0.9) +
  annotate("text", x = 76.5, y = 0.62, label = "Type-I\nCensoring\n(C = 75w,\n14 censored)", 
           hjust = 0, size = 2.7, fontface = "italic", color = "#2D3748") +
  geom_step(data = df_emp, aes(x = t, y = R), color = "black", linewidth = 0.75, alpha = 0.75) +
  geom_line(data = df_p3_lines, aes(x = t, y = R, color = Model, linetype = Model), linewidth = 1.25) +
  scale_color_manual(values = c("#005A9C", "#008080", "#E53E3E")) +
  scale_linetype_manual(values = c("solid", "dotdash", "dashed")) +
  annotate("label", x = 33, y = 0.18,
           label = "Aarset Data (n = 50, r = 36)\nComplete LRT: p = 0.0002\nCensored LRT: p = 0.0411",
           fill = "#F0FFF4", color = "#22543D", fontface = "bold", size = 3.2, label.padding = unit(0.35, "lines")) +
  labs(
    title = "3. Empirical Reliability Fit",
    subtitle = "Outperforms GGD across complete & censored data",
    x = "Lifetime t (weeks)",
    y = "Reliability Function R(t)"
  ) +
  theme_ress +
  theme(
    legend.position = c(0.58, 0.84),
    legend.title = element_blank(),
    legend.text = element_text(size = 8.8),
    legend.background = element_rect(fill = alpha("white", 0.92), color = "#E2E8F0", linewidth = 0.4)
  )

# Combine Panels and Export at 600 DPI (PNG & TIFF)
graphical_abstract <- (p1 | p2 | p3) +
  plot_annotation(
    title = "Generalized Gamma Distribution with Shape Function (GGDSF)",
    subtitle = "A Parsimonious Four-Parameter Model for Bathtub, W-Shaped, and Bimodal Failure Dynamics",
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, color = "#1A202C", hjust = 0.5),
      plot.subtitle = element_text(size = 12, color = "#4A5568", hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10)
    )
  )

ggsave("Graphical_Abstract_RESS.png", graphical_abstract, width = 13.5, height = 5.4, dpi = 600, bg = "white")
ggsave("Graphical_Abstract_RESS.tiff", graphical_abstract, width = 13.5, height = 5.4, dpi = 600, compression = "lzw", bg = "white")
