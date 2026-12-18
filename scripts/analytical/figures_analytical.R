# Figure 2 and 3 for A Tabi: Information neutrality generates robust biological scaling in stochastic systems

rm(list=ls())
library(ggplot2)
library(cowplot)
library(dplyr)
source("~/Downloads/toolbox_scalinginfotheo.R")

size_colors <- scale_color_brewer(palette = "Spectral", name = expression(log[10](N)))
panel_theme <- theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "none",
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        aspect.ratio = 1, axis.title = element_text(size = 12))

# Figure 2 ------------------------------------------------------------------

# (a) KL divergence at fixed phi.
phi_fixed <- 1e-4
curves <- lapply(N_grid, function(N) kl_curve(N, alpha_grid, phi_fixed))
df_kl <- bind_rows(curves)
minima <- bind_rows(lapply(curves, attr, "minimum"))

p2a <- ggplot(df_kl, aes(alpha, D_KL, color = factor(log10(Nmax)))) +
  geom_line() +
  geom_point(data = minima, aes(alpha_min, D_KL_min),
             shape = 21, size = 2.5, fill = "white", color = "black") +
  size_colors + labs(x = expression(alpha), y = expression(D[KL](alpha,r))) +
  panel_theme

# (b) KL-selected valley and structural ridge.
fit <- structural_ridge(N_grid, phi_grid,
                        function(N, phi) kl_minimum(N, alpha_grid, phi))
valley <- fit$valley
ridge <- fit$ridge

p2b <- ggplot(valley, aes(phi, alpha_min, color = factor(log10(Nmax)))) +
  geom_line() +
  geom_point(data = ridge, color = "black", size = 2.5, shape = 21, fill = "white") +
  scale_x_log10() + size_colors +
  labs(x = expression(phi), y = expression(alpha[min])) + panel_theme

# (c) Energetic cost versus normalized collective variance.
# A point is dominated if another point for the same N has lower or equal
# f and higher or equal C, with at least one strict inequality.
tradeoff <- bind_rows(valley, ridge) %>%
  distinct(Nmax, phi, .keep_all = TRUE) %>%
  group_by(Nmax) %>%
  arrange(f, desc(C), .by_group = TRUE) %>%
  mutate(regime = if_else(vapply(seq_along(f), function(i) {
    any(f <= f[i] & C >= C[i] & (f < f[i] | C > C[i]))
  }, logical(1)), "Dominated", "Pareto front")) %>%
  ungroup()

# Include the ridge endpoint on both branches to join the curves.
tradeoff_plot <- bind_rows(tradeoff, mutate(ridge, regime = "Dominated")) %>%
  arrange(Nmax, phi)

p2c <- ggplot(tradeoff_plot, aes(f, C, color = factor(log10(Nmax)))) +
  geom_path(aes(linetype = regime, group = interaction(Nmax, regime)), linewidth = 0.75) +
  geom_point(data = ridge, size = 2.5, shape = 21, color = "black",
             fill = "white", stroke = 0.7) +
  geom_vline(xintercept = mean(ridge$f), linetype = "dotted",
             colour = "grey40", linewidth = 0.5) +
  scale_linetype_manual(values = c("Pareto front" = "solid", "Dominated" = "dashed")) +
  size_colors +
  labs(x = expression(f), y = expression(N^{alpha[min]-2}), linetype = NULL) +
  annotate("text", x = 0.09, y = 0.00025, label = "Pareto\nfront", size = 3) +
  annotate("text", x = 0.65, y = 0.00075, label = "Dominated states", size = 3) +
  panel_theme

# (d) Fisher information at the same fixed phi as panel (a).
df_fisher <- bind_rows(lapply(N_grid, function(N) fisher_alpha(N, alpha_grid, phi_fixed)))
fisher_at_min <- bind_rows(lapply(seq_len(nrow(minima)), function(i) {
  fisher_alpha(minima$Nmax[i], minima$alpha_min[i], phi_fixed)
}))

p2d <- ggplot(df_fisher, aes(alpha, FI_r, color = factor(log10(Nmax)))) +
  geom_line() +
  geom_point(data = fisher_at_min, shape = 21, size = 2.5, color = "black", fill = "white") +
  size_colors + labs(x = expression(alpha), y = expression(I[r](alpha))) + panel_theme

fig2 <- plot_grid(p2a, p2b, p2c, p2d, ncol = 2, labels = letters[1:4],
                  label_size = 14, label_fontface = "plain", align = "hv", axis = "tblr")

fig2

#ggsave("Fig2.pdf", plot = fig2, width = 6, height = 5.5)

# Figure 3 ------------------------------------------------------------------

# (a) Energetic ratio along the KL-selected valley.
p3a <- ggplot(valley, aes(phi, R, color = factor(log10(Nmax)))) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55") +
  geom_line(linewidth = 0.75) +
  geom_point(data = ridge, size = 2.2, shape = 21, color = "black", fill = "white") +
  scale_x_log10() + scale_y_log10() + 
  size_colors +
  labs(x = expression(phi), y = expression(R)) + 
  panel_theme +
  annotate("text", x = 1.8e-5, y = 0.25, label = expression((phi^"*"~","~R^"*")), size = 4)

# (b) Selected allometric exponent and its logarithmic approximation.
# A = -ln(C), not the normalized variance C itself.
A_bar <- mean(-log(ridge$C))
f_bar <- mean(ridge$f)
prediction <- data.frame(Nmax = 10^seq(min(log10(N_grid)), max(log10(N_grid)), length.out = 200))
prediction$beta <- 1 - A_bar*f_bar/(2*log(prediction$Nmax))

p3b <- ggplot(ridge, aes(log10(Nmax), beta_min)) +
  geom_line(data = prediction, aes(log10(Nmax), beta), inherit.aes = FALSE,
            linetype = "dashed", linewidth = 0.7) +
  geom_point(aes(color = factor(log10(Nmax))), size = 2.5) +
  size_colors + scale_x_continuous(breaks = log10(N_grid)) +
  labs(x = expression(log[10](N)), y = expression(beta^"*")) + 
  panel_theme

# (c) Robustness of R* under temporal averaging.
# Shared with the supplementary analysis, so both figures use the same results.
N_grid <- 10^(10:16)
alpha_grid <- seq(1, 2, length.out = 100)
phi_grid <- 10^seq(-6, -2, length.out = 101)
k_grid <- c(1, 2, 4, 8, 16, 32, Inf)
cg <- cg_analysis(N_grid, phi_grid,alpha_grid,k_grid )

p3c <- ggplot(cg$ridge, aes(block_position(k), R, color = factor(log10(Nmax)))) +
  geom_line() + 
  geom_point() +
  scale_x_continuous(breaks = seq_along(k_grid), labels = block_labels) +
  size_colors + 
  labs(x = "Block size k", y = expression(R^"*")) + 
  panel_theme


fig3 <- plot_grid(p3a, p3b, p3c, ncol = 3, 
                  labels = letters[1:3],
                  label_size = 14, 
                  label_fontface = "plain", 
                  align = "hv", 
                  axis = "tblr")

fig3

#ggsave("Fig3.pdf", plot = fig3, width = 8.5, height = 3)




