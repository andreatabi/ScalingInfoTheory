# Supplementary analyses for A Tabi: Information neutrality generates robust biological scaling in stochastic systems

rm(list=ls())
library(ggplot2)
library(cowplot)
library(dplyr)
source("~/Downloads/toolbox_scalinginfotheo.R")

size_colors <- scale_color_brewer(palette = "Spectral", name = expression(log[10](N)))

# Temporal coarse-graining (Fig. S1) -----------------------------------------
N_grid <- 10^(10:16)
alpha_grid <- seq(1, 2, length.out = 100)
phi_grid <- 10^seq(-6, -2, length.out = 101)
k_grid <- c(1, 2, 4, 8, 16, 32, Inf)
cg <- cg_analysis(N_grid, phi_grid,alpha_grid,k_grid )

valley_cg <- cg$valley
ridge_cg <- cg$ridge

p1 <- ggplot(valley_cg, aes(phi, alpha_min, color = factor(log10(Nmax)))) +
  geom_line() + geom_point(data = ridge_cg, shape = 21, fill = "white") +
  facet_wrap(~k) + 
  scale_x_log10() + 
  size_colors +
  labs(x = expression(phi), y = expression(alpha[min])) + 
  theme_classic()

p2 <- ggplot(valley_cg, aes(phi, R, color = factor(log10(Nmax)))) +
  geom_line() + geom_point(data = ridge_cg, shape = 21, fill = "white") +
  facet_wrap(~k) + 
  scale_x_log10() + 
  scale_y_log10() + 
  size_colors +
  labs(x = expression(phi), y = expression(R)) + 
  theme_classic()

p3 <- ggplot(ridge_cg, aes(block_position(k), R, color = factor(log10(Nmax)))) +
  geom_line() + 
  geom_point() +
  scale_x_continuous(breaks = seq_along(k_grid), labels = block_labels) +
  size_colors + 
  labs(x = "Block size k", y = expression(R^"*")) + 
  theme_classic()

p4 <- ggplot(ridge_cg, aes(block_position(k), beta, color = factor(log10(Nmax)))) +
  geom_line() + geom_point() +
  scale_x_continuous(breaks = seq_along(k_grid), labels = block_labels) +
  size_colors + 
  labs(x = "Block size k", y = expression(beta^"*")) + 
  theme_classic()

figS1 <- plot_grid(p1, p2, p3, p4, 
                   ncol = 2, 
                   labels = letters[1:4],
                   label_size = 14, 
                   label_fontface = "plain", 
                   align = "hv", 
                   axis = "tblr")
figS1

#ggsave("FigS1.pdf", plot = figS1, width = 12, height = 8)

reference <- filter(ridge_cg, k == 1)
reference_index <- match(ridge_cg$Nmax, reference$Nmax)
comparison_cg <- mutate(ridge_cg,
                   delta_alpha = alpha_min - reference$alpha_min[reference_index],
                   delta_beta = beta - reference$beta[reference_index])

summary_cg <- comparison_cg %>%
  group_by(k) %>%
  summarise(R_mean = mean(R), R_sd = sd(R),
            R_CV_pct = 100*sd(R)/mean(R), f_mean = mean(f), beta_mean = mean(beta),
            max_abs_delta_alpha = max(abs(delta_alpha)),
            max_abs_delta_beta = max(abs(delta_beta)), boundary_count = sum(boundary),
            .groups = "drop")

summary_cg

# Sensitivity to weighting of the reference ensemble -------------------------

lambda_grid <- c(-4, -2, -1, 0, 1, 2, 4)

fits <- lapply(lambda_grid, function(lambda) {
  message("lambda = ", lambda)
  weights <- exp(lambda*(alpha_grid-1))
  fit <- structural_ridge(N_grid, phi_grid,
                          function(N, phi) kl_minimum(N, alpha_grid, phi, weights),
                          tol = 1e-6, refine_span = 0.08, refine_boundary = FALSE)
  fit$valley$lambda <- fit$ridge$lambda <- lambda
  fit
})

valley_weights <- bind_rows(lapply(fits, "[[", "valley"))
ridge_weights <- bind_rows(lapply(fits, "[[", "ridge")) %>% mutate(A = -log(C), R_upper = R_ratio(Nmax, 2, phi))

summary_weights <- ridge_weights %>%
  group_by(lambda) %>%
  summarise(mean_C = mean(C), sd_C = sd(C), mean_A = mean(A), sd_A = sd(A),
            mean_R = mean(R), CV_R = 100*sd(R)/mean(R),
            mean_R_upper = mean(R_upper), mean_f = mean(f),
            mean_beta = mean(beta_min), n_boundary = sum(boundary),
            .groups = "drop")

p_weights <- ggplot(valley_weights, aes(phi, alpha_min, color = factor(log10(Nmax)))) +
  geom_line(linewidth = 0.75) + scale_x_log10() + facet_wrap(~lambda, ncol = 3) +
  size_colors + labs(x = expression(phi), y = expression(alpha[min])) + theme_classic()

ggplot(ridge_weights, aes(Nmax, R, color = factor(lambda))) +
  geom_hline(yintercept = 0.237, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 0.75) + 
  geom_point(aes(shape = boundary), size = 2) +
  scale_x_log10() + scale_y_log10() + 
  scale_color_brewer(palette = "Spectral") +
  labs(x = "Cell number", y = expression(R^"*"), color = expression(lambda),shape = "Boundary maximum") + 
  theme_classic()


# S5.1: Sensitivity to the upper pooling boundary ---------------------------

upper_bounds <- c(1.8, 1.9, 2)

boundary_fits <- lapply(upper_bounds, function(upper) {
  message("Upper pooling boundary = ", upper)
  grid <- seq(1, upper, length.out = length(alpha_grid))
  fit <- structural_ridge(N_grid, phi_grid,
                          function(N, phi) kl_minimum(N, grid, phi))
  fit$valley$alpha_upper <- upper
  fit$ridge$alpha_upper <- upper
  fit
})

valley_bounds <- bind_rows(lapply(boundary_fits, "[[", "valley"))
ridge_bounds <- bind_rows(lapply(boundary_fits, "[[", "ridge")) %>%
  mutate(
    R_upper = R_ratio(Nmax, alpha_upper, phi),
    A_upper = 2*log(R_upper/R)
  )

summary_bounds <- ridge_bounds %>%
  group_by(alpha_upper) %>%
  summarise(mean_R = mean(R), sd_R = sd(R),
            CV_R = 100*sd(R)/mean(R),
            mean_R_upper = mean(R_upper),
            mean_A_upper = mean(A_upper),
            mean_f = mean(f), mean_phi = mean(phi),
            mean_beta = mean(beta_min),
            n_boundary = sum(boundary), .groups = "drop")

summary_bounds

