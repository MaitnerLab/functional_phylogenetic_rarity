# Build Fig 2 (simulations) by composing two existing rendered panels:
#   (a) combined_sim1_plot            -> correlation with true functional rarity vs traits measured,
#                                        across rate heterogeneity (shows the trait-scaled vs
#                                        traits-alone vs time-scaled crossover)
#   (b) model_comparison_surrogacy    -> robustness across evolutionary models (OU / EB / lognormal / two-rate)
# Stacks them, labels a/b, writes superseded/figures/Fig2_simulations.png.
# NOTE: this reuses the pre-rendered panels. For the final figure we may instead regenerate
# panel (a) as just the functional-uniqueness sub-panel (combined_sim1_plot is currently 4 sub-panels).
suppressMessages(library(magick))

a_path <- "figures/combined_sim1_plot.jpg"
b_path <- "superseded/figures/model_comparison_surrogacy.png"

a <- image_read(a_path)
b <- image_read(b_path)

target_w <- 2200                                   # common width in px
a <- image_resize(a, paste0(target_w, "x"))
b <- image_resize(b, paste0(target_w, "x"))

# white margin + panel letters
a <- image_border(a, "white", "10x10")
b <- image_border(b, "white", "10x10")
a <- image_annotate(a, "a", size = 64, weight = 700, gravity = "northwest", location = "+6+2")
b <- image_annotate(b, "b", size = 64, weight = 700, gravity = "northwest", location = "+6+2")

fig2 <- image_append(c(a, b), stack = TRUE)
fig2 <- image_border(fig2, "white", "12x12")

image_write(fig2, "superseded/figures/Fig2_simulations.png", quality = 95)
cat("wrote superseded/figures/Fig2_simulations.png (", paste(image_info(fig2)$width, "x",
    image_info(fig2)$height), "px )\n")
