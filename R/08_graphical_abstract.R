# 08_graphical_abstract.R: graphical abstract panel

source("R/00_setup.R")
cls <- load_classification()
df  <- load_ipast() %>% add_group(cls)
v   <- "AS_dir_err_perc"
res <- compare_groups(df, v)
n   <- setNames(res$desc$N, as.character(res$desc$G))

lab <- c(CTRL  = sprintf("Control (n = %d)", n[["CTRL"]]),
         A     = sprintf("Amyotrophic lateral sclerosis without\ncognitive impairment (n = %d)", n[["A"]]),
         B     = sprintf("Amyotrophic lateral sclerosis with mild\ncognitive impairment (n = %d)", n[["B"]]),
         bvFTD = sprintf("Behavioural variant frontotemporal\ndementia (n = %d)", n[["bvFTD"]]))
fs <- 8.5

set.seed(2026)
p <- make_panel(df, v, res, "Anti-Saccade Total Direction Error", "Direction Error (%)",
                "#FFE9F8", 0, 115, c(0, 20, 40, 60, 80, 100), lab)
for (i in seq_along(p$layers)) {
  g <- p$layers[[i]]$geom
  if (inherits(g, "GeomText"))    p$layers[[i]]$aes_params$size <- fs / .pt * 1.1
  if (inherits(g, "GeomSegment")) p$layers[[i]]$aes_params$linewidth <- 0.3
  if (inherits(g, "GeomBoxplot")) { p$layers[[i]]$aes_params$linewidth <- 0.35; p$layers[[i]]$geom_params$linewidth <- 0.35 }
  if (inherits(g, "GeomPoint"))   p$layers[[i]]$aes_params$size <- 0.6
}
p <- p +
  labs(title = NULL, caption = "*P < 0.05    **P < 0.01    ***P < 0.001") +
  guides(fill = guide_legend(ncol = 1)) +
  theme(legend.title = element_blank(),
        legend.text  = element_text(size = fs, lineheight = 0.9),
        legend.key.size = unit(0.42, "cm"), legend.key.spacing.y = unit(0.2, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        axis.line    = element_line(colour = "black", linewidth = 0.5),
        axis.ticks.y = element_line(linewidth = 0.4),
        axis.title.y = element_text(size = fs, face = "bold"),
        axis.text.y  = element_text(size = fs - 0.5, colour = "black"),
        plot.caption = element_text(size = fs - 0.5, hjust = 0.5, margin = margin(t = 2)),
        plot.caption.position = "panel", plot.margin = margin(3, 2, 2, 2))

legend <- cowplot::get_plot_component(p, "guide-box-right", return_all = TRUE)
if (is.list(legend) && !inherits(legend, "grob")) legend <- legend[[1]]
graph <- p + theme(legend.position = "none")
title <- cowplot::ggdraw() +
  cowplot::draw_label("Anti-Saccade Total\nDirection Error", fontface = "bold", size = fs + 2,
                      x = 0.02, hjust = 0, lineheight = 0.95)
right <- cowplot::ggdraw(cowplot::plot_grid(title, legend, ncol = 1, rel_heights = c(0.27, 0.73)))
fig   <- cowplot::plot_grid(graph, right, nrow = 1, rel_widths = c(0.47, 0.53))
ggsave(file.path(fig_dir, "GraphicalAbstract_panel.png"), fig, width = 11.59, height = 5.15, units = "cm", dpi = 600, bg = "white")
