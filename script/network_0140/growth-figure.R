# Figure of the worked example: Rscript growth-figure.R growth_page.rds <growth_sim.rda> <out.png>
a <- commandArgs(TRUE); library(ggplot2); load(a[2]); p <- readRDS(a[1])$points; h <- p$hidden
two <- c("Network off (the default)", "Network on (gnn = TRUE)")
d <- rbind(data.frame(panel = two[1], fill = p$off, truth = growth_sim$growth[h]), data.frame(panel = two[2], fill = p$on, truth = growth_sim$growth[h]))
lim <- range(d$fill, d$truth)
g <- ggplot(d, aes(truth, fill)) + geom_abline(linetype = "dashed", colour = "#5F6368") + geom_point(aes(colour = panel), size = 2, alpha = 0.8, show.legend = FALSE) +
  facet_wrap(~panel) + scale_x_log10(limits = lim) + scale_y_log10(limits = lim) + coord_fixed() + scale_colour_manual(values = c("#B85400", "#376DA0")) +
  labs(x = "Hidden growth rate (log scale)", y = "Filled growth rate (log scale)") + theme_minimal(base_size = 15) +
  theme(panel.spacing = unit(1.5, "lines"), panel.grid.minor = element_blank(), plot.background = element_rect(fill = "white", colour = NA), strip.text = element_text(face = "bold"))
ggsave(a[3], g, width = 8, height = 4.6, dpi = 150)
