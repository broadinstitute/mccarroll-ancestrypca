# This can be run on the output of the PCA unit test to verify the structure is reasonable.

pca <- data.table::fread("pca_panel.pca.eigenvec")
pca[, group := sub("[0-9]+$", "", IID)]

p<-ggplot2::ggplot(pca, ggplot2::aes(PC1, PC2, color = group, label = IID)) +
    ggplot2::geom_point(size = 3) +
    ggplot2::geom_text(vjust = -0.8, show.legend = FALSE) +
    ggplot2::theme_classic()

ggplot2::ggsave(
 "pca_panel_pca_plot.png", plot = p, width = 5, height = 4, dpi = 300
)


