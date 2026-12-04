base_size <- 15


superclass_names <- 
  (
    metrics %>% 
      count(superclass) %>% 
      mutate(names = gsub("(.*)_(.*)", "\\1 \\2", str_to_title(superclass)))
  )$names

names(superclass_names) <-   (
  metrics %>% 
    count(superclass) %>% 
    mutate(names = gsub("(.*)_(.*)", "\\1 \\2", str_to_title(superclass)))
)$superclass





# Named values: each superclass keeps its colour regardless of factor order
fill_manual_pal <-   scale_fill_manual(
  labels = superclass_names,
  values = setNames(c(
    "#4477AA", "#EE6677", "#228833", "#CCBB44",
    "#66CCEE", "lightpink", "#BBBBBB", "#332288",
    "#44AA99", "slateblue1", "coral1", "#DDCC77",
    "black", "#88CCEE", "#661100", "#6699CC",
    "#AA4466", "#004488", "#DDAA33"
  ), sort(unique(umap$superclass))),
  name = "Superclass"
)

# Superclasses ordered by mean breadth (descending): shared by panel 1C and the legend
superclass_order <- levels(fct_reorder(umap$superclass, umap$breadth, .fun = mean, .desc = TRUE))

fill_manual_supp <-   scale_fill_manual(
  values = c(
    "lightpink", "#EE6677", 
    "#66CCEE", "#004488","#332288", 
    "slateblue1", "#228833", "#44AA99","#53d377", "#DDCC77",
    "#DDAA33", "#88CCEE", "#661100", "#343434",
    "#AA4466"
  ))



fill_manual_alluvial <-   scale_fill_manual(
  values = c(
    "#4477AA", "#EE6677", "#228833", "#661100",
    "#66CCEE", "lightpink", "#324537", "#332288",
    "#44AA99", "slateblue1", "coral1", "#DDCC77",
    "#DDAA33", "#88CCEE", "#888888", "#343434",
    "#AA4466", "#004488"
  ))

# Panel letters (A, B, ...) shared by all figures
tag_theme <- theme(
  plot.tag = element_text(size = 26, face = "bold"),
  plot.tag.position = c(0, 1)
)

# Save a figure as JPEG and PDF (300 dpi) in plots/
save_figure <- function(plot, name, width, height, dpi = 300) {
  ggsave(file.path("plots", paste0(name, ".jpeg")), plot,
         width = width, height = height, dpi = dpi, bg = "white", device = "jpeg", quality = 95)
  ggsave(file.path("plots", paste0(name, ".pdf")), plot,
         width = width, height = height, dpi = dpi, bg = "white", device = cairo_pdf)
}
