nz_plot_func <-
  function(data) {
    ggplot() +
      geom_stars(data = data) +
      coord_equal() +
      scale_x_continuous(name = 'Lat', expand = c(0, 0)) +
      scale_y_continuous(name = 'Long', expand = c(0, 0)) +
      scale_fill_gradientn(
        colours =  c('gray90', rev(RColorBrewer::brewer.pal(10, "Spectral"))),
        na.value = 'transparent',
        limits = c(0, 1),
        name = 'Suitability'
      ) +
      theme_void(base_size = 8) +
      theme(legend.position.inside = c(.2, .2),
            legend.title = element_text(hjust = 0),
            plot.subtitle = element_text(face = "italic"))
  }
