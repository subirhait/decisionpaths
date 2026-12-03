make_panel <- function() {
  data.frame(
    id       = rep(1:6, each = 3),
    time     = rep(1:3, times = 6),
    decision = c(0, 1, 1,  1, 1, 0,  0, 0, 0,
                 1, 1, 1,  0, 1, 0,  1, 0, 1),
    ses      = rep(c("Low", "High"), each = 9),
    stringsAsFactors = FALSE
  )
}
