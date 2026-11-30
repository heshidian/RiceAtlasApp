#' Launch the Rice Single-Nucleus Atlas application
#'
#' Opens the locally installed Shiny application in a browser.
#'
#' @param launch.browser Whether to open the app in a browser.
#' @param ... Additional arguments passed to [shiny::runApp()].
#' @export
run_app <- function(launch.browser = interactive(), ...) {
  app_dir <- system.file("app", package = "RiceAtlasApp")
  if (!nzchar(app_dir)) {
    stop("The application directory was not found in RiceAtlasApp.", call. = FALSE)
  }
  shiny::runApp(app_dir, launch.browser = launch.browser, ...)
}
