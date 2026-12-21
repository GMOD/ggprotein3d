#' Save a ggprotein plot as rendered by Mol*
#'
#' Opens the plot's [protein3d()] view in headless Chrome and saves Mol*'s
#' own image export of it, at any resolution: the plugin's cartoon,
#' outlines, marks and labels, seen from the plot's [protein_view()]. Needs
#' the chromote package and Chrome; Mol* renders on the CPU where there is no
#' GPU, so a large image takes a minute.
#'
#' @inheritParams protein3d
#' @param file The PNG to write.
#' @param width,height Image size, px.
#' @param transparent A transparent background.
#' @param timeout Seconds to wait for the view to load and render.
#' @param chrome_args Arguments for Chrome. Where the system forbids Chrome's
#'   sandbox, as Ubuntu 23.10 and later do for a Chrome outside a package,
#'   add `"--no-sandbox"`, for example through
#'   `options(ggprotein3d.chrome_args = c("--no-sandbox", "--enable-unsafe-swiftshader"))`.
#' @param ... Arguments of [protein3d_spec()], such as `surface` or
#'   `occlusion`.
#' @return `file`, invisibly.
#' @export
protein3d_save <- function(plot, file, width = 2400, height = 1800,
                           transparent = FALSE, timeout = 180,
                           config = "/ucsc/hg38/config.json",
                           host = "https://jbrowse.org/code/jb2/main/",
                           chrome_args = getOption("ggprotein3d.chrome_args", "--enable-unsafe-swiftshader"),
                           ...) {
  rlang::check_installed("chromote", "to save a Mol* image")
  url <- protein3d_url(plot, config = config, host = host, show_alignment = FALSE, ...)
  chrome <- chromote::Chrome$new(
    path = chromote::find_chrome(),
    args = unique(c(chromote::default_chrome_args(), chrome_args))
  )
  browser <- chromote::Chromote$new(browser = chrome)
  on.exit(browser$close(), add = TRUE)
  page <- browser$new_session(width = 1200, height = 900)
  page$Page$navigate(url, wait_ = FALSE)
  # the view marks itself ready once Mol* is up and every structure settled
  deadline <- Sys.time() + timeout
  repeat {
    state <- page$Runtime$evaluate(READY_JS, returnByValue = TRUE, timeout_ = 30)$result$value
    if (isTRUE(state$ready)) {
      for (n in unlist(state$notices)) warning("the protein view says: ", n, call. = FALSE)
      break
    }
    if (Sys.time() > deadline) {
      stop("the protein view did not finish loading in ", timeout, " s", call. = FALSE)
    }
    Sys.sleep(1)
  }
  Sys.sleep(2)
  js <- sprintf(SCREENSHOT_JS, as.integer(width), as.integer(height),
    if (transparent) "true" else "false")
  res <- page$Runtime$evaluate(js, awaitPromise = TRUE, returnByValue = TRUE, timeout_ = timeout)
  uri <- res$result$value
  if (is.null(uri) || !startsWith(uri, "data:image/png;base64,")) {
    stop("Mol* returned no image: ", res$exceptionDetails$exception$description %||% "", call. = FALSE)
  }
  writeBin(jsonlite::base64_dec(sub("^data:image/png;base64,", "", uri)), file)
  invisible(file)
}

READY_JS <- '
(() => {
  const views = window.JBrowseRootModel?.session?.views ?? []
  const v = views.find(v => v.type === "ProteinView")
  if (!v) return { ready: false }
  return {
    ready: !!document.querySelector("[data-testid=\\"protein-view-ready\\"]"),
    notices: [...(v.shownNotices ?? [])].map(String),
  }
})()'

SCREENSHOT_JS <- '
(async () => {
  const v = window.JBrowseRootModel.session.views.find(v => v.type === "ProteinView")
  const h = v.molstarPluginContext.helpers.viewportScreenshot
  h.behaviors.values.next({
    ...h.behaviors.values.value,
    resolution: { name: "custom", params: { width: %d, height: %d } },
    transparent: %s,
    axes: { name: "off", params: {} },
  })
  return await h.getImageDataUri()
})()'
