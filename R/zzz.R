#' .onAttach
#'
#' @param lib lib
#' @param pkg pkg
#'
#' @importFrom utils packageVersion
#' @importFrom data.table setDTthreads
#' @keywords internal
.onAttach <- function(lib, pkg) {
  options(scipen = 6)
  setDTthreads(0)
  # Check for new github release version. (Not master branch version, release version!)
  if (!is_interactive()) {
    return()
  } else {
    installed_version <- as.character(packageVersion(pkg))
    packageStartupMessage(
      paste0(
        "This is ",
        pkg,
        " version ",
        installed_version
      ),
      appendLF = FALSE
    )
    gitHubUser <- "kasperskytte"
    tryCatch(
      {
        DESCRIPTION <- read_remote_description(
          paste0(
            "https://raw.githubusercontent.com/",
            gitHubUser,
            "/",
            pkg,
            "/main/DESCRIPTION"
          )
        )
        remote_version <- gsub("Version:\\s*", "", DESCRIPTION[grep("^Version:", DESCRIPTION)])
        if (package_version(installed_version) < package_version(remote_version)) {
          packageStartupMessage(
            paste0(" (newer version ", remote_version, " available)"),
            appendLF = FALSE
          )
        } else {
          packageStartupMessage(" (up to date)", appendLF = FALSE)
        }
      },
      error = function(e) {
        warning("Can't reach GitHub to check for new version just now. Trying again next time.", call. = FALSE)
      },
      warning = function(e) {
        warning("Can't reach GitHub to check for new version just now. Trying again next time.", call. = FALSE)
      }
    )
    packageStartupMessage(". Great documentation is available at the ampvis2 website: https://kasperskytte.github.io/ampvis2/", appendLF = TRUE)
  }
}

# package-level environment used to cache data within a session,
# fx data downloaded from the MiDAS field guide
.ampvis2_cache <- new.env(parent = emptyenv())

# wrappers to make .onAttach() testable
is_interactive <- function() {
  interactive()
}

read_remote_description <- function(url) {
  readLines(url, warn = FALSE)
}
