#' Create a phylospatial _phylospatial_ target
#'
#' @description `r lifecycle::badge('experimental')`
#'
#' Provides a target format for [phylospatial::phylospatial] objects.
#'
#' @details
#' `tar_phylospatial()` is useful for storing `phylospatial` objects in a
#' targets workflow. These objects are complex lists containing phylogenetic
#' trees, community data, and spatial information. Since `phylospatial` objects
#' can contain `terra::SpatRaster` or `sf` objects which have external pointers,
#' this function uses custom marshalling to ensure proper serialization across
#' R sessions.
#'
#' The object is stored as an RDS file, with automatic wrapping/unwrapping of
#' any nested `terra` objects to handle external pointers correctly.
#'
#' @param name Symbol, name of the target. A target name must be a valid name
#'   for a symbol in R, and it must not start with a dot. See
#'   [targets::tar_target()] for more information.
#' @param command R code to run the target.
#' @param pattern Code to define a dynamic branching pattern for a target. See
#'   [targets::tar_target()] for more information.
#' @param ... Additional arguments passed to [saveRDS()] for future
#'   extensibility. Currently not used.
#' @inheritParams targets::tar_target
#'
#' @note The `iteration` argument is unavailable because it is hard-coded to
#'   `"list"`, the only option that works currently.
#'
#' @returns target class "tar_stem" for use in a target pipeline
#' @seealso [targets::tar_target()], [phylospatial::phylospatial()]
#' @export
#' @examplesIf rlang::is_installed("phylospatial")
#' # For CRAN. Ensures these examples run under certain conditions.
#' # To run this locally, run the code inside this if statement
#' if (Sys.getenv("TAR_LONG_EXAMPLES") == "true") {
#'   targets::tar_dir({ # tar_dir() runs code from a temporary directory.
#'     library(geotargets)
#'     targets::tar_script({
#'       # Load example data from phylospatial package
#'       library(phylospatial)
#'
#'       list(
#'         # Create a phylospatial object from community data and tree
#'         geotargets::tar_phylospatial(
#'           moss_data,
#'           {
#'             comm <- terra::rast(
#'               system.file("extdata", "moss_comm.tif",
#'                 package = "phylospatial"
#'               )
#'             )
#'             tree <- ape::read.tree(
#'               system.file("extdata", "moss_tree.nex",
#'                 package = "phylospatial"
#'               )
#'             )
#'             phylospatial(comm, tree)
#'           }
#'         ),
#'         # Calculate diversity metrics from the phylospatial object
#'         geotargets::tar_terra_rast(
#'           diversity_metrics,
#'           ps_diversity(moss_data)
#'         )
#'       )
#'     })
#'     targets::tar_make()
#'     ps <- targets::tar_read(moss_data)
#'     div <- targets::tar_read(diversity_metrics)
#'   })
#' }
tar_phylospatial <- function(
  name,
  command,
  pattern = NULL,
  ...,
  tidy_eval = targets::tar_option_get("tidy_eval"),
  packages = targets::tar_option_get("packages"),
  library = targets::tar_option_get("library"),
  repository = targets::tar_option_get("repository"),
  error = targets::tar_option_get("error"),
  memory = targets::tar_option_get("memory"),
  garbage_collection = targets::tar_option_get("garbage_collection"),
  deployment = targets::tar_option_get("deployment"),
  priority = targets::tar_option_get("priority"),
  resources = targets::tar_option_get("resources"),
  storage = targets::tar_option_get("storage"),
  retrieval = targets::tar_option_get("retrieval"),
  cue = targets::tar_option_get("cue"),
  description = targets::tar_option_get("description")
) {
  check_pkg_installed("phylospatial")

  # ensure that user-passed `resources` doesn't include `custom_format`
  check_user_resources(resources)

  name <- targets::tar_deparse_language(substitute(name))

  envir <- targets::tar_option_get("envir")

  command <- targets::tar_tidy_eval(
    expr = as.expression(substitute(command)),
    envir = envir,
    tidy_eval = tidy_eval
  )
  pattern <- targets::tar_tidy_eval(
    expr = as.expression(substitute(pattern)),
    envir = envir,
    tidy_eval = tidy_eval
  )

  targets::tar_target_raw(
    name = name,
    command = command,
    pattern = pattern,
    packages = packages,
    library = library,
    format = targets::tar_format(
      read = function(path) {
        object <- readRDS(path)
        # Recursively unwrap terra objects when reading from disk
        unwrap_recursive <- function(x) {
          if (
            inherits(x, "PackedSpatRaster") ||
              inherits(x, "PackedSpatVector")
          ) {
            terra::unwrap(x)
          } else if (is.list(x)) {
            for (i in seq_along(x)) {
              x[[i]] <- unwrap_recursive(x[[i]])
            }
            x
          } else {
            x
          }
        }
        unwrap_recursive(object)
      },
      write = function(object, path) {
        # Recursively wrap terra objects before saving to disk
        wrap_recursive <- function(x) {
          if (inherits(x, "SpatRaster") || inherits(x, "SpatVector")) {
            terra::wrap(x)
          } else if (is.list(x)) {
            for (i in seq_along(x)) {
              x[[i]] <- wrap_recursive(x[[i]])
            }
            x
          } else {
            x
          }
        }
        wrapped <- wrap_recursive(object)
        saveRDS(wrapped, path)
      },
      marshal = function(object) {
        # Also wrap for parallel execution
        wrap_recursive <- function(x) {
          if (inherits(x, "SpatRaster") || inherits(x, "SpatVector")) {
            terra::wrap(x)
          } else if (is.list(x)) {
            for (i in seq_along(x)) {
              x[[i]] <- wrap_recursive(x[[i]])
            }
            x
          } else {
            x
          }
        }
        wrap_recursive(object)
      },
      unmarshal = function(object) {
        # Also unwrap after parallel execution
        unwrap_recursive <- function(x) {
          if (
            inherits(x, "PackedSpatRaster") ||
              inherits(x, "PackedSpatVector")
          ) {
            terra::unwrap(x)
          } else if (is.list(x)) {
            for (i in seq_along(x)) {
              x[[i]] <- unwrap_recursive(x[[i]])
            }
            x
          } else {
            x
          }
        }
        unwrap_recursive(object)
      }
    ),
    repository = repository,
    iteration = "list", # only "list" works for now
    error = error,
    memory = memory,
    garbage_collection = garbage_collection,
    deployment = deployment,
    priority = priority,
    resources = resources,
    storage = storage,
    retrieval = retrieval,
    cue = cue,
    description = description
  )
}
