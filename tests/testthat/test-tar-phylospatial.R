# test_that() # nolint
targets::tar_test("tar_phylospatial() works", {
  skip_if_not_installed("phylospatial")
  skip_if_not_installed("ape")

  targets::tar_script({
    library(phylospatial)

    create_moss_ps <- function() {
      comm <- terra::rast(
        system.file("extdata", "moss_comm.tif", package = "phylospatial")
      )
      tree <- ape::read.tree(
        system.file("extdata", "moss_tree.nex", package = "phylospatial")
      )
      phylospatial(comm, tree)
    }

    list(
      geotargets::tar_phylospatial(
        test_phylospatial,
        create_moss_ps()
      )
    )
  })
  targets::tar_make(reporter = "silent")
  x <- targets::tar_read(test_phylospatial)
  expect_type(x, "list")
  expect_s3_class(x, "phylospatial")
  expect_true("spatial" %in% names(x))
  expect_true("tree" %in% names(x))
  expect_true("comm" %in% names(x))
  # Check that the spatial component is properly unwrapped
  expect_s4_class(x$spatial, "SpatRaster")
  expect_s3_class(x$tree, "phylo")
})


targets::tar_test("tar_phylospatial() works with dynamic branching", {
  skip_if_not_installed("phylospatial")
  skip_if_not_installed("ape")

  targets::tar_script({
    library(phylospatial)

    create_moss_ps <- function() {
      comm <- terra::rast(
        system.file("extdata", "moss_comm.tif", package = "phylospatial")
      )
      tree <- ape::read.tree(
        system.file("extdata", "moss_tree.nex", package = "phylospatial")
      )
      phylospatial(comm, tree)
    }

    list(
      geotargets::tar_phylospatial(
        base_ps,
        create_moss_ps()
      ),
      targets::tar_target(
        rescale_methods,
        c("sum1", "tip1")
      ),
      geotargets::tar_phylospatial(
        rescaled_ps,
        {
          ps <- base_ps
          ps$rescale <- rescale_methods
          ps
        },
        pattern = map(rescale_methods)
      )
    )
  })
  targets::tar_make(reporter = "silent")
  result <- targets::tar_read(rescaled_ps)
  expect_length(result, 2)
  expect_true(all(vapply(result, inherits, logical(1), "phylospatial")))
})


targets::tar_test("tar_phylospatial() works with multiple workers (tests un/marshaling)", {
  skip_if_not_installed("phylospatial")
  skip_if_not_installed("ape")
  skip_if_not_installed("crew")

  targets::tar_script({
    library(phylospatial)

    targets::tar_option_set(
      controller = crew::crew_controller_local(workers = 2)
    )

    create_moss_ps <- function() {
      comm <- terra::rast(
        system.file("extdata", "moss_comm.tif", package = "phylospatial")
      )
      tree <- ape::read.tree(
        system.file("extdata", "moss_tree.nex", package = "phylospatial")
      )
      phylospatial(comm, tree)
    }

    list(
      geotargets::tar_phylospatial(
        ps1,
        create_moss_ps()
      ),
      geotargets::tar_phylospatial(
        ps2,
        create_moss_ps()
      )
    )
  })
  targets::tar_make(reporter = "silent")
  expect_true(all(is.na(targets::tar_meta()$error)))
  x1 <- targets::tar_read(ps1)
  x2 <- targets::tar_read(ps2)
  expect_s3_class(x1, "phylospatial")
  expect_s3_class(x2, "phylospatial")
  # Verify that terra objects are properly unwrapped after parallel execution
  expect_s4_class(x1$spatial, "SpatRaster")
  expect_s4_class(x2$spatial, "SpatRaster")
})


targets::tar_test("tar_phylospatial() errors when phylospatial not installed", {
  skip_if(
    requireNamespace("phylospatial", quietly = TRUE),
    "phylospatial is installed"
  )

  expect_error(
    tar_phylospatial(name = test, command = NULL),
    "package.*phylospatial.*is required"
  )
})


targets::tar_test("tar_phylospatial() validates resources argument", {
  skip_if_not_installed("phylospatial")

  expect_error(
    tar_phylospatial(
      name = test,
      command = NULL,
      resources = list(custom_format = "something")
    ),
    "custom_format.*cannot be supplied"
  )
})


targets::tar_test("tar_phylospatial() works with downstream targets", {
  skip_if_not_installed("phylospatial")
  skip_if_not_installed("ape")

  targets::tar_script({
    library(phylospatial)

    create_moss_ps <- function() {
      comm <- terra::rast(
        system.file("extdata", "moss_comm.tif", package = "phylospatial")
      )
      tree <- ape::read.tree(
        system.file("extdata", "moss_tree.nex", package = "phylospatial")
      )
      phylospatial(comm, tree)
    }

    list(
      geotargets::tar_phylospatial(
        moss_data,
        create_moss_ps()
      ),
      # Test that phylospatial object can be used in downstream targets
      # ps_diversity returns a terra object, so use tar_terra_rast
      geotargets::tar_terra_rast(
        diversity_metrics,
        ps_diversity(moss_data)
      )
    )
  })
  targets::tar_make(reporter = "silent")

  # Verify both targets completed successfully
  expect_true(all(is.na(targets::tar_meta()$error)))

  # Check the phylospatial object
  ps <- targets::tar_read(moss_data)
  expect_s3_class(ps, "phylospatial")
  expect_s4_class(ps$spatial, "SpatRaster")

  # Check the downstream diversity metrics target
  div <- targets::tar_read(diversity_metrics)
  expect_s4_class(div, "SpatRaster")
  expect_gt(terra::nlyr(div), 0)
})
