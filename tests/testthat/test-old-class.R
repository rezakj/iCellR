.ic2_saved_style_object <- function(obj = methods::new("iCellR")) {
  attr(obj, "class") <- structure("iCellR2", package = "iCellR2")
  obj
}

test_that("former class iCellR2 prints without loading package iCellR2", {
  obj <- .ic2_saved_style_object()
  expect_true(iCellR:::.ic2_is_project_object(obj))
  expect_identical(as.character(class(obj)), "iCellR2")
  expect_identical(attr(class(obj), "package"), "iCellR2")

  def <- methods::getClassDef(class(obj))
  expect_false(is.null(def))
  expect_false("iCellR2" %in% loadedNamespaces())
  expect_false("package:iCellR2" %in% search())

  expect_error(methods::show(obj), NA)
  expect_false("iCellR2" %in% loadedNamespaces())
  expect_false("package:iCellR2" %in% search())
})

test_that("new project objects use class iCellR", {
  obj <- methods::new("iCellR")
  expect_identical(class(obj)[[1L]], "iCellR")
  expect_true(iCellR:::.ic2_is_project_object(obj))
})
