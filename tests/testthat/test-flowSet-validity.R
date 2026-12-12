test_that("flowSet validates its own slots when a subclass overrides sampleNames", {
    setClass("externalFlowSet", contains = "flowSet", where = environment())
    setMethod("sampleNames", "externalFlowSet", function(object) "sample1",
              where = environment())

    x <- new("externalFlowSet")
    expect_identical(sampleNames(x), "sample1")
    expect_true(validObject(x))

    x@phenoData <- Biobase::AnnotatedDataFrame(data.frame(row.names = "missing"))
    expect_error(validObject(x), "These objects are not in the data environment")
})
