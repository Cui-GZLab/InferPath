test_that("expression preprocessing and background match definitions", {
  data(inferpath_example)
  x <- preprocess_expression(inferpath_example$expression)
  expect_false("LOW" %in% rownames(x))
  expect_equal(x["G1", "s1"], log2(4))
  background <- get_background_genes(x, c("t1", "t2", "t3"))
  expect_true(all(c("L1", "G1", "G2") %in% background))
  geneset <- get_geneset_of_interest(
    inferpath_example$degs, "T", inferpath_example$ligand_target_matrix,
    top_n = 2
  )
  expect_equal(geneset, c("G1", "G2"))
})

test_that("invalid inputs fail informatively", {
  expect_error(preprocess_expression(matrix("a", 1, 1)), "numeric")
  expect_error(get_background_genes(matrix(1, 1, 1), character()), "row names")
})
