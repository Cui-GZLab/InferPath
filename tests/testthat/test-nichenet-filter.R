test_that("ligand-target sparsification uses a global quantile", {
  prior <- matrix(
    c(0.1, 0.9, 0.6, 0.8, 0.7, 0.3),
    nrow = 2,
    dimnames = list(c("G1", "G2"), c("L1", "L2", "L3"))
  )
  links <- data.frame(
    ligand = c("L1", "L2"), target = c("G1", "G2"),
    weight = c(0.1, 0.8)
  )
  result <- filter_ligand_target_links(links, prior, quantile_cutoff = 0.5)
  expect_equal(result$threshold, 0.45)
  expect_equal(rownames(result$matrix), c("G1", "G2"))
  expect_equal(colnames(result$matrix), c("L1", "L2"))
  expect_equal(result$matrix["G1", "L2"], 0.6)
  expect_equal(result$matrix["G1", "L1"], 0)
})

test_that("empty weighted links return an empty active matrix", {
  prior <- matrix(0, 1, 1, dimnames = list("G", "L"))
  empty <- data.frame(ligand = character(), target = character(), weight = numeric())
  result <- filter_ligand_target_links(empty, prior)
  expect_equal(dim(result$matrix), c(0L, 0L))
  expect_true(is.na(result$threshold))
})
