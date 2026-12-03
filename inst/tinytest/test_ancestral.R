tree <- read.tree(text = "((t1:1,t2:1):1,(t3:1,t4:1):1);")
tree2 <- read.tree(text = "(((t1:1,t2:1):1,t3:2):1,t4:3);")


dat <- matrix(c("a", "a",
                "a", "t",
                "t", "a",
                "t", "t"), byrow = TRUE, nrow = 4L,
               dimnames = list(c("t1", "t2", "t3", "t4"), NULL))
dna <- phyDat(dat)
fit <- pml(tree, dna)

anc_p <- anc_pars(tree, dna)
expect_inherits(anc_p, "ancestral")
dna_df <- as.data.frame(anc_p, terminal = TRUE)
expect_equal(nrow(dna_df), 2 * (Ntip(tree) + Nnode(tree)))

anc_acctran <- anc_pars(tree, dna, type="ACCTRAN")
expect_inherits(anc_acctran, "ancestral")

# ACCTRAN for a tree with only two internal nodes, i.e. exactly one edge
# leads to an internal node
tree_one <- read.tree(text = "((t1:1,t2:1):1,t3:1);")
dat_one <- phyDat(c(t1 = "a", t2 = "a", t3 = "t"), type = "USER",
                  levels = c("a", "t"))
anc_one <- anc_pars(tree_one, dat_one, type = "ACCTRAN")
expect_inherits(anc_one, "ancestral")
expect_equal(unname(unlist(anc_one$prob)), c(0.5, 0.5, 1, 0))





# dna tests differs from other data types as it may returns ambiguous data
# test ancestral generics
#    test.ml1 <- ancestral.pml(fit, type = "ml")
#test_ml <- ancestral.pml(fit, type = "ml")
#test_mpr <- ancestral.pars(tree, dna, "MPR")
#test_acctran <- ancestral.pars(tree, dna, "ACCTRAN")

#expect_equal(as.character(test_ml), as.character(test_acctran))
#expect_equal(as.character(test_ml), as.character(test_mpr))

#test_mpr_2 <- ancestral.pars(tree2, dna, "MPR")
#test_acctran_2 <- ancestral.pars(tree2, dna, "ACCTRAN")

#expect_equal(test_mpr_2[,1], test_acctran_2[,1], check.attributes = FALSE)


data(Laurasiatherian)
fit <- pml_bb(Laurasiatherian[,1:100], "JC", rearrangement = "none",
              control=pml.control(trace=0))
anc_ml <- anc_pml(fit)
write.ancestral(anc_ml)
align <- read.phyDat("ancestral_all.fasta", format = "fasta")
tree <- read.tree("ancestral_tree.nwk")
df <- read.table("ancestral_state.tsv.gz", header=TRUE)
unlink(c("ancestral_all.fasta", "ancestral_tree.nwk", "ancestral_state.fasta",
         "ancestral_state.tsv.gz"))

anc_ml_disc <- as.ancestral(tree, df, align)
expect_equal(anc_ml$tree, anc_ml_disc$tree)
expect_equal(anc_ml$data[tree$tip.label], anc_ml_disc$data)
#expect_equal(anc_ml[[3]], anc_ml_disc[[3]])
expect_equal(baseFreq(anc_ml$state), baseFreq(anc_ml_disc$state))



## Felsenstein example

# ACCTRAN for trees which are not binary: most parsimonious reconstruction
tree_poly <- read.tree(text = "(((t1:1,t2:1,t3:1):1,t4:1):1,t5:1);")
dat_poly <- phyDat(c(t1 = "a", t2 = "a", t3 = "t", t4 = "t", t5 = "a"),
                   type = "USER", levels = c("a", "t"))
anc_poly <- anc_pars(tree_poly, dat_poly, type = "ACCTRAN")
expect_equal(unname(unlist(anc_poly$prob)), rep(c(1, 0), 3))

# number of changes of the reconstruction equals the parsimony score
tree_m <- read.tree(text = paste0("(((t1:1,t2:1,t3:1):1,(t4:1,t5:1):1,t6:1):1,",
                                  "(t7:1,t8:1,t9:1):1,t10:1);"))
dat_m <- phyDat(matrix(sample(c("a", "t"), 10 * 100, replace = TRUE), 10,
                       dimnames = list(tree_m$tip.label, NULL)),
                type = "USER", levels = c("a", "t"))
anc_m <- ancestral.pars(tree_m, dat_m, type = "ACCTRAN", return = "prob")
hard <- Reduce("&", lapply(anc_m, function(x) x[, 1] %in% c(0, 1)))
changes <- Reduce("+", lapply(seq_len(nrow(tree_m$edge)), function(i) {
  e <- tree_m$edge[i, ]
  anc_m[[e[1]]][, 1] != anc_m[[e[2]]][, 1]
}))
expect_true(any(hard))
expect_equal(changes[hard], sankoff(tree_m, dat_m, site = "site")[hard])
