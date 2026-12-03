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
