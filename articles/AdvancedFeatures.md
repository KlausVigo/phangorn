# Markov models and transition rate matrices

## Introduction

This document illustrates some of the *phangorn* (Schliep 2011)
specialized features which are useful but maybe not as well-known or
just not (yet) described elsewhere. This is mainly interesting for
someone who wants to explore different models or set up some simulation
studies. We show how to construct data objects for different character
states other than nucleotides or amino acids or how to set up different
models to estimate transition rate.

The vignettes *Estimating phylogenetic trees with phangorn* and
*Phylogenetic trees from morphological data* describe in detail how to
estimate phylogenies from nucleotides, amino acids or morphological
data.

## User defined data formats

To better understand how to define our own data type it is useful to
know a bit more about the internal representation of `phyDat` objects.
The internal representation of `phyDat` object is very similar to
`factor` objects.

As an example we will show here several possibilities to define
nucleotide data with gaps defined as a fifth state. Ignoring gaps or
coding them as ambiguous sites - as it is done in most programs, also in
phangorn as default - may be misleading (see (Warnow 2012)). When the
number of gaps is low and randomly distributed, coding gaps as separate
state may be not important.

Let’s assume we have given a matrix where each row contains a character
vector of a taxonomic unit:

``` r

library(phangorn)
```

    ## Loading required package: ape

``` r

data <- matrix(c("r","a","y","g","g","a","c","-","c","t","c","g",
    "a","a","t","g","g","a","t","-","c","t","c","a",
    "a","a","t","-","g","a","c","c","c","t","?","g"),
    dimnames = list(c("t1", "t2", "t3"),NULL), nrow=3, byrow=TRUE)
data
```

    ##    [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10] [,11] [,12]
    ## t1 "r"  "a"  "y"  "g"  "g"  "a"  "c"  "-"  "c"  "t"   "c"   "g"  
    ## t2 "a"  "a"  "t"  "g"  "g"  "a"  "t"  "-"  "c"  "t"   "c"   "a"  
    ## t3 "a"  "a"  "t"  "-"  "g"  "a"  "c"  "c"  "c"  "t"   "?"   "g"

Normally we would transform this matrix into a phyDat object and gaps
are handled as ambiguous character (like “?”).

``` r

gapsdata1 <- phyDat(data)
gapsdata1
```

    ## 3 sequences with 12 character and 11 different site patterns.
    ## The states are a c g t

Now we will define a “USER” defined object and have to supply a vector
of levels of the character states for the new data – in our case the
four nucleotide states and the gap. Additionally we can define ambiguous
states which can be any of the states.

``` r

gapsdata2 <- phyDat(data, type="USER", levels=c("a","c","g","t","-"),
    ambiguity = c("?", "n"))
```

    ## Warning in phyDat.default(data, levels = levels, return.index = return.index, :
    ## Found unknown characters (not supplied in levels). Deleted sites with unknown
    ## states.

``` r

gapsdata2
```

    ## 3 sequences with 10 character and 9 different site patterns.
    ## The states are a c g t -

This is not yet what we wanted, as two sites of our alignment - which
contain the ambiguous characters “r” and “y” - got deleted. To define
ambiguous characters like “r” and “y” explicitly we have to supply a
contrast matrix similar to contrasts for factors.

``` r

contrast <- matrix(data = c(1,0,0,0,0,
    0,1,0,0,0,
    0,0,1,0,0,
    0,0,0,1,0,
    1,0,1,0,0,
    0,1,0,1,0,
    0,0,0,0,1,
    1,1,1,1,0,
    1,1,1,1,1),
    ncol = 5, byrow = TRUE)
dimnames(contrast) <- list(c("a","c","g","t","r","y","-","n","?"),
    c("a", "c", "g", "t", "-"))
contrast
```

    ##   a c g t -
    ## a 1 0 0 0 0
    ## c 0 1 0 0 0
    ## g 0 0 1 0 0
    ## t 0 0 0 1 0
    ## r 1 0 1 0 0
    ## y 0 1 0 1 0
    ## - 0 0 0 0 1
    ## n 1 1 1 1 0
    ## ? 1 1 1 1 1

``` r

gapsdata3 <- phyDat(data, type="USER", contrast=contrast)
gapsdata3
```

    ## 3 sequences with 12 character and 11 different site patterns.
    ## The states are a c g t -

Here we defined “n” as a state which can be any nucleotide, but not a
gap. And “?” can be any state including a gap.

These data can be used in all functions available in *phangorn* to
compute distance matrices or perform parsimony and maximum likelihood
analysis.

## Markov models of character evolution

To model nucleotide substitutions across the edges of a tree T we can
assign a transition matrix. In the case of nucleotides, with four
character states, each 4 $`\times`$ 4 transition matrix has, at most, 12
free parameters.

Time-reversible Markov models are used to describe how characters change
over time, and use fewer parameters. Time-reversible means that these
models need not be directed in time, and the Markov property states that
these models depend only on the current state. These models are used in
analyses of phylogenies using maximum likelihood and MCMC, computing
pairwise distances, as well as in simulating sequence evolution.

We will now describe the General Time-Reversible (GTR) model (Tavaré
1986). The parameters of the GTR model are the equilibrium frequencies
$`\pi = (\pi_A ,\pi_C ,\pi_G ,\pi_T)`$ and a rate matrix $`Q`$ which has
the form
``` math
\begin{equation}
Q =
\begin{pmatrix}
\ast  & \alpha\pi_C & \beta\pi_G & \gamma\pi_T \\
\alpha\pi_A & \ast & \delta\pi_G & \epsilon\pi_T \\
\beta\pi_A & \delta\pi_C & \ast & \eta\pi_T \\
\gamma\pi_A &  \epsilon\pi_C & \eta\pi_G & \ast \\
\end{pmatrix}
(1)
\end{equation}
```

where we need to assign 6 parameters $`\alpha, \dots, \eta`$. The
elements on the diagonal are chosen so that the rows sum to zero. The
Jukes-Cantor (JC) (Jukes and Cantor 1969) model can be derived as
special case from the GTR model, for equal equilibrium frequencies
$`\pi_A = \pi_C = \pi_G = \pi_T = 0.25`$ and equal rates set to
$`\alpha = \beta = \gamma = \delta = \eta`$. Table 2 lists all built-in
nucleotide models in *phangorn*. The transition probabilities, which
describe the probabilities of change from character $`i`$ to $`j`$ in
time $`t`$, are given by the corresponding entries of the matrix
exponential
``` math
P(t) = (p_{ij}(t)) = e^{Qt}, \qquad \sum_j p_{ij}=1
```
where $`P(t)`$ is the transition matrix spanning a period of time $`t`$.

## Estimation of non-standard transition rate matrices

In the section *User defined data formats* we described how to set up
user defined data formats. Now we describe how to estimate transition
matrices with pml.

Again for nucleotide data the most common models can be called directly
in the `optim.pml` function (e.g. “JC69”, “HKY”, “GTR” to name a few).
Table 2 lists all the available nucleotide models, which can estimated
directly in `optim.pml`. For amino acids several transition matrices are
available (“WAG” (Whelan and Goldman 2001), “JTT” (Jones et al. 1992),
“LG” (Le and Gascuel 2008), “Dayhoff” (Dayhoff et al. 1978), “cpREV”
(Adachi et al. 2000), “mtmam” (Yang and Nielsen 1998), “mtArt” (Abascal
et al. 2007), “MtZoa” (Rota-Stabelli et al. 2009), “mtREV24” (Adachi and
Hasegawa 1996), “VT” (Müller and Vingron 2000),“RtREV”, “HIVw” (Nickle
et al. 2007), “HIVb” (Nickle et al. 2007), “FLU” (Dang et al. 2010),
“Blosum62”(Henikoff and Henikoff 1992), “Dayhoff_DCMut” (Kosiol and
Goldman 2005) and “JTT-DCMut” (Kosiol and Goldman 2005)) or can be
estimated with `optim.pml`. For example Mathews et al. (2010) used this
function to estimate a phytochrome amino acid transition matrix.

We will now show how to estimate a rate matrix with different transition
($`\alpha`$) and transversion ratio ($`\beta`$) and a fixed rate to the
gap state ($`\gamma`$) - a kind of Kimura two-parameter model (K81) for
nucleotide data with gaps as fifth state (see table 1).

| a   | c          | g          | t          | \-         |     |
|-----|------------|------------|------------|------------|-----|
| a   |            |            |            |            |     |
| c   | $`\beta`$  |            |            |            |     |
| g   | $`\alpha`$ | $`\beta`$  |            |            |     |
| t   | $`\beta`$  | $`\alpha`$ | $`\beta`$  |            |     |
| \-  | $`\gamma`$ | $`\gamma`$ | $`\gamma`$ | $`\gamma`$ |     |

Tab 1. Rate matrix with 3 parameters to optimize. {.table}

If we want to fit a non-standard transition rate matrix, we have to tell
`optim.pml` which transitions in Q get the same rate. The parameter
vector subs accepts a vector of consecutive integers and at least one
element has to be zero (these get the reference rate of 1). Negative
values indicate that there is no direct transition possible and the rate
is set to zero.

``` r

library(ape)
tree <- unroot(rtree(3))
fit <- pml(tree, gapsdata3)
fit <- optim.pml(fit, optQ=TRUE, subs=c(1,0,1,2,1,0,2,1,2,2))
fit
```

    ## model: Mk 
    ## loglikelihood: -33.01 
    ## unconstrained loglikelihood: -28.43 
    ## Total tree length: 0.4314 
    ##  (expected number of substituions per site)
    ## Minimal tree length: 0.3333 
    ##  (observed substitutions per site)
    ## 
    ## Rate matrix:
    ##           a         c         g         t      -
    ## a 0.000e+00 2.584e-06 1.000e+00 2.584e-06 0.6912
    ## c 2.584e-06 0.000e+00 2.584e-06 1.000e+00 0.6912
    ## g 1.000e+00 2.584e-06 0.000e+00 2.584e-06 0.6912
    ## t 2.584e-06 1.000e+00 2.584e-06 0.000e+00 0.6912
    ## - 6.912e-01 6.912e-01 6.912e-01 6.912e-01 0.0000
    ## 
    ## Base frequencies:  
    ##   a   c   g   t   - 
    ## 0.2 0.2 0.2 0.2 0.2

Here are some conventions how the models are estimated:

If a model is supplied the base frequencies bf and rate matrix Q are
optimized according to the model (nucleotides) or the adequate rate
matrix and frequencies are chosen (for amino acids). If optQ=TRUE and
neither a model nor subs are supplied then a symmetric (optBf=FALSE) or
reversible model (optBf=TRUE, i.e. the GTR for nucleotides) is
estimated. This can be slow if the there are many character states,
e.g. for amino acids. Table 2 shows how parameters are optimized and the
number of parameters to estimate. The elements of the vector subs
correspond to $`\alpha, \dots, \eta`$ in equation (1)

| model | optQ  | optBf | subs                    | df  | Reference               |
|-------|-------|-------|-------------------------|-----|-------------------------|
| JC    | FALSE | FALSE | $`c(0, 0, 0, 0, 0, 0)`$ | 0   | Jukes and Cantor (1969) |
| F81   | FALSE | TRUE  | $`c(0, 0, 0, 0, 0, 0)`$ | 3   | Felsenstein (1981)      |
| K80   | TRUE  | FALSE | $`c(0, 1, 0, 0, 1, 0)`$ | 1   | Kimura (1980)           |
| HKY   | TRUE  | TRUE  | $`c(0, 1, 0, 0, 1, 0)`$ | 4   | Hasegawa et al. (1985)  |
| TrNe  | TRUE  | FALSE | $`c(0, 1, 0, 0, 2, 0)`$ | 2   |                         |
| TrN   | TRUE  | TRUE  | $`c(0, 1, 0, 0, 2, 0)`$ | 5   | Tamura and Nei (1993)   |
| TPM1  | TRUE  | FALSE | $`c(0, 1, 2, 2, 1, 0)`$ | 2   |                         |
| K81   | TRUE  | FALSE | $`c(0, 1, 2, 2, 1, 0)`$ | 2   |                         |
| TPM1u | TRUE  | TRUE  | $`c(0, 1, 2, 2, 1, 0)`$ | 5   |                         |
| TPM2  | TRUE  | FALSE | $`c(1, 2, 1, 0, 2, 0)`$ | 2   |                         |
| TPM2u | TRUE  | TRUE  | $`c(1, 2, 1, 0, 2, 0)`$ | 5   |                         |
| TPM3  | TRUE  | FALSE | $`c(1, 2, 0, 1, 2, 0)`$ | 2   |                         |
| TPM3u | TRUE  | TRUE  | $`c(1, 2, 0, 1, 2, 0)`$ | 5   |                         |
| TIM1e | TRUE  | FALSE | $`c(0, 1, 2, 2, 3, 0)`$ | 3   |                         |
| TIM1  | TRUE  | TRUE  | $`c(0, 1, 2, 2, 3, 0)`$ | 6   |                         |
| TIM2e | TRUE  | FALSE | $`c(1, 2, 1, 0, 3, 0)`$ | 3   |                         |
| TIM2  | TRUE  | TRUE  | $`c(1, 2, 1, 0, 3, 0)`$ | 6   |                         |
| TIM3e | TRUE  | FALSE | $`c(1, 2, 0, 1, 3, 0)`$ | 3   |                         |
| TIM3  | TRUE  | TRUE  | $`c(1, 2, 0, 1, 3, 0)`$ | 6   |                         |
| TVMe  | TRUE  | FALSE | $`c(1, 2, 3, 4, 2, 0)`$ | 4   |                         |
| TVM   | TRUE  | TRUE  | $`c(1, 2, 3, 4, 2, 0)`$ | 7   |                         |
| SYM   | TRUE  | FALSE | $`c(1, 2, 3, 4, 5, 0)`$ | 5   | Zharkikh (1994)         |
| GTR   | TRUE  | TRUE  | $`c(1, 2, 3, 4, 5, 0)`$ | 8   | Tavaré (1986)           |

Tab 2. DNA models available in phangorn. {.table}

### Predefined models for user defined data

So far there are 4 models which are just a generalization from
nucleotide models allowing different number of states. In many cases
only the equal rates (ER) model will be appropriate.

| DNA | USER |
|-----|------|
| JC  | ER   |
| F81 | FREQ |
| SYM | SYM  |
| GTR | GTR  |

Tab 2: Build in models which are available for USER defined data.
{.table}

There is an additional model ORDERED, which assumes ordered characters
and only allows to switch between neighboring states. Table 3 show the
corresponding rate matrix.

| a   | b   | c   | d   | e   |     |
|-----|-----|-----|-----|-----|-----|
| a   |     |     |     |     |     |
| b   | 1   |     |     |     |     |
| c   | 0   | 1   |     |     |     |
| d   | 0   | 0   | 1   |     |     |
| e   | 0   | 0   | 0   | 1   |     |

Tab 3: Rate matrix for “ORDERED” model with 5 states. {.table}

## Codon substitution models

A special case of the transition rates are codon models. *phangorn* now
offers the possibility to estimate the $`d_N/d_S`$ ratio (sometimes
called ka/ks), for an overview see (Yang 2014). These functions extend
the option to estimate the $`d_N/d_S`$ ratio for pairwise sequence
comparison as it is available through the function `kaks` in *seqinr*.
The transition rate between between codon $`i`$ and $`j`$ is defined as
follows:

``` math
q_{ij}=\left\{
    \begin{array}{l@{\quad}l}
         0 & \textrm{if i and j differ in more than one position} \\
         \pi_j & \textrm{for synonymous transversion} \\
         \pi_j\kappa & \textrm{for synonymous transition} \\
         \pi_j\omega & \textrm{for non-synonymous transversion} \\
         \pi_j\omega\kappa & \textrm{for non-synonymous transition}
    \end{array}
    \right. \nonumber
```

where $`\omega`$ is the $`d_N/d_S`$ ratio, $`\kappa`$ the transition
transversion ratio and $`\pi_j`$ is the the equilibrium frequency of
codon $`j`$. For $`\omega\sim1`$ the amino acid change is neutral, for
$`\omega < 1`$ purifying selection and $`\omega > 1`$ positive
selection.

Here we use a data set from and follow loosely the example in Bielawski
and Yang (2005). We first read in an alignment and phylogenetic tree for
45 sequences of the nef gene in the Human HIV-2 Genome using
`read.phyDat` function.

``` r

fdir <- system.file("extdata/trees", package = "phangorn")
hiv_2_nef <- read.phyDat(file.path(fdir, "seqfile.txt"), format="sequential")
tree <- read.tree(file.path(fdir, "tree.txt"))
```

With the tree and data set we can estimate currently 3 different site
models:

1.  The M0 model with a constant $`\omega`$, where $`\omega`$ estimates
    the average over all sites of the alignment. M0 does not allow for
    distinct $`\omega`$ and identifies classes, therefore we will not
    retrieve any information regarding positive selection.  
2.  The M1a or nearly neutral model estimates two different $`\omega`$
    value classes ($`\omega=1`$ & $`\omega<1`$).
3.  The M2a or positive selection model estimates three different
    classes of $`\omega`$ (negative selection $`\omega<1`$, neutral
    selection $`\omega=1`$, positive selection $`\omega>1`$). One can
    use a likelihood ratio test to compare the M1a and M2a to for
    positive selection.

``` r

cdn <- codonTest(tree, hiv_2_nef)
cdn
```

    ##   model Frequencies  estimate logLik  df   AIC   BIC  dnds_0 dnds_1 dnds_2
    ## 1    M0        F3x4 empirical  -9773  98 19741 20087 0.50486     NA     NA
    ## 2   M1a        F3x4 empirical  -9313  99 18824 19168 0.06281      1     NA
    ## 3   M2a        F3x4 empirical  -9244 101 18689 19040 0.05551      1  2.469
    ##      p_0    p_1    p_2  tstv
    ## 1 1.0000     NA     NA 4.418
    ## 2 0.5563 0.4437     NA 4.364
    ## 3 0.5227 0.3617 0.1156 4.849

Currently the choice of site models is limited to the three models
mentioned above and are no branch models implemented so far.

We can identify sites under positive selection using the Na”ive
empirical Bayes (NEB) method of Yang and Nielsen (1998):
``` math
P(\omega|x_h) = \frac{P(X_h|\omega_i)p_i}{P(X_h)} =
\frac{P(X_h|\omega_i)p_i}{\sum_j P(X_h|\omega_j)p_j}
```

``` r

plot(cdn, "M1a")
```

![Posterior probability of the rate class for each amino
acid](AdvancedFeatures_files/figure-html/plot_codon-1.png)

Posterior probability of the rate class for each amino acid

``` r

plot(cdn, "M2a")
```

![Posterior probability of the rate class for each amino
acid](AdvancedFeatures_files/figure-html/plot_codon-2.png)

Posterior probability of the rate class for each amino acid

A lot if implementations differ in the way the codon frequencies are
derived. The M0 model can be also estimated using `pml` and `optim.pml`
functions. There are several ways to estimate the codon frequencies
$`\pi_j`$. The simplest model is to assume they have equal frequencies
(=1/61). A second is to use the empirical codon frequencies, either
computed using `baseFreq` or using the argument `bf="empirical"` in
`pml`. This is usually not really good as some codons are rare and have
a high variance. One can estimate the frequencies from nucleotide
frequencies with the F1x4 model. Last but not least the frequencies can
be derived from the base frequencies at each codon position, the F3x4
model is set by the argument `bf="F3x4"`.

``` r

treeM0 <- cdn$estimates[["M0"]]$tree # tree with edge lengths
M0 <- pml(treeM0, dna2codon(hiv_2_nef), bf="F3x4")
M0 <- optim.pml(M0, model="codon1")
M0
```

    ## model: codon1 
    ## loglikelihood: -9773 
    ## unconstrained loglikelihood: -1372 
    ## Total tree length: 7.96 
    ##  (expected number of substituions per site)
    ## Minimal tree length: 6.444 
    ##  (observed substitutions per site)
    ## dn/ds: 0.5049 
    ## ts/tv: 4.418 
    ## Freq: F3x4

For the F3x4 model can optimize the codon frequencies setting the option
to `optBf=TRUE` in `optim.pml`.

``` r

M0_opt <- optim.pml(M0, model="codon1", optBf=TRUE)
M0_opt
```

    ## model: codon1 
    ## loglikelihood: -9668 
    ## unconstrained loglikelihood: -1372 
    ## Total tree length: 7.905 
    ##  (expected number of substituions per site)
    ## Minimal tree length: 6.444 
    ##  (observed substitutions per site)
    ## dn/ds: 0.51 
    ## ts/tv: 4.581 
    ## Freq: F3x4

## Session info

    ## R version 4.6.2 (2026-10-29)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] phangorn_3.0.0.1 ape_5.8-1       
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] Matrix_1.7-6        future.apply_1.21.0 jsonlite_2.0.0     
    ##  [4] compiler_4.6.2      Rcpp_1.1.2          parallel_4.6.2     
    ##  [7] jquerylib_0.1.4     globals_0.20.0      systemfonts_1.3.6  
    ## [10] textshaping_1.1.0   yaml_2.3.12         fastmap_1.2.0      
    ## [13] lattice_0.23-1      R6_2.6.1            generics_0.1.4     
    ## [16] igraph_2.3.4        knitr_1.52          htmlwidgets_1.6.4  
    ## [19] backports_1.5.1     checkmate_2.3.4     future_1.83.0      
    ## [22] desc_1.4.3          bslib_0.12.0        rlang_1.3.0        
    ## [25] cachem_1.1.0        xfun_0.63           fs_2.1.0           
    ## [28] sass_0.5.0          otel_0.3.0          cli_3.6.6          
    ## [31] progressr_1.1.0     pkgdown_2.2.1       magrittr_2.0.5     
    ## [34] digest_0.6.39       grid_4.6.2          lifecycle_1.0.5    
    ## [37] nlme_3.1-171        evaluate_1.0.5      listenv_1.1.0      
    ## [40] codetools_0.2-20    ragg_1.6.0          parallelly_1.50.0  
    ## [43] rmarkdown_2.32      pkgconfig_2.0.3     tools_4.6.2        
    ## [46] htmltools_0.5.9

## References

Abascal, Federico, David Posada, and Rafael Zardoya. 2007. “MtArt: A New
Model of Amino Acid Replacement for Arthropoda.” *Molecular Biology and
Evolution* 24 (1): 1–5.

Adachi, Jun, and Masami Hasegawa. 1996. “Model of Amino Acid
Substitution in Proteins Encoded by Mitochondrial DNA.” *Journal of
Molecular Evolution* 42 (4): 459–68.

Adachi, Jun, Peter J Waddell, William Martin, and Masami Hasegawa. 2000.
“Plastid Genome Phylogeny and a Model of Amino Acid Substitution for
Proteins Encoded by Chloroplast DNA.” *Journal of Molecular Evolution*
50 (4): 348–58.

Bielawski, Joseph P., and Ziheng Yang. 2005. “Maximum Likelihood Methods
for Detecting Adaptive Protein Evolution.” In *Statistical Methods in
Molecular Evolution*. Springer New York.
<https://doi.org/10.1007/0-387-27733-1_5>.

Dang, Cuong Cao, Quang Si Le, Olivier Gascuel, and Vinh Sy Le. 2010.
“FLU, an Amino Acid Substitution Model for Influenza Proteins.” *BMC
Evolutionary Biology* 10 (1): 99.

Dayhoff, Margaret, R Schwartz, and B Orcutt. 1978. “A Model of
Evolutionary Change in Proteins.” *Atlas of Protein Sequence and
Structure* 5: 345–52.

Felsenstein, Joseph. 1981. “Evolutionary Trees from DNA Sequences: A
Maxumum Likelihood Approach.” *Journal of Molecular Evolution* 17:
368–76.

Hasegawa, Masami, Hirohisa Kishino, and Taka-aki Yano. 1985. “Dating of
the human-ape splitting by a molecular clock of mitochondrial DNA.”
*Journal of Molecular Evolution* 22 (2): 160–74.
<https://doi.org/10.1007/BF02101694>.

Henikoff, Steven, and Jorja G Henikoff. 1992. “Amino Acid Substitution
Matrices from Protein Blocks.” *Proceedings of the National Academy of
Sciences* 89 (22): 10915–19.

Jones, David T, William R Taylor, and Janet M Thornton. 1992. “The Rapid
Generation of Mutation Data Matrices from Protein Sequences.”
*Bioinformatics* 8 (3): 275–82.

Jukes, Thomas H., and Charles R. Cantor. 1969. “{CHAPTER} 24 - Evolution
of Protein Molecules.” In *Mammalian Protein Metabolism*, edited by H.
N. Munro. Academic Press.

Kimura, Motoo. 1980. “A Simple Method for Estimating Evolutionary Rates
of Base Substitutions Through Comparative Studies of Nucleotide
Sequences.” *Journal of Molecular Evolution* 16 (2): 111–20.

Kosiol, Carolin, and Nick Goldman. 2005. “Different Versions of the
Dayhoff Rate Matrix.” *Molecular Biology and Evolution* 22 (2): 193–99.
<https://doi.org/10.1093/molbev/msi005>.

Le, Si Quang, and Olivier Gascuel. 2008. “An Improved General Amino Acid
Replacement Matrix.” *Molecular Biology and Evolution* 25 (7): 1307–20.

Mathews, S., M. D. Clements, and M. A. Beilstein. 2010. “A Duplicate
Gene Rooting of Seed Plants and the Phylogenetic Position of Flowering
Plants.” *Phil. Trans. R. Soc. B* 365: 383–95.

Müller, Tobias, and Martin Vingron. 2000. “Modeling Amino Acid
Replacement.” *Journal of Computational Biology* 7 (6): 761–76.
<https://doi.org/10.1089/10665270050514918>.

Nickle, David C, Laura Heath, Mark A Jensen, Peter B Gilbert, James I
Mullins, and Sergei L Kosakovsky Pond. 2007. “HIV-Specific Probabilistic
Models of Protein Evolution.” *PloS One* 2 (6): e503.

Rota-Stabelli, Omar, Ziheng Yang, and Maximilian J. Telford. 2009.
“MtZoa: A General Mitochondrial Amino Acid Substitutions Model for
Animal Evolutionary Studies.” *Molecular Phylogenetics and Evolution* 52
(1): 268–72.
https://doi.org/<https://doi.org/10.1016/j.ympev.2009.01.011>.

Schliep, Klaus Peter. 2011. “Phangorn: Phylogenetic Analysis in R.”
*Bioinformatics* 27 (4): 592–93.
<https://doi.org/10.1093/bioinformatics/btq706>.

Tamura, Koichiro, and Masatoshi Nei. 1993. “Estimation of the Number of
Nucleotide Substitutions in the Control Region of Mitochondrial DNA in
Humans and Chimpanzees.” *Molecular Biology and Evolution* 10 (3):
512–26.

Tavaré, Simon. 1986. “Some Probabilistic and Statistical Problems in the
Analysis of DNA Sequences.” *Lectures on Mathematics in the Life
Sciences*, no. 17: 57–86.

Warnow, Tandy. 2012. “Standard Maximum Likelihood Analyses of Alignments
with Gaps Can Be Statistically Inconsistent.” *PLOS Currents Tree of
Life*.

Whelan, Simon, and Nick Goldman. 2001. “A General Empirical Model of
Protein Evolution Derived from Multiple Protein Families Using a
Maximum-Likelihood Approach.” *Molecular Biology and Evolution* 18 (5):
691–99.

Yang, Ziheng. 2014. *Molecular Evolution: A Statistical Approach*.
Oxford University Press.

Yang, Ziheng, and Rasmus Nielsen. 1998. “Synonymous and Nonsynonymous
Rate Variation in Nuclear Genes of Mammals.” *Journal of Molecular
Evolution* 46 (4): 409–18. <https://doi.org/10.1007/PL00006320>.

Zharkikh, Andrey. 1994. “Estimation of Evolutionary Distances Between
Nucleotide Sequences.” *Journal of Molecular Evolution* 39 (3): 315–29.
