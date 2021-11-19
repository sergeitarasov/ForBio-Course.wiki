Welcome to the ForBio Course wiki for modeing discrete traits!

This tutorial offers two Exercises that demonstrate ancestral state reconstruction and model comparison.

To run the exercise you need to have [R](https://www.r-project.org/) and [RStudio](https://www.rstudio.com/) preinstalled.
Also, instal the required packages by running the following code from within Rstudio:

```{r}
install.packages(c("corHMM", "phytools")
library("corHMM")
library("phytools")
```


# Exercise 1. Model Selection and Ancestral State Reconstruction

**Aim:** Reconstruct *ancestral states* (ANS) of character evolution. Compare models using 
statistical modeling selection criteria (AIC).

**Instruction:**
1. Simulate tree.
2. Simulate character evolution on the tree under `M0` (asymmetric model).
3. Fit two models to data (`M0`: asymmetric and `M1`: symmetric). Reconstruct ancestral states.
4. Compare models using AIC.



## 1. Simulate tree
Simulate tree using pure birth process

```{r}
tree<-pbtree(n=200, scale=100, b=1, d=0)
plot(tree)
```



## 2. Simulate character evolution on the tree under asymmetric model.

For simulation character evolution you need a tree and rate matrix Q.

```{r}
# make rate matrix Q
Q <- matrix(
  c(
    -0.03, 0.03,
    0.1, -0.1
    ), 2,2, byrow = T)
Q
```

Simulate character evolution on tree using Q and plot it.

```{r}
hist <- sim.history(tree, Q, nsim=1)
plot(hist)
```

## 3. Fit two models to data. Reconstruct ancestral states. 

For running inference one needs a tree, pre-specified parametrization of rate matrix, and data (=characyter). The inference returns rates
of character evolution (Q) and character state probabilities at tree nodes.

## Inference using Symmetrical Model `M1`
```{r}
# one-rate symmetrical model
Q.Sym <- matrix(
  c(
    NA, 1,
    1, NA
  ), 2,2, byrow = T)
Q.Sym

# Inference
taxa <- cbind(hist$tip.label, hist$states)
Recon_Q.Sim <- rayDISC(hist, taxa, rate.mat=Q.Sym, node.states="marginal", 
        model="ARD", root.p="maddfitz")

# infered rate matrix
Recon_Q.Sim
```

Plot ANS
```{r}
plotRECON(tree, Recon_Q.Sim$states, piecolors=c('black', 'red'), title="1-rate Model")
```


##  Inference using Asymmetrical Model (`M0`)

```{r}
# 2-rate symmetrical model
Q.Asym <- matrix(
  c(
    NA, 1,
    2, NA
  ), 2,2, byrow = T)
Q.Asym

# Inference
taxa <- cbind(hist$tip.label, hist$states)
Recon_Q.Asim <- rayDISC(hist, taxa, rate.mat=Q.Asym, node.states="marginal", 
                       model="ARD", root.p="maddfitz")

# infered rate matrix
Recon_Q.Asim

# plot ANS
plotRECON(tree, Recon_Q.Asim$states, piecolors=c('black', 'red'), title="1-rate Model")

```



##   4. Compare models using AIC.  

```{r}
# this objects contain all necessary info
Recon_Q.Sim
Recon_Q.Asim

# AIC is here
Recon_Q.Sim$AIC

# delta AIC
Recon_Q.Sim$AIC-Recon_Q.Asim$AIC
```


##   Ex. 1: Answer the Questions 

1. Which model performs better, `M0` or `M1`?
2. Does model choice affect the reconstructed state probabilities? How we can assess it?
3. Run the same simulations with varying number of tips, for example, pbtree(n=10, ...), pbtree(n=500, ...), .... 
How does number of data points affect inference?


***

# Exercise 2. Testing Correlated Character Evolution


**Aim:** Testing if two characters are subject to correlated using AIC.

**Instruction:**
1. Simulate tree.
2. Simulate character evolution on the tree under the correlated model `M0`.
3. Fit two models to data (`M0`: correlated and `M1`: uncorrelated).
4. Compare models using AIC.

For this exercise you need to source some precooked functions from the file `SMM_functions.R`; they are used for constructing amalgamated reate matrices. Copy this file from GitHub ([this link](https://github.com/sergeitarasov/ForBio-Course_2021/tree/main/R/Ex_1-2)) to you working directory and execute the code below.

```{r}
# useful functions 
source("SMM_functions.R")
```



## 1. Simulate tree.


```{r}
tree<-pbtree(n=100, scale=200)
sim.h<-sim.history(tree, Q.cor, nsim=1, anc=setNames(c(1, 0, 0, 0), colnames(Q.cor) ) )
plot(sim.h)
```


## 2. Simulate character evolution on the tree under the correlated model `M0`.

Let's make a correlated character where tail color evolution is correlated with tail shape (long, short)

```{r}
# initialize shape character
char.state<-c("L", "S")
rate.param<-c(0.1, 0.1)
TL<-init_char_matrix(char.state, rate.param, diag.as=0)
diag(TL)<-rate.param*-1
TL

# initialize color character
char.state<-c("r", "b")
rate.param<-c(0.1, 0.1)
COL<-init_char_matrix(char.state, rate.param, diag.as=0)
diag(COL)<-rate.param*-1
COL

# amalgamate two characters
Q.ind<-comb2matrices(TL, COL, controlling.state=2, name.sep="", diag.as="")
Q.ind

# make the character correlated
Q.cor <- Q.ind
Q.cor[2,4] <- 0.3
Q.cor[3,4] <- 0.3
diag(Q.cor) <- 0
diag(Q.cor) <- -rowSums(Q.cor)
Q.cor
```




                                                          
## 3. Fit two models to data (`M0`: correlated and `M1`: uncorrelated).

Let's first construct rate matrices that we will use for the ML inference
```{r}
# matrix template for inference
char.state<-c("T", "C")
rate.param<-c(1, 1)
TL<-init_char_matrix(char.state, rate.param, diag.as=0)

char.state<-c("r", "b")
rate.param<-c(1, 1)
COL<-init_char_matrix(char.state, rate.param, diag.as=0)

# uncorrelated matrix
M.equal<-comb2matrices(TL, COL,  name.sep="", diag.as="", non.rate.as=NA)
M.equal

# correlated matrix
M.corr <- M.equal
M.corr[2,4] <- 2
M.corr[3,4] <- 2
M.corr
```


### ML Inference

```{r}
# uncorrelated matrix
taxa <- cbind(hist$tip.label, sim.h$states)
out.equal <- rayDISC(sim.h, taxa, rate.mat=M.equal, node.states="marginal", model="ARD", root.p="maddfitz")

# correlated matrix
out.corr <- rayDISC(sim.h, taxa, rate.mat=M.corr, node.states="marginal", model="ARD", root.p="maddfitz")
```



## 4. Compare models using AIC.

```{r}
# our results
out.equal
out.corr 

# delta AIC
out.equal$AIC-out.corr$AIC
```


##   Ex. 2: Answer the Questions 

1. Which model is suggested by AIC: the uncorrelated or correlated one?
2. What are the differences inn Q between correlated and uncorrelated models?
3. Do you know any real life cases where evolution of discrete traits might be correlated?
