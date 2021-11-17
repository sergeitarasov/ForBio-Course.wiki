Welcome to the ForBio Course wiki for modeing discrete traits!

To run the exercise you need to have [R](https://www.r-project.org/) and [RStudio](https://www.rstudio.com/) preinstalled.
Also, instal the required packages by running the following code from within Rstudio:
```{r}
install.packages(c("corHMM", "phytools")
library("corHMM")
library("phytools")
```


# Exercise 1. Model Selection and Ancestral State Reconstruction

**Aim:** Test if a simulated character evolves under symmetric or asymmetric Markov model
     using AIC. Reconstruct its ancestral states

**Instruction:**
1. Simulate tree
2. Simulate character evolution under asymmetric model
3. Fit symmetric and assymetric model
4. Compare models using AIC



## 1. Simulate tree
Simulate tree using pure birth process

```{r}
tree<-pbtree(n=200, scale=100, b=1, d=0)
plot(tree)
```

