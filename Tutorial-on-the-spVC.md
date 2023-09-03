**Tutorial on the spVC based on simulation studies**
***

# Load & Install Packages

```{r}
rm(list = ls())

# required packages & source files ----
# for model estimation
library(spVC)
library(sp)
# install_github("FIRST-Data-Lab/BPST")
library(BPST)
# install_github("FIRST-Data-Lab/Triangulation")
library(Triangulation)
library(MGLM)
# for plots
library(ggplot2)
library(colorRamps)
```

# Generate random samples

In this section, we use the observed locations and cell-type proportions from human cortex data to simulate random samples for simulation studies.

```{r}
# input ----
k <- 5000 # number of cells generated from the observed cells from the mouse cerebellum data.
gene.size <- 5000 # number of gene for each simulation setting. In total, there are four settings.

# generate random dataset ----
data(locations)
head(locations)
data(Z)
head(Z)

set.seed(2023)
data.sample <- data.simulation(gene.size, k, locations, Z)

X <- data.sample$Z
S <- data.sample$S
sample <- data.sample$sample
```

# Construct triangulation to fit the spVC model

```{r}
# boundary and triangulation for bivariate spline over triangulation

# step 1: Plot cell locations.
plot(S[, 1], S[, 2], pch = ".")

# step 2: use identify() function to identify the boundary.
# boundary.idx <- identify(S, order = TRUE)
# mouse.cerebellum.boundary <- S[boundary.idx$ind[order(boundary.idx$order)], ]
# points(mouse.cerebellum.boundary, type = "l", col = "blue")

# Here, we load our boundary.
data(mouse.cerebellum.boundary)
# step 3: TriMesh is used to create triangulation.
Tr.cell <- TriMesh(mouse.cerebellum.boundary, n = 2)
V <- as.matrix(Tr.cell$V)
Tr <- as.matrix(Tr.cell$Tr)
```

# Fit the models and detect spatially varying genes

```{r}
res.model1 <- test.spVC(Y = sample, X = X, S, V, Tr,
                        para.cores = 2, filter.min.nonzero = 100)
simu.results <- res.model1
```

Now let us check the results.

```{r}
data(simu.results)
names(simu.results)
```

Results for Model $$
g\{\mu(\boldsymbol{x}_i, \boldsymbol{s}_i)\} = \log\ell_i + \beta_0 + \gamma_0(\boldsymbol{s}_i) + \sum_{j=1}^{p} x_{ij}\beta_j.
$$

```{r}
simu.results$results.constant$gene1
```

We consider 14868 genes (with significant spatial effect and constant effects of the explanatory variables) for the Model $$
g\{\mu(\boldsymbol{x}_i, \boldsymbol{s}_i)\} = \log\ell_i + \beta_0 + \gamma_0(\boldsymbol{s}) + \sum_{j=1}^{p} x_{ij}\beta_j + \sum_{j=1}^{p} x_{ij}\gamma_j(\boldsymbol{s}).
$$

```{r}
length(simu.results$results.varying)
```

Model fitting and testing results of gene 15030

```{r}
simu.results$results.varying$gene15030
```

Generates coefficient function map

```{r}
coef.matrix <- simu.results$results.varying$gene15030$coeff.gamma
x.grid <- seq(min(mouse.cerebellum.boundary[, 1]), 
  max(mouse.cerebellum.boundary[, 1]), length.out = 50)
y.grid <- seq(min(mouse.cerebellum.boundary[, 2]), 
  max(mouse.cerebellum.boundary[, 2]), length.out = 50)
coord.grid <- expand.grid(x.grid, y.grid)
gamma.grid <- eval.spVC(coef.matrix, coord.grid, V, Tr,     simu.results$BQ2.center.est)
names(mouse.cerebellum.boundary) = c("V1", "V2")

for(iter in 1:ncol(coef.matrix)){
  data <- data.frame(coord.grid, gamma.grid[, iter])
  names(data) <- c("x", "y", "value")
  value.range <- range(data$value, na.rm = TRUE)
  title <- colnames(gamma.grid)[iter]
  
  # generate plots
  p.iter <- ggplot(data = data, aes(x = x, y = y)) +
    geom_raster(aes(fill = value)) +
    scale_fill_gradient2(low = "blue", high = "red", mid = "white",
                         midpoint = 0, na.value = 'transparent') +
    coord_fixed(ratio = 1) + labs(title = title) +
    theme_bw()+theme(panel.grid.major = element_blank(),
                     panel.grid.minor = element_blank(), legend.title=element_blank(),
                     text=element_text(size = 10),legend.key.size = unit(1.5, "cm"),
                     legend.key.width = unit(0.6,"cm"),
                     legend.box.spacing = unit(0.4, "cm"),
                     legend.spacing.x = unit(0.2, 'cm')) +
    geom_polygon(data = mouse.cerebellum.boundary, aes(V1, V2), fill=NA, 
                 colour="black", size = 1)
  
  print(p.iter)
}
```
