# Load & install packages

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

To demonstrate the usage of spVC, we use the code below to generate a synthetic spatial transcriptomics dataset. The observed spatial locations and spot-level covariates (cell-type proportions in this example) were sampled from a real dataset. 

```{r}
# input ----
k <- 5000 # number of spots in the simulated data
gene.size <- 5000 # number of genes for each gene group (four group in total as described in the spVC article)

# generate random dataset ----
data(locations)
head(locations)
data(Z)
head(Z)

set.seed(2023)
data.sample <- data.simulation(gene.size, k, locations, Z)
```
The simulated data is stored in the `data.sample` object, and now we have the three inputs needed by spVC. `sample` is the read count matrix where rows represent genes and columns represent cells/spots. `S` is a two column matrix where rows represent cells/spots and columns represent spatial coordinates. `Z` is the covariate matrix where rows represent cells/spots and columns represent covariates. In this example,  `Z` contains the proportions of four cell types in different spots. Note that the cell/spot order should be the same in `sample`, `S`, and `Z`.
```{r}
X <- data.sample$Z
S <- data.sample$S
sample <- data.sample$sample
```

# Construct triangulation to fit the spVC model

spVC uses bivariate spline over triangulation (BPST) in its estimation process, so we need to create a triangulation of the spatial domain before running spVC. We use the simulated data as an example to introduce how to prepare the triangulation. First, we need to visualize the spots.
```{r}
# step 1: Plot cell locations.
plot(S[, 1], S[, 2], pch = ".")
```
<img src="https://github.com/shanyu-stat/spVC/assets/105597533/eb37f12c-3c91-4822-80ca-67349925c97f" width="40%" >

Second, we select the boundary points of the spatial domain of interest, using the `identify` function.
Note that `identify` is an interactive function. We need to click the selected boundary points in the counterclockwise/clockwise order and then use the esc button to finish the interactive process. Please refer to the video below for a visual demonstration of this procedure.
```{r}
# step 2: use identify() function to identify the boundary.
boundary.idx <- identify(S, order = TRUE)
mouse.cerebellum.boundary <- S[boundary.idx$ind[order(boundary.idx$order)], ]
points(mouse.cerebellum.boundary, type = "l", col = "blue")
```

https://github.com/shanyu-stat/spVC/assets/105597533/0bae8616-2570-47ca-b6ee-4adb7938b457

For the remaining of this tutorial, we load the pre-selected boundary points, which is stored in the package. 
```{r}
data(mouse.cerebellum.boundary)
```

Third, we need to create triangulation based on the boundary. In `TriMesh`, `n` is an integer parameter controlling the fineness of the triangulation. As `n` increases, the fineness increases. We recommend starting with rough triangulation. Usually, `n = 2` seems to be a good choice. If `TriMesh` takes more than 5 minutes to run, users can consider increasing the value of `n`.
```{r}
# step 3: TriMesh is used to create triangulation.
Tr.cell <- TriMesh(mouse.cerebellum.boundary, n = 2) 
V <- as.matrix(Tr.cell$V)
Tr <- as.matrix(Tr.cell$Tr)
```
<img src="https://github.com/shanyu-stat/spVC/assets/105597533/0096ced6-5b6e-4ac1-bc03-a80c7c004c99" width="40%" >

We use the generated `V` and `Tr` in the spVC modeling.

# Fit the spVC models

We fit the spVC models using the function `test.spVC`. The first five parameters are used to specify inputs as introduced above. `para.cores` specifies the number of cores used for parallel computation. `filter.min.nonzero` is a filtering parameter, and only genes detected in more than `filter.min.nonzero` spots are tested.

```{r}
simu.results <- test.spVC(Y = sample, X = X, S = S, V = V, Tr = Tr,
                        para.cores = 2, filter.min.nonzero = 100)
```

# Explain results of spVC

Now, let us check the results. For convenience, we have saved the results in the package, which can be loaded using the code below.

```{r}
data(simu.results)
names(simu.results)
```

Results for the reduced model (without spatially varying coefficients of covariates) are saved in `simu.results$results.constant`. It's a list with every element corresponding to one gene.

$$g(\mu(x_i, s_i)) = \log\ell_i + \beta_0 + \gamma_0(s_i) + \sum_j x_{ij}\beta_j.$$

For example, the results of gene1 can be extracted with the code below. For each gene, the results are summarized in a list, where `$p.value` provides the p values of $\beta_0, \beta_j$ and $\gamma_0(s_i)$.


```{r}
simu.results$results.constant$gene1
```

Results for the full model (with spatially varying coefficients of covariates) are saved in `simu.results$results.varying`. Note that the full model is only fitted on genes with significant $\gamma_0(s_i)$ and constant effects of covariates. 

$$g(\mu(x_i, s_i)) = \log\ell_i + \beta_0 + \gamma_0(s_i) + \sum_j x_{ij}\beta_j + \sum_j x_{ij}\gamma_j(s_i).$$

```{r}
length(simu.results$results.varying)
```

For example, the results of gene15030 can be extracted with the code below. For each gene, the results are summarized in a list, where `$p.value` provides the p values of $\beta_0, \beta_j, \gamma_0(s_i)$ and $\gamma_j(s_i)$.

```{r}
simu.results$results.varying$gene15030
```

We can also use the spVC results to quantify and visualize the spatial effects. To this end, we need to use the `$coeff.gamma` element, which is a matrix whose first column is for $\hat\gamma_0()$ and the remaining columns are for significant $\hat\gamma_j()$. For the calculation, we need to specify the spatial locations (`coord.grid`) on which $\hat\gamma_0()$ or $\hat\gamma_j()$ is evaluated. The choice is problem-dependent; in this example, we just use a grid. `coord.grid` should be a matrix with two columns, and each row specifies one spatial location.

```{r}
x.grid <- seq(min(mouse.cerebellum.boundary[, 1]), 
  max(mouse.cerebellum.boundary[, 1]), length.out = 50)
y.grid <- seq(min(mouse.cerebellum.boundary[, 2]), 
  max(mouse.cerebellum.boundary[, 2]), length.out = 50)
coord.grid <- expand.grid(x.grid, y.grid)
```

Then, we calculate the spatial functions for the locations specified in `coord.grid`, based on the estimated coefficients by spVC.

```{r}
coef.matrix <- simu.results$results.varying$gene15030$coeff.gamma
gamma.grid <- eval.spVC(coef.matrix, coord.grid, V, Tr, simu.results$BQ2.center.est)
```


```{r}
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

<img src="https://github.com/shanyu-stat/spVC/assets/105597533/34266d65-9f4d-4700-b8b2-2e232c3011e5" width="30%" >
<img src="https://github.com/shanyu-stat/spVC/assets/105597533/e8fee5ed-b17c-470c-8ba7-3fd8dc75e6be" width="30%" >
<img src="https://github.com/shanyu-stat/spVC/assets/105597533/f00ad65f-685b-4dc3-a91c-45aa1700d5f8" width="30%" >

