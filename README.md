# Spatial Clustering of Mortality Risk — A Comparative Analysis

This project provides a self-contained, accessible demonstration of **spatial cluster detection for mortality data**, applied to simulated data based on the municipalities of the Province of Padua (Italy).

Four methods are implemented and compared: K-means, Gaussian Mixture Models, a spatial scan statistic (DClusterm), and a novel two-stage approach combining DClusterm with BYM2 spatial smoothing. The goal is to show, in a simple and reproducible setting, how different clustering strategies behave in the presence of a known, planted mortality cluster.

> **Related paper:** Bovo, E., Belloni, P., Sottosanti, A., & Boccuzzo, G. (2025). A model-based scan statistic with enhanced specificity for detecting spatial clusters of high mortality risk. *Environmental and Ecological Statistics*, 32, 1489–1518. https://doi.org/10.1007/s10651-025-00684-4

---

## Repository structure

```
spatial-clustering-analysis/
│
├── README.md
├── R/
│   ├── simulate_map.R        # map simulation (BYM2-based)
│   └── spatial_clustering.R  # cluster detection methods
├── data/
│   └── PaduaMap_and_AdjMatrix.Rdata  # simulated spatial data (no real personal data)
└── results/
    ├── true_cluster.png
    ├── SMR.png
    ├── kmeans_K2.png
    ├── mclust.png
    ├── dclusterm.png
    └── dclusterm_topdown.png
```

---

## How to run

Run the two scripts **in order**:

1. `R/simulate_map.R` — simulates a spatial risk surface using a BYM2-inspired model, plants a true contiguous mortality cluster, and saves `simulated_map.Rdata`
2. `R/spatial_clustering.R` — loads the simulated map and applies four cluster detection methods, comparing their output against the true cluster

---

## Methods overview

### Simulation

The map is simulated under a Poisson log-linear model:

$$Y_i \sim \text{Poisson}(E_i \cdot \theta_i), \quad \log(\theta_i) = \beta_0 + u_i + v_i + \delta z_i + \gamma r_i$$

where $u_i$ is a spatially structured (ICAR) random effect, $v_i$ is unstructured noise, $z_i$ is the binary cluster indicator, and $r_i$ flags random scattered excess areas. This follows the BYM2 parameterisation (Riebler et al., 2016).

### Clustering methods

**K-means** (K=2 and K=3) - non-spatial baseline, operates on the raw Standardised Mortality Ratio (SMR) values only.

**Gaussian Mixture Models** (`mclust`) - model-based clustering; the number of components and covariance structure are selected via BIC.

**DClusterm** - spatial scan statistic embedded in a Poisson GLM framework (Gómez-Rubio et al., 2019). Scans all municipalities as candidate cluster centres.

**DClusterm Top-Down** *(proposed method)* - two-stage approach: BYM2 is first fitted via INLA to smooth the risk surface; only areas with a significantly elevated posterior RR (95% credible interval entirely above 1) are retained as candidate centres for DClusterm. This reduces the search space and improves specificity.

### Evaluation

All methods are evaluated using the **Rand index**, which measures agreement between the detected cluster assignment and the known ground truth $z$.

---

## Results

### True cluster and SMR

| True cluster | SMR |
|:---:|:---:|
| ![True cluster](results/true_cluster.png) | ![SMR](results/SMR.png) |

*The true cluster and the SMRs are simulated. The true cluster is formed by 12 areas and the SMRs show that also other areas in the map are at high risk.*

---

### K-means (K=2)

![K-means K=2](results/kmeans_K2.png)

*K-means with K=2 finds the cluster, but adding 2 other areas to it, even though they were not at significant higher risk. It also wrongly classified as cluster some of the single areas inserted on purpose as at risk on the simulation. Rand index is 0.812. K-means with K=3 performs bad, with Rand index equal to 0.533.*

---

### Gaussian Mixture Models (mclust)

![mclust](results/mclust.png)

*mclust finds the cluster, but formed by only 6 areas, half of the ones in the true cluster. It also adds to the cluster 4 single areas around the map, but far away from the true cluster. The Rand index is 0.827.*

---

### DClusterm

![DClusterm](results/dclusterm.png)

*DClusterm finds correctly the true cluster with a mortality risk of 1.351 (1.270, 1.437) times higher than the mortality in the rest of the map, with Rand index equal to 1.*

---

### DClusterm Top-Down

![DClusterm Top-Down](results/dclusterm_topdown.png)

*DClusterm Top-Down finds correctly the true cluster, as the original DClusterm, but in less time, thanks to the smarter initialisation.*

---

## Data

`PaduaMap_and_AdjMatrix.Rdata` contains:
- the spatial map of the 106 areas of the Province of Padua
- the binary adjacency matrix encoding neighbourhood relationships
- simulated expected death counts (toy denominators — not real data)

Municipality boundaries and population counts are publicly available. All other variables are fully simulated and contain no personal or sensitive information.

---

## Requirements

R (≥ 4.0) with the following packages:

```r
install.packages(c("tidyverse", "sp", "sf", "SpatialEpi", "patchwork",
                   "mclust", "DClusterm", "LaplacesDemon", "fossil"))

# INLA must be installed separately:
install.packages("INLA", repos = c(getOption("repos"),
                 INLA = "https://inla.r-inla-download.org/R/stable"))
```

---

## References

Bovo, E., Belloni, P., Sottosanti, A., & Boccuzzo, G. (2025). A model-based scan statistic with enhanced specificity for detecting spatial clusters of high mortality risk. *Environmental and Ecological Statistics*, 32, 1489–1518. https://doi.org/10.1007/s10651-025-00684-4

Gómez-Rubio, V., Moraga, P., Molitor, J. & Rowlingson, B. (2019). DClusterm: Model-Based Detection of Disease Clusters. *Journal of Statistical Software*, 90:1–26. doi: 10.18637/jss.v090.i14.

Riebler, A., Sørbye, S. H., Simpson, D., & Rue, H. (2016). An intuitive Bayesian spatial model for disease mapping that accounts for scaling. *Statistical Methods in Medical Research*, 25(4), 1145–1165.