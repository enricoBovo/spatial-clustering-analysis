library(tidyverse)
library(sp)
library(INLA)
library('sf')
library(SpatialEpi)
library(patchwork)

# ==============================================================================
# ==========================  SPATIAL CLUSTERING  ==============================
# ==============================================================================

# Load the simulated map produced by simulate_map.R
# (contains map1 with ObsSim, TetaSim, z, SMR, and the adjacency matrix adjMatr)
load("simulated_map.Rdata")

# TRUE SIMULATED CLUSTER
mapvariable(map1$z, map1, main="True Cluster", lower=0, upper=2)
mapvariable(map1$SMR, map1, main="SMR")

# ==============================  K-MEANS  =====================================
# K-means is a non-spatial method: it ignores the geographic structure and
# clusters areas based solely on their SMR value.

# --- K = 2 clusters ---
y <- map1$SMR
KK <- kmeans(y, centers = 2)
plot(map1, col=KK$cluster+4, main="Clustering with k-means")
legend("bottomright", c("Cluster 1","Cluster 2"), col=5:6, pch=18, cex=1.1)
# Rand index measures agreement between detected clusters and the true cluster indicator z
# (values close to 1 = good agreement, close to 0.5 = chance level)
fossil:::rand.index(map1$z, KK$cluster)

# --- K = 3 clusters ---
KK2 <- kmeans(y, centers = 3)
plot(map1, col=KK2$cluster+4, main="Clustering with k-means")
legend("bottomright", c("Cluster 1","Cluster 2","Cluster 3"), col=5:7, pch=18, cex=1)
fossil:::rand.index(map1$z, KK2$cluster)

# =======================  GAUSSIAN MIXTURE MODELS   ===========================
# mclust fits Gaussian mixture models and selects the number of components
# (and their covariance structure) automatically via BIC.

library(mclust)
dataBIC <- mclustBIC(y)
summary(dataBIC)
plot(dataBIC)     # BIC profile across model types and number of components
mod2 <- Mclust(y) # fit the best model selected by BIC
mod2$BIC
summary(mod2)
pred2 <- predict.Mclust(mod2, y) # assign each area to its most likely mixture component
plot(map1, col=pred2$classification+4, main="Clustering with mclust")
legend("bottomright", c("Cluster 1","Cluster 2"), col=5:6, pch=18, cex=1.1)
fossil:::rand.index(map1$z, pred2$classification)

# =======================  SPATIAL SCAN STATISTIC + GLM  =======================
# DClusterm implements a spatial scan statistic within a GLM framework.
# It scans over candidate centre-radius pairs and tests whether the observed
# counts inside each window significantly exceed those expected under the null.

library(DClusterm)

# Baseline (null) model: no clustering, only intercept + Poisson offset
model0 <- glm(ObsSim ~ offset(log(Denominator)) + 1, family = "poisson", data = map1)
summary(model0)

# Build the grid of candidate cluster centres using the centroid of each municipality.
# Using all municipalities as candidates = standard (unconstrained) scan.
centroids_bu <- matrix(NA, nrow(map1@data), 2)
for(i in 1:nrow(map1@data)) centroids_bu[i,] <- map1@polygons[[i]]@labpt
gc()
DCl_bu <- DetectClustersModel(map1, thegrid=centroids_bu, fractpop=1, alpha = 0.05, typeCluster = "S", R = NULL, model0 = model0, ClusterSizeContribution = "Pop")

# Remove overlapping clusters; keep only those above the minimum size threshold
clusterFin_bu <- slimknclusters(map1, DCl_bu, minsize=3)
clusterFin_bu <- clusterFin_bu[1,] # just one because of Holm-Bonferroni correction

# Retrieve the area indices belonging to each detected cluster
elements_bu <- get.stclusters(map1, clusterFin_bu)

# Assign a cluster label to each area in the map (0 = not in any cluster)
map1$cluster_bu <- 0
for(i in 1:nrow(clusterFin_bu)){
  map1$cluster_bu[elements_bu[[i]]] <- paste("cluster",i,sep="")
}
# Numeric version of the cluster label, used for colouring the map
map1$num_bu <- rep(0, nrow(map1@data))
for(i in 1:nrow(map1@data)){
  for(j in 1:nrow(clusterFin_bu)){
    if(map1$cluster_bu[i]==paste0("cluster",j)) map1$num_bu[i] = j
  }
}
plot(map1, col=map1$num_bu+5, main="Clustering with DClusterm")
legend("bottomright", c("Cluster 1","Cluster 2"), col=5:6, pch=18, cex=1.1)

# --- Estimate relative risk (RR) and 95% CI for each detected cluster ---
# For each cluster: fit a Poisson GLM with the null model's fitted values as offset;
# the coefficient of the binary cluster indicator gives log(RR) for that cluster.
ic_bu <- matrix(NA, nrow(clusterFin_bu), 3); ic_bu <- as.data.frame(ic_bu)
colnames(ic_bu) <- c("Risk","Lower_0.025","Upper_0.975")
m2 <- glm(ObsSim ~ offset(log(Denominator)) + 1, family = "poisson", data = map1)
c2 <- rep(NA, nrow(map1@data))
for(i in 1:nrow(ic_bu)){
  c2 <- ifelse(map1$cluster_bu==paste0("cluster",i),1,0)
  m3 <- glm(ObsSim ~ -1+c2, offset=log(fitted(m2)), family = "poisson", data = map1)
  ic_bu[i,] <- round(c(exp(summary(m3)$coefficients[1]),
                       exp(summary(m3)$coefficients[1]+c(-1,1)*qnorm(0.975)*summary(m3)$coefficients[2])),3)
}
ic_bu # print the estimated RR and confidence intervals

fossil:::rand.index(map1$z, map1$num_bu)

# =================  SPATIAL SCAN STATISTIC + GLM + BYM2 =======================
# This section implements the hybrid method proposed in the paper.
# Key idea: instead of scanning all n municipalities as candidate centres,
# BYM2 is first used to smooth the risk surface and identify areas with a
# significantly elevated RR. Only those areas are then passed as candidate
# centres to DClusterm. This reduces the multiple-testing burden and concentrates
# detection power where the signal is strongest.

# --- Stage 1: BYM2 spatial smoothing via INLA ---
# BYM2 (Riebler et al., 2016) fits a Poisson log-linear model with a spatially
# structured random effect. The effect is decomposed into an ICAR component
# (capturing spatial autocorrelation) and an IID component (pure noise),
# with a mixing parameter phi. PC priors are placed on the marginal precision
# and on phi to regularise the model.
g <- adjMatr
map1$re_u <- 1:nrow(map1@data) # area index used as BYM2 grouping variable
prior.try <- list(prec = list(prior = "pc.prec",param = c(0.5 / 0.31, 0.01)),
                  phi = list(prior = "pc",param = c(0.5, 2 / 3)))
formula <- ObsSim ~ f(re_u, model = "bym2", graph = g, hyper = prior.try)
# E = Denominator acts as the expected count offset (identity scale in INLA)
res <- inla(formula, family = "poisson", data = map1@data, E = Denominator, control.predictor = list(compute = TRUE))

# Extract the posterior mean and 95% credible interval of the fitted relative risk
map1$RR <- res$summary.fitted.values[, "mean"]
map1$LL <- res$summary.fitted.values[, "0.025quant"]; map1$UL <- res$summary.fitted.values[, "0.975quant"]

risks <- cbind(map1$Area,map1$RR,map1$LL,map1$UL)
colnames(risks) <- c("Municipality","RR","LL","UL"); risks <- as.data.frame(risks)
risks$RR <- as.numeric(risks$RR); risks$LL <- as.numeric(risks$LL); risks$UL <- as.numeric(risks$UL)

# Flag areas as non-significant (RR set to 0) if their 95% CI includes or falls below 1,
# i.e. no credible evidence of excess mortality
for(i in 1:nrow(risks)){
  if(risks$LL[i]<=1 & risks$UL[i]>=1) risks$RR[i]<-0
  if(risks$LL[i]<=1 & risks$UL[i]<=1) risks$RR[i]<-0
}

mapvariable(map1$RR, map1, main="Adjusted and smoothed SMR", lower=min(map1$ObsSim/map1$Denominator), upper=max(map1$ObsSim/map1$Denominator)) 
# Map showing only areas with a statistically significant excess mortality
mapvariable(risks$RR, map1, main="Areas with significant mortality excesses", lower=min(map1$ObsSim/map1$Denominator), upper=max(map1$ObsSim/map1$Denominator))

# --- Stage 2: DClusterm scan restricted to BYM2-significant centroids ---
model0 <- glm(ObsSim ~ offset(log(Denominator)) + 1, family = "poisson", data = map1)
centr <- as.numeric(rownames(risks[which(risks$RR!=0),])) # row indices of significant area
centroids <- coordinates(map1)[centr,] # their spatial coordinates
plot(map1, main="Fixed centroids"); points(centroids,cex=1.2,pch=16)

gc()
DCl_td <- DetectClustersModel(map1, thegrid=centroids, fractpop=1, alpha = 0.05, typeCluster = "S", R = NULL, model0 = model0, ClusterSizeContribution = "Pop")
clusterFin_td <- slimknclusters(map1, DCl_td, minsize=3)
elements_td <- get.stclusters(map1, clusterFin_td)

# Assign cluster labels
map1$cluster <- 0
for(i in 1:nrow(clusterFin_td)){
  map1$cluster[elements_td[[i]]] <- paste("cluster",i,sep="")
}
map1$num <- rep(0, nrow(map1@data))
for(i in 1:nrow(map1@data)){
  for(j in 1:nrow(clusterFin_td)){
    if(map1$cluster[i]==paste0("cluster",j)) map1$num[i] = j
  }
}
mapvariable(map1$num, map1, main="Detected cluster")
plot(map1, col=map1$num+5, main="Clustering with DClusterm+BYM2")
legend("bottomright", c("Cluster 1","Cluster 2"), col=5:6, pch=18, cex=1.1)

# --- Estimate RR and 95% CI for each cluster detected by the hybrid method ---
ic_td <- matrix(NA, nrow(clusterFin_td), 3); ic_td <- as.data.frame(ic_td)
colnames(ic_td) <- c("Risk","Lower_0.025","Upper_0.975")
m2 <- glm(ObsSim ~ offset(log(Denominator)) + 1, family = "poisson", data = map1)
c2 <- rep(NA, nrow(map1@data))
for(i in 1:nrow(ic_td)){
  c2 <- ifelse(map1$cluster==paste0("cluster",i),1,0)
  m3 <- glm(ObsSim ~ -1+c2, offset=log(fitted(m2)), family = "poisson", data = map1)
  ic_td[i,] <- round(c(exp(summary(m3)$coefficients[1]),
                       exp(summary(m3)$coefficients[1]+c(-1,1)*qnorm(0.975)*summary(m3)$coefficients[2])),3)
}
ic_td # print the estimated RR and confidence intervals

fossil:::rand.index(map1$z, map1$num)