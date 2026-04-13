library(tidyverse)
library(sp)
library(INLA)
library('sf')
library(SpatialEpi)
library(patchwork)

# ==============================================================================
# ================= SIMULATION OF THE SPATIAL MAP ==============================
# ==============================================================================

set.seed(123456789)

# Load the map of Padua province with mortality information
# about deaths for major causes in the male population.
# 'adjMatr' is the binary adjacency (neighbour) matrix of the municipalities;
# 'g' is the INLA graph object derived from it, used later for BYM2.
load("PaduaMap_and_AdjMatrix.Rdata")
g <- inla.read.graph(adjMatr)
map <- PaduaMap
plot(map)

# fix the parameters for the simulation
n <- nrow(map) #number of areas
M <- 1 #number of simulated maps
areaClust <- 10 #minimum number of areas to form the cluster 
nArea <- 5 #number of "random" areas with mortality excess

# BYM2 decomposes spatial variability into:
#   - ui: structured (spatially correlated) component, drawn from an ICAR
#         distribution with precision matrix Q = (D - rho*W) / sigma2u,
#         where D = diag(rowSums(adjMatr)) is the degree matrix and W = adjMatr
#   - vi: unstructured (pure noise) component ~ N(0, sigma2v)
# rho close to 1 implies strong spatial autocorrelation.
beta0 = 0; rho = 0.999
sigma2u <- 0.003; sigma2v <- 0.0001 
vi <- rnorm(n*M, mean=0, sd=sqrt(sigma2v))
# rmvnp samples from a multivariate normal parameterised by its precision matrix
ui <- LaplacesDemon:::rmvnp(M, rep(0,n), (diag(rowSums(adjMatr))-rho*adjMatr)/sigma2u)

# Effect sizes for the cluster signal:
# delta: log-RR increase for areas belonging to the true contiguous cluster
# gamma: log-RR increase for the scattered random excess areas
delta = 0.3; gamma = 0.2
zi <- rep(0, n*M) #vector for areas in the cluster
ri <- rep(0, n*M) #vector for random areas with mortality excess

# Randomly pick a seed municipality; the cluster is initialised with that area
# and all its first-order neighbours. If the resulting cluster is smaller than
# areaClust, a new seed is resampled (rejection sampling) until the size is met.
numCl <- round(runif(M, 1, n))

for(i in 1:M){
  # Assign the seed area to the cluster
  zi[(1+n*(i-1)):(n*i)][numCl[i]] <- 1
  # Add all direct neighbours of the seed (from the adjacency matrix)
  zi[(1+n*(i-1)):(n*i)][which(map$Area %in% names(adjMatr[numCl[i],][which(adjMatr[numCl[i],]==1)]))] <- 1
  # Assign random scattered excess areas (independent of the cluster shape)
  ri[(1+n*(i-1)):(n*i)][round(runif(nArea, 0, n))] <- 1
  # Rejection step: resample seed until cluster reaches the minimum required size
  while(sum(zi[(1+n*(i-1)):(n*i)])<areaClust){
    zi[(1+n*(i-1)):(n*i)]<-rep(0,n)
    j = round(runif(1,1,n))
    zi[(1+n*(i-1)):(n*i)][j] <- 1
    zi[(1+n*(i-1)):(n*i)][which(map$Area %in% names(adjMatr[j,][which(adjMatr[j,]==1)]))] <- 1
    if(sum(zi[(1+n*(i-1)):(n*i)])>=areaClust) break
  }
}

# Compute the linear predictor (log-scale), the relative risk, and observed counts
eta <- rep(NA, n*M)     # log-relative risk (linear predictor)
Teta <- rep(NA, n*M)    # relative risk = exp(eta)
SimObs <- rep(NA, n*M)  # simulated observed death counts

for(i in 1:M){
  # Linear predictor combines:
  #   beta0           : overall intercept (baseline log-risk)
  #   ui[i,]          : spatially structured random effect (ICAR)
  #   vi[...]         : unstructured noise
  #   delta * zi[...] : elevated risk inside the true cluster
  #   gamma * ri[...] : weaker, scattered mortality excess outside the cluster
  eta[(1+n*(i-1)):(n*i)] <- beta0 + ui[i,] + vi[(1+n*(i-1)):(n*i)] + delta*zi[(1+n*(i-1)):(n*i)] + gamma*ri[(1+n*(i-1)):(n*i)] 
  # Centre eta so that the average relative risk equals 1 (keeps Teta interpretable)
  eta[(1+n*(i-1)):(n*i)] <- eta[(1+n*(i-1)):(n*i)] - mean(eta[(1+n*(i-1)):(n*i)])  
  Teta[(1+n*(i-1)):(n*i)] <- exp(eta[(1+n*(i-1)):(n*i)])
  # Simulate observed counts: Y_i ~ Poisson(E_i * theta_i),
  # where E_i = map$Denominator is the expected number of deaths (offset)
  SimObs[(1+n*(i-1)):(n*i)] <- rpois(n, map$Denominator*Teta[(1+n*(i-1)):(n*i)])
}

# Build a summary data frame for plotting: index, relative risk, cluster membership
dati <- matrix(NA, n*M, 3); dati <- as.data.frame(dati); colnames(dati) <- c("Ind","Teta","z")
dati[,1] <- seq(1, n*M, 1); dati[,2] <- Teta; dati[,3] <- zi+1
dati$z <- as.factor(dati$z) 

v=16
# Scatter plot: one dot per area, coloured by true cluster membership
p1 <- ggplot(aes(x=Ind, y=Teta, colour = z), data=dati)+geom_point()+
  scale_colour_manual(values=c("#B8B8B8","#505050"), labels=c("Not cluster","Cluster"))+
  theme_bw() + xlab("") + ylab(expression("Simulated  "*theta))+
  theme(axis.text = element_text(size=v),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        axis.title = element_text(size=v), 
        legend.title = element_blank(), 
        legend.text = element_text(size=v),
        strip.text = element_text(size=v),
        legend.key.size = unit(1, 'cm'))
# Box plot of the simulated relative risks (overall distribution)
p2 <- ggplot(aes(as.factor(rep(1,length(Teta))), Teta), data=dati)+geom_boxplot()+
  theme_bw() + xlab("") + ylab(expression("Simulated  "*theta))+
  theme(axis.text = element_text(size=v),
        axis.text.x = element_blank(),
        axis.title = element_text(size=v), 
        legend.title = element_text(size=v), 
        legend.text = element_text(size=v),
        strip.text = element_text(size=v),
        plot.title = element_text(size=v),
        legend.key.size = unit(1, 'cm'))

p1 + p2 + plot_layout(ncol = 2)

# Store simulated quantities (observed counts, true RR, cluster indicator) back into the map object
for(i in 1:M){
  assign(paste0("map", i), map)
  mapName <- paste0("map", i)
  maps <- get(mapName)
  maps$ObsSim <- SimObs[(1+n*(i-1)):(n*i)]; maps$TetaSim <- Teta[(1+n*(i-1)):(n*i)]; maps$z <- zi[(1+n*(i-1)):(n*i)]
  assign(mapName, maps)
}

# ==============================================================================
# ===========================  VISUALS  ========================================
# ==============================================================================

head(map1@data)
mapvariable(map1$TetaSim, map1)

#Area: Padua municipalities
#Denominator: simulated expected cases of death 
#Pop: population number
#ObsSim: simulated observed cases of death
#TetaSim: simulation parameter
#z: dichotomous indicator - 1: cluster, 0: otherwise

mapvariable(map1$z, map1, main="True Cluster") #plot - true cluster 
map1$SMR <- map1$ObsSim/map1$Denominator
mapvariable(map1$SMR, map1, main="SMR") #plot - standardized mortality rates (SMR)

# =========================== ADJACENCY MATRIX

adjMatr[1:10,1:10] #Padua province adjacency matrix (or neighbour matrix)
#each cell i,j indicates if area i is next to area j (1) or otherwise (0) 

# Visual check: highlight a chosen area and all its direct neighbours on the map
check_zone <- "CERVARESE SANTA CROCE"
neigh <- as.vector(colnames(adjMatr)[adjMatr[which(rownames(adjMatr) %in% check_zone),]==1])
v <- rep(0, nrow(map1))
for(i in 1:nrow(map1)){
  if(map1$Area[i] %in% neigh) v[i]<-1
  if(map1$Area[i] %in% check_zone) v[i]<-2 
}
plot(map1, col=v, main="Selected area and neighbours")

# save
save(map1, adjMatr, file = paste("simulated_map.Rdata",sep=""))
