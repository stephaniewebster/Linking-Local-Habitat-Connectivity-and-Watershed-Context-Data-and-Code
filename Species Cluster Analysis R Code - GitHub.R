### Species Cluster Analysis

setwd()

#Load packages
library(ade4)
library(adespatial)
library(vegan)
library(gclus)
library(cluster)
library(pvclust)
library(RColorBrewer)
library(labdsv)
library(rioja)
library(indicspecies)
library(dendextend)
library(vegclust)
library(colorspace)
library(agricolae)
library(picante)
library(mvpart)
library(devtools)
library(readxl)
library(ggplot2)
library(tidyverse)

#load functions
source("drawmap.R")
source("bartlett.perm.R")
source("boxplerk.R")
source("boxplert.R")
source("coldiss.R")
source("drawmap3.R")
source("hcoplot.R")
source("test.a.R")


######################## Load Data ########################

traits <- read_excel("Fish Traits - Functional Traits.xlsx")
str(traits)
summary(traits)


######################## Data Preparation ########################
trait_data <- traits %>%
  select(COMMONNAME, MAXTL, MATUAGE, LONGEVITY, FECUNDITY, SEASON)  #EURYHALINE not included because all species were 0
trait_data
str(trait_data)

# Check missing data
colSums(is.na(trait_data))


### Standardize
# Log-transform fecundity (b/c ranges from 250 -2,000,000/spans several orders of magnitude)
trait_data <- trait_data %>%
  mutate(
    FECUNDITY = log10(FECUNDITY)
  )
summary(trait_data)

#Scale all data (including log10FECUNDITY)
trait_scaled <- trait_data %>%
  select(-COMMONNAME) %>%
  scale()

# Check structure
str(trait_scaled)
# Check for missing values
colSums(is.na(trait_scaled))
# Check summary statistics after scaling
summary(trait_scaled)
# Check that variables are numeric
sapply(trait_data, is.numeric)


######################## Selecting k ########################
### Elbow Method for choosing k
set.seed(123)
wss <- numeric(10)

for (k in 1:10) {
  km <- kmeans(trait_scaled, centers = k, nstart = 25)
  wss[k] <- km$tot.withinss
}

plot(
  1:10, wss,
  type = "b",
  pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "Total within-cluster sum of squares",
  main = "Elbow Method"
)

### Silhouette Analysis for choosing k
sil_width <- numeric(9)

for (k in 2:10) {
  km <- kmeans(trait_scaled, centers = k, nstart = 25)
  sil <- silhouette(km$cluster, dist(trait_scaled))
  sil_width[k - 1] <- mean(sil[, 3])
}

plot(
  2:10, sil_width,
  type = "b",
  pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "Average silhouette width",
  main = "Silhouette Method"
)

#Numerical identification
which.max(sil_width) + 1    


######################## Comparing k=2 vs. k=3 ########################
#### k means analysis (Checked both k=2 and k=3 because best option unclear)
set.seed(123)

km2 <- kmeans(trait_scaled, centers = 2, nstart = 100)
km3 <- kmeans(trait_scaled, centers = 3, nstart = 100)

# Compare cluster sizes
km2$size
km3$size

# Compare total within-cluster variation
km2$tot.withinss
km3$tot.withinss

# Compare between-cluster variation
km2$betweenss
km3$betweenss

# Proportion of variation explained
km2$betweenss / km2$totss
km3$betweenss / km3$totss

#Calculate silhouette scores
sil2 <- silhouette(km2$cluster, dist(trait_scaled))
sil3 <- silhouette(km3$cluster, dist(trait_scaled))

mean(sil2[, 3])
mean(sil3[, 3])

round(km2$centers, 2)
round(km3$centers, 2)


######################## k-means Cluster Analysis ########################
# k=2 cluster assignments per species
cluster_assignments2 <- trait_data %>%
  mutate(
    Cluster = factor(km2$cluster)
  ) %>%
  arrange(Cluster)

cluster_assignments2

# k=3 cluster assigments per species
cluster_assignments3 <- trait_data %>%
  mutate(
    Cluster = factor(km3$cluster)
  ) %>%
  arrange(Cluster)

cluster_assignments3

### Results Notes:
# Shows Common carp as an outlier (Only species in Cluster 2 when k=3) (very long life, huge fecundity, largest body size)  
#Cluster membership shifts a bit between k=2 to k=3, not sure why (
#k=2 is essentially suckers vs everything else,
#suckers generally have distinctly longer lifespans, moderate fecundity, and moderately higher age of maturity and size
#k=3 is common carp vs, Cluster 1 vs Cluster 3) 
#Cluster 1 likely driven by increase age of maturity, higher longevity, and shorter spawning season while (More periodic/equilibrium)
#Cluster 3 have lower age of maturity, shorter lifespans, and slightly longer spawning seasons (More opportunistic)


######################## Hierarchical Clustering ########################
# Euclidean distance matrix
trait_dist <- dist(trait_scaled, method = "euclidean")

# Hierarchical clustering using Ward's method
hc <- hclust(trait_dist, method = "ward.D2")

# Plot Dendrogram
dev.new()
plot(
  hc,
  labels = trait_data$COMMONNAME,
  main = "Hierarchical Clustering of Fish Functional Traits",
  xlab = "",
  sub = "",
  cex = 0.7
)

### Highliheted Clusters (k=2)
# Calculate distance matrix
trait_dist <- dist(trait_scaled, method = "euclidean")

# Hierarchical clustering using Ward's method
hc <- hclust(trait_dist, method = "ward.D2")

# Plot Dendrogram with clusters highlighted
plot(
  hc,
  labels = trait_data$COMMONNAME,
  main = "Hierarchical Clustering of Fish Functional Traits",
  xlab = "",
  sub = "",
  cex = 0.7
)

rect.hclust(
  hc,
  k = 2,
  border = c("steelblue", "tomato")
)



### Highliheted Clusters (k=3)
# Calculate distance matrix
trait_dist <- dist(trait_scaled, method = "euclidean")

# Hierarchical clustering using Ward's method
hc <- hclust(trait_dist, method = "ward.D2")

# Plot Dendrogram with clusters highlighted
plot(
  hc,
  labels = trait_data$COMMONNAME,
  main = "Hierarchical Clustering of Fish Functional Traits",
  xlab = "",
  sub = "",
  cex = 0.7
)

rect.hclust(
  hc,
  k = 3,
  border = c("steelblue", "tomato", "green")
)


