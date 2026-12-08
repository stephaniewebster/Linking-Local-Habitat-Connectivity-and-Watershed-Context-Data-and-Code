# Constrained Ordination - dbRDA

#setwd
setwd()

#Load packages
library(cocorresp)
library(vegan)
library(FactoMineR)
library(rrcov)
library(tidyverse)
library(readxl)
library(pairwiseAdonis)

# Load functions
source("triplot.rda.R")


################### Load data ##########################
Combined_Spp_Envir_Data <- read_excel("Combined Spp Envir Data V9.xlsx")    #contains clusters, families and environmental predictors
View(Combined_Spp_Envir_Data)

spe <- Combined_Spp_Envir_Data[,c(20:38)]            #spp (20:38) can be replaced with clusters(39:40) or family (41:44)
env <- Combined_Spp_Envir_Data[,c(1,6:13, 15:19)]    #Fine_Sed not include because of nearly no variation

################## Data Preparation ####################
### General prep
#Remove SC-N4_o1 size outlier
row_to_remove <- which(Combined_Spp_Envir_Data$Pool_ID == "SC-N4-01")
Combined_Spp_Envir_Data <- Combined_Spp_Envir_Data[-row_to_remove, ]
env <- env[-row_to_remove, ]
spe <- spe[-row_to_remove, ]

#overall dataset with rows that = 0 abundance removed
Combined_Spp_Envir_Data.removed <- Combined_Spp_Envir_Data[rowSums(spe) > 0, ]

#remove rows that = 0 total abundance otherwise can't run the analysis
spe.removed <- spe[rowSums(spe) > 0, ]
spe.removed

#must do the same with envir variables for overlay
env.removed <- env[rowSums(spe) > 0, ]
env.removed

#### covert substrate and pool type to factors 
env.removed$Stream_Name <- factor(env.removed$Stream_Name)
env.removed$Pool_Type <- factor(env.removed$Pool_Type)
#env.removed$Fine_Sed <- factor(env.removed$Fine_Sed)   ## NOT needed in actual analysis but here if needed later
env.removed$Coarse_Sed <- factor(env.removed$Coarse_Sed)
env.removed$Vegetation <- factor(env.removed$Vegetation)
env.removed$`Muck/Detritus` <- factor(env.removed$`Muck/Detritus`)

str(env.removed)  

# Scale (z-score) continuous variables
env.removed_scaled <- env.removed %>%
  mutate(across(where(is.numeric), scale))
str(env.removed_scaled)

### Grouping functions
#designate sites to streams
site_group <- Combined_Spp_Envir_Data.removed$Stream_Name
site_group <- factor(site_group)

cols <- c("red", "blue", "darkgreen", "purple", "darkorange3")
shapes <- c(16, 17, 0, 18, 1)  # solid circle, triangle, square, diamond, circle

# Map colors and shapes to site groups
site_colors <- cols[site_group]
site_shapes <- shapes[site_group]


### Create confluence/non-confluence grouping variable
confluence_group <- ifelse(
  grepl("C", Combined_Spp_Envir_Data.removed$Stream_Section),
  "Confluence",
  "Non-confluence")
#Convert to factor
confluence_group <- factor(confluence_group)


################## Distance-based Redundancy Analysis ##################
# Spp. abundances Hellinger transformation
spe.hel <- decostand(spe.removed, method = "hellinger")

# Bray-Curtis distance-based RDA
dbRDA <- dbrda(spe.hel ~ Stream_Name + Pool_Type + Volume + Ave_Temp + Ave_pH + Ave_EC + Ave_Turb + Cumulative_Score + Dist_From_Con_km + Coarse_Sed + Vegetation + `Muck/Detritus` + Discharge + Slope, 
               data = env.removed_scaled, 
               distance = "bray")

# Check results
summary(dbRDA)
vegan::RsquareAdj(dbRDA)

################## Posthoc Tests ##################
### Check significance of variables
# ANOVA (overall model)
anova(dbRDA)
# ANOVA by terms (sig depends on variable order)
anova(dbRDA, by = "terms")
# Anova by margin (unique contribution) (AKA "marginal tests")
anova(dbRDA, by = "margin")

### Multicollinearity check
vif.cca(dbRDA)

### PERMANOVA pairwise test of sig categorical variables (Adonis)
# Bray-Curtis distance matrix
dist_bc <- vegdist(spe.hel, method = "bray")

# Add grouping variable to environmental data
env.removed_scaled$confluence_group <- confluence_group

# Pairwise stream comparisons
adonis2(
  dist_bc ~ Stream_Name,
  data = env.removed_scaled,
  permutations = 999
)

# Confluence vs. Non-confluence after accounting for Stream identity
adonis2(
  dist_bc ~ Stream_Name + confluence_group,
  data = env.removed_scaled,
  permutations = 999,
  by = "margin"
)


### Beta-dispersion check for stream
bd <- betadisper(
  dist_bc,
  env.removed_scaled$Stream_Name
)
anova(bd)

### Beta-dispersion check for confluence
bd_conf <- betadisper(
  dist_bc,
  env.removed_scaled$confluence_group
)
anova(bd_conf)

################## Variance Partitioning ##################
varpart_result <- varpart(
  spe.hel,
  env.removed_scaled[, c("Dist_From_Con_km","Cumulative_Score")],
  env.removed_scaled[, c("Ave_Temp","Ave_pH","Ave_EC", "Ave_Turb","Coarse_Sed","Vegetation","Muck/Detritus","Volume","Pool_Type","Slope")],
  env.removed_scaled[, c("Discharge", "Stream_Name")]
)
varpart_result

plot(
  varpart_result,
  Xnames = c(
    "Connectivity",
    "Local\nHabitat",
    "Watershed"
  ),
  bg = c("#8ECAE6", "#DDCC77", "#CC6677")
)




################## Filter significant variables using envfit ##################
fit <- envfit(dbRDA, env.removed_scaled, choices = 1:2, permutations = 999)

# Extract sig continuous variables
vec_df <- as.data.frame(fit$vectors$arrows)
vec_df$Variable <- rownames(vec_df)
vec_df$pval <- fit$vectors$pvals

# Keep only significant ones (e.g., p < 0.05)
vec_sig <- subset(vec_df, pval < 0.05)
vec_sig$Level <- vec_sig$Variable                  # Give vectors a Level column so the two data frames match
vec_sig$Type <- "Vector"
vec_sig


# Extract sig categorical variables
fac_df <- as.data.frame(fit$factors$centroids)
fac_df$Variable <- fit$factors$var.id                          # Which factor each centroid belongs to
fac_df$Level <- rownames(fac_df)                             # Level name (e.g. Stream_NameCW, Sand1)
fac_df$pval <- fit$factors$pvals[
  match(fac_df$Variable, names(fit$factors$pvals))           # Match the factor p-value to every centroid
]


# Keep only significant factors, excluding stream names and confluence groups
fac_sig <- subset(
  fac_df,
  pval < 0.05 & !Variable %in% c("confluence_group", "Stream_Name")
)
fac_sig$Type <- "Centroid"
fac_sig

fit_sig <- rbind(
  vec_sig[, c("dbRDA1", "dbRDA2", "Variable", "Level", "pval", "Type")],
  fac_sig[, c("dbRDA1", "dbRDA2", "Variable", "Level", "pval", "Type")]
)

fit_sig

packageVersion("vegan")
find("scores")



################## dbRDA Plot Preparation ##################
### Extract site scores
site_scores <- vegan::scores(dbRDA, display = "sites", scaling = 2)



# create axis labels with % variance explained
eig_vals <- dbRDA$CCA$eig

# Percentage of TOTAL inertia explained by each constrained axis
percent_var <- eig_vals / dbRDA$tot.chi * 100

percent_var

# Axis labels
xlab_txt <- paste0(
  "dbRDA1 (", round(percent_var[1], 1), "%)"
)

ylab_txt <- paste0(
  "dbRDA2 (", round(percent_var[2], 1), "%)"
)


## make function to jitter sites
set.seed(123)  # for reproducibility

site_scores_jit <- site_scores
site_scores_jit[,1] <- jitter(site_scores[,1], amount = 0.05)
site_scores_jit[,2] <- jitter(site_scores[,2], amount = 0.05)

## make function to jitter labels separately
label_scores_jit <- site_scores
label_scores_jit[,1] <- jitter(site_scores[,1], amount = 0.08)
label_scores_jit[,2] <- jitter(site_scores[,2], amount = 0.08)


### If using Family/Cluster Data:

# Get cluster/Family abundances
#cluster_abund <- as.data.frame(spe.removed)
#am_abund <- as.data.frame(spe.removed)

# Calculate abundance-weighted centroid for each family/cluster

#cluster_centroids <- data.frame(Cluster = c("C1Every", "C2Suckers"),

#dbRDA1 = c(
#weighted.mean(site_scores[,1], cluster_abund$C1Every),
#weighted.mean(site_scores[,1], cluster_abund$C2Suckers)
#),

#dbRDA2 = c(
#weighted.mean(site_scores[,2], cluster_abund$C1Every),
#weighted.mean(site_scores[,2], cluster_abund$C2Suckers)
#)
#)


#Family

#fam_centroids <- data.frame(Family = c("Catostomidae", "Cyprinidae", "Leuciscidae", "Fundulidae"),
#  dbRDA1 = c(
#  weighted.mean(site_scores[,1], fam_abund$Catostomidae),
#  weighted.mean(site_scores[,1], fam_abund$Cyprinidae),
#  weighted.mean(site_scores[,1], fam_abund$Leuciscidae),
#  weighted.mean(site_scores[,1], fam_abund$Fundulidae)
#  ),

#  dbRDA2 = c(
#   weighted.mean(site_scores[,2], fam_abund$Catostomidae),
#    weighted.mean(site_scores[,2], fam_abund$Cyprinidae),
#    weighted.mean(site_scores[,2], fam_abund$Leuciscidae),
#    weighted.mean(site_scores[,2], fam_abund$Fundulidae)
#    )
#)

#cluster_centroids
#  fam_centroids


################## dbRDA Plot ##################
dev.new(title = "dbRDA",
        noRStudioGD = TRUE)
plot(dbRDA, type = "n", 
     main = "dbRDA - Revised Variables",
     xlab = xlab_txt,
     ylab = ylab_txt,
     scaling = 2
)  # empty plot


# Add jittered points
points(site_scores_jit,
       pch = site_shapes,
       col = site_colors,
       cex = 1.5)



#add confluence sites
points(site_scores_jit[confluence_group == "Confluence", ],
       col = site_colors[confluence_group == "Confluence"],
       pch = 8,   # star
       cex = 2)   # slightly bigger so they stand out


# Add legend
legend("bottomright",
       legend = levels(site_group),
       col = cols,
       pch = shapes)


# Add env loadings
arrows(0, 0,
       fit_sig[,1],
       fit_sig[,2],
       length = 0.1,
       col = "black",
       lwd = 1.5)

# push labels slightly further out along same direction
label_mult <- 1.1

text(fit_sig[,1] * label_mult,
     fit_sig[,2] * label_mult,
     labels = rownames(fit_sig),
     col = "black",
     cex = 0.9)

### If using Family/Cluster Data
# Add fish families
#points(
  #fam_centroids$dbRDA1,
  #fam_centroids$dbRDA2,
  #pch = 21,
  #bg = "white",
  #col = "black",
  #cex = 2,
  #lwd = 2
#)

# Label family centroids
#text(
  #fam_centroids$dbRDA1,
  #fam_centroids$dbRDA2,
  #labels = fam_centroids$Family,
  #pos = 3,
  #font = 2
#)


# Add fish clusters
#points(
  #cluster_centroids$dbRDA1,
  #cluster_centroids$dbRDA2,
  #pch = 21,
  #bg = "white",
  #col = "black",
  #cex = 2,
  #lwd = 2
#)

# Label cluster centroids
#text(
  #cluster_centroids$dbRDA1,
  #cluster_centroids$dbRDA2,
  #labels = cluster_centroids$Cluster,
  #pos = 3,
  #font = 2
#)

#Plot ALL envir loadings (skip if not needed)
#plot(
  #fit,
  #p.max = 1,
  #col = "black",
  #add = TRUE
#)




