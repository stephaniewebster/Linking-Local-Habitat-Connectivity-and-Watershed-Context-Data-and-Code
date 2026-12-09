#Exploratory Data Analysis

setwd()


### Load Packages
library(readxl)
library(ggplot2)
library(vegan)
library(RgoogleMaps)
library(googleVis)
library(labdsv)
library(leaflet)
library(sf)
library(tidyr)
library(dplyr)

source("panelutils.R") # get from GitHub


##################### Load Data #####################
Combined_Spp_Envir_Data <- read_excel("Combined Spp Envir Data V9.xlsx") ##V9 = clusters, families, and severely reduced predictors

View(Combined_Spp_Envir_Data)

##################### Review Data #####################
###Basic information
dim(Combined_Spp_Envir_Data)        #gives the dimensions of the data frame (rows x columns)
colnames(Combined_Spp_Envir_Data)   #gives what each column is titled
rownames(Combined_Spp_Envir_Data)   #gives what each row is titled (just row number in this case)
summary(Combined_Spp_Envir_Data)    #summary statistics for each column
str(Combined_Spp_Envir_Data)

###Overall distribution of data
apply(Combined_Spp_Envir_Data,2,range)    #gives min and max (range) for each column

### How many zeros
sum(Combined_Spp_Envir_Data == 0)         #gives number of times there was a 0 in the dataset
#proportion of 0s in the dataset
sum(Combined_Spp_Envir_Data == 0)/ (nrow(Combined_Spp_Envir_Data)* ncol(Combined_Spp_Envir_Data))  # # of 0/ (# of rows * # of cols) 

### How many NA's
colSums(is.na(Combined_Spp_Envir_Data))   #checks how many NA's are in each column


##################### Explore Species Abundances #####################
spe <- Combined_Spp_Envir_Data[,c(20:38)]
spe_con_only <- spe[c(1,2,10, 20),] #looking only at species found at confluences
spe_wo_con <- spe[c(3:9,11:20),]    #looking at species found only in remnant pools (non-confluence sites)

### Calc total abundance per spp then make into own data frame
spp_abund <- colSums(spe, na.rm = TRUE)                           #Calc spp. Abundances
spp_abund_con_only <- colSums(spe_con_only, na.rm = TRUE)
spp_abund_wo_con <- colSums(spe_wo_con, na.rm = TRUE)

spp_abund_df <- data.frame(species = names(spp_abund),            #Convert vector to dataframe 
                           abundance = spp_abund)
spp_abund_con_only_df <- data.frame(species = names(spp_abund_con_only), 
                                    abundance = spp_abund_con_only)
spp_abund_wo_con_df <- data.frame(species = names(spp_abund_wo_con), 
                                  abundance = spp_abund_wo_con)
spp_abund_occup_only_df <- 
  
  spp_abund_df
spp_abund_con_only_df
summary(spp_abund_con_only_df)
spp_abund_wo_con_df
summary(spp_abund_wo_con_df)


### Mean/Median spp Abundances and Mean richness for fish occupied sites
# Total fish abundance at each site
site_abundance <- rowSums(spe, na.rm = TRUE)
site_abundance
# Species richness at each site
site_richness <- rowSums(spe > 0, na.rm = TRUE)
site_richness

# Keep only fish-occupied sites
occupied_sites <- site_abundance > 0

# Keep abundances of occupied sites only
occupied_abundance <- site_abundance[site_abundance > 0]

# Overall abundance statistics
mean_abundance <- mean(site_abundance[occupied_sites], na.rm = TRUE)
sd_abundance <- sd(site_abundance[occupied_sites], na.rm = TRUE)

# Median abundance per occupied site
median_abundance <- median(occupied_abundance)
median_abundance
# IQR (recommended measure of spread)
IQR_abundance <- IQR(occupied_sites)

# Quartiles
quantile(occupied_abundance, probs = c(0.25, 0.5, 0.75))

# Overall richness statistics
mean_richness <- mean(site_richness[occupied_sites], na.rm = TRUE)
sd_richness <- sd(site_richness[occupied_sites], na.rm = TRUE)

# Summary table
summary_stats <- data.frame(
  N_occupied_sites = sum(occupied_sites),
  Mean_abundance = mean_abundance,
  SD_abundance = sd_abundance,
  Mean_richness = mean_richness,
  SD_richness = sd_richness
)

summary_stats



### Histogram of the abundance
abund <- ggplot(spp_abund_df, aes(x = reorder(species, -abundance), y = abundance)) +
  geom_col(fill = "darkseagreen", color = "black", linewidth = 0.8) +
  labs(
    x = "Species",
    y = "Number of individuals",
    title = "Total Abundance per Species"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8), 
    axis.ticks.length = unit(0.2, "cm")
  )

abund
### Histogram of total fish abundance per stream
# Calc total abundance per row
row_totals <- rowSums(spe, na.rm = TRUE)

# Assign row totals to streams
stream_data_abund <- data.frame(
  StreamName = Combined_Spp_Envir_Data$Stream_Name,
  abundance = row_totals
)

# Sum rows for each stream
stream_abund_df <- stream_data_abund %>%
  group_by(StreamName) %>%
  summarise(total_abundance = sum(abundance, na.rm = TRUE))

# Plot
ggplot(stream_abund_df, aes(x = StreamName, y = total_abundance)) +
  geom_col(fill = "lightblue", color = "black") +
  labs(
    x = "Stream",
    y = "Total Number of Fish",
    title = "Total Fish Abundance per Stream"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


### Histogram of Spp. richness per stream
stream_data_rich <- data.frame(
  StreamName = Combined_Spp_Envir_Data$Stream_Name,
  spe
)
stream_data_rich

#Combine row richness totals
stream_richness_df <- stream_data_rich %>%
  group_by(StreamName) %>%
  summarise(richness = sum(colSums(across(where(is.numeric)) > 0) > 0))

# Plot
ggplot(stream_richness_df, aes(x = StreamName, y = richness)) +
  geom_col(fill = "green", color = "black") +
  labs(
    x = "Stream",
    y = "Total Species Richness",
    title = "Overall Fish Species Richness per Stream"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



#####################  Histogram of spp occurrences and relative spp frequencies #####################
#calc # of sites where each spp is present
spe.pres <- apply(spe > 0, 2, sum)

#sort results in increasing order
sort(spe.pres)

#calc % frequency
spe.relf <- 100* spe.pres/nrow(spe)

#sort and round the spe.relf output
round(sort(spe.relf), 1)

par(mfrow = c(1,2))
#Species Occurrence Plot (shows how many species occurred how many times in the dataset) (rare spp = 0-5 occurrences)
hist(spe.pres,
     main= "Species Occurrences",
     right = FALSE,
     las = 1,
     xlab = "# of occurrences",
     ylab = "# of species",
     breaks = seq(0,20, by = 1),
     col = "bisque"
)

#Species Relative Frequencies Plot  (shows same as above but standardized to  % instead of counts) (rare spp =< 20% occurrence )
hist(spe.relf,
     main= "Species Relative Frequencies",
     right = FALSE,
     las = 1,
     xlab = "Frequency of occurrences (%)",
     ylab = "# of species",
     breaks = seq(0,100, by = 5),
     col = "bisque"
)


##################### Species Richness Plots #####################
richness <- rowSums(spe > 0, na.rm = TRUE)
#add spp. richness back to dataframe
Combined_Spp_Envir_Data$Richness <- richness

#Plot     (shows how many sites had how many species)
hist(richness,
     main = "Species Richness per Site",
     xlab = "Number of Species",
     ylab = "Number of Sites",
     col = "bisque")

#### Map of spp. richness
#Updates 'sites' to include richness calc
sites <- st_as_sf(
  Combined_Spp_Envir_Data,
  coords = c("Long", "Lat"),
  crs = 4326
)

#Plot    (might play around with visuals later for better clarity)
ggplot() +
  geom_sf(data = streams, color = "lightblue", linewidth = 1) +
  geom_sf(data = sites,
          aes(size = Richness,
              color = Richness),
          alpha = 0.8) +
  scale_color_viridis_c(name = "Species Richness") +
  scale_size_continuous(range = c(2,8)) +
  theme_classic() +
  labs(title = "Species Richness Along Streams")


##################### Line Plots of Environmental Data #####################
#Specify which stream
stream_name <- "CW"        #change to other stream names if wanted

#Filter and order data
env_stream <- env %>%
  filter(Stream_Name == stream_name) %>%
  arrange(`Dist_From_Con (km)`)

plot(env_stream$`Dist_From_Con (km)`,              #change these around to dif variables to look at other relationships
     env_stream$Ave_Temp,
     type = "l",
     xlab = "Distance from Source (km)",
     ylab = "Average Temperature",
     col = "red",
     main = paste("Average Temperature Along", stream_name))




##################### Bivariate Scatter Plots #####################
#Specify all numeric variables (can't make scatterplots with non-numeric ones)
env_numeric <- env %>%
  select(where(is.numeric))

#Specify specific numeric variables (e.g., excluding substrate and lat/long)
env_numeric <- env %>%
  select(where(is.numeric)) %>%
  select(-c(1,2,14:20))

#create matrix of scatter plots showing all relationships between variables (one variable in each axis)
pairs(env_numeric,
      panel = panel.smooth,
      diag.panel = panel.hist,
      main = "Bivariate Plots with Histograms and Smooth Curves")

### Preceeding table is really big so compare with subsets of the data instead
#Select which variables you want to include 
#Round 1
env_selected <- env %>%
  select(`Dist_From_Con (km)`,                  #specificy more as wanted
         Sur_Area,
         Ave_Temp,
         Volume,
         Ave_Depth,
         Ave_pH,
         Max_Depth,
         Max_Temp,
         Min_Temp
  )



#Create scatter plot
pairs(env_selected,
      panel = panel.smooth,
      diag.panel = panel.hist,
      main = "Bivariate Relationships Among Environmental Variables")

#Round 2
env_selected <- env %>%
  select(`Dist_From_Con (km)`,
         Max_pH,
         Ave_EC,
         Max_EC, 
         Ave_DO,
         Ave_Turb,
         Max_Turb)



##################### Correlation of Variables #####################
df <- read_excel("Combined Spp Envir Data V6.xlsx")

numeric_df <- df[sapply(df, is.numeric)]
cor_matrix <- cor(numeric_df, use = "complete.obs")
print(cor_matrix)

