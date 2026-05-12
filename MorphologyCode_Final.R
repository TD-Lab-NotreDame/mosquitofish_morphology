#Title: MorphologyCode_Final ####
#Usage: Mosquitofish geomorphology analysis
#Date started: 9/25/2025

#### SETUP ####
# Set working directory 
setwd("/Users/hannajewell/Desktop/TD lab stuff/Morphology Analysis/Morphology Code 2")

# Install and load required packages 
library(StereoMorph)
library(geomorph)
library(dplyr)
library(ggplot2)
library(tidyr)
library(readxl)
library(janitor)
library(mapview)
library(webshot)
library(leaflet)
library(patchwork)
library(car)

#### 1. Procrustes Aligned Coordinates ####
shapes <- readShapes(file = "Shapes 11-6")

# Convert shapes to landmark array (p x k x n)
fish.shapes <- readland.shapes(shapes, scaled = TRUE)
fish.coords <- simplify2array(fish.shapes$landmarks)

# Add specimen IDs
dimnames(fish.coords)[[3]] <- names(fish.shapes$landmarks)

# Generalized Procrustes Analysis (GPA) 
gpa <- gpagen(fish.coords, print.progress = FALSE)
gpa

# Consensus (mean) shape — for visualization only
fish.reference <- mshape(gpa$coords)
plot(fish.reference)
plotAllSpecimens(gpa$coords)

#### 2. PCA in shape space ####
fish.pca <- gm.prcomp(gpa$coords)
plot(fish.pca)
summary(fish.pca)
shape_scores <- as.data.frame(fish.pca$x)
shape_scores$ID <- dimnames(gpa$coords)[[3]]

#### 3. Centroid size & allometry check ####
cs <- gpa$Csize
summary(cs)
hist(cs, main = "Centroid size distribution", xlab = "Centroid size")

#### 4. Let's add metadata! ####
#  Read & clean metadata
allsites <- read.csv("actualSites2025ALL108.csv")
origin   <- read.csv("log.csv")

metadata <- merge(allsites, origin, by = "Location") %>%
  clean_names()

# Ensure specimen ID column matches
colnames(metadata)[colnames(metadata) == "ndid"] <- "id"
colnames(shape_scores)[colnames(shape_scores) == "ID"] <- "id"

# Merge shape + metadata
merged <- merge(metadata, shape_scores, by = "id")

all(dimnames(gpa$coords)[[3]] == merged$id)

gdf <- geomorph.data.frame(
  coords = gpa$coords,
  range = merged$range,
  latitude = merged$latitude,
  population = merged$population
)

gdf$range <- as.factor(gdf$range)

native <- merged[merged$range == "Native",]

invasive <- merged[merged$range == "Invasive",]

#### 5. Run Procrustes-ANOVA ####
metadata_gpa <- metadata %>%
  filter(id %in% dimnames(gpa$coords)[[3]])

# Check number of rows
nrow(metadata_gpa)        # should equal dim(gpa$coords)[3]

# Reorder metadata to match GPA specimen order
metadata_gpa <- metadata_gpa[match(dimnames(gpa$coords)[[3]], metadata_gpa$id), ]

# Confirm the order matches exactly
all(metadata_gpa$id == dimnames(gpa$coords)[[3]])

procD_res <- procD.lm(
  gpa$coords ~ latitude * range + waterbody_type,
  data = metadata_gpa,
  iter = 999
)
anova(procD_res)

# View results
summary(procD_res)
head(shape_scores)

#### 6. Visualizing PCs against latitude by range ####
num_colors <- 40
orangeblue_palette2 <- colorRampPalette(c("darkorange3", "tan", "cadetblue", "darkblue"))(38)

# Populations with ≥ 3 individuals 
filtered <- merged %>%
  group_by(location) %>%
  filter(n() >= 3) %>%
  ungroup()

# PC1
p1 <- ggplot(filtered, aes(x = latitude, y = Comp1)) +
  geom_point(aes(color = latitude, shape = range), size = 3) +
  geom_smooth(aes(group = range, linetype = range),
              se = TRUE, method = "lm", color = "black") +
  scale_color_gradientn(colors = orangeblue_palette2) +
  scale_shape_manual(values = c("Native" = 16, "Invasive" = 1)) +
  scale_linetype_manual(values = c("Native" = "solid",
                                   "Invasive" = "dashed")) +
  labs(x = "Latitude", y = "PC1") +
  theme_classic()

p1

# PC2
p2 <- ggplot(filtered, aes(x = latitude, y = Comp2)) +
  geom_point(aes(color = latitude, shape = range), size = 3) +
  geom_smooth(aes(group = range, linetype = range),
              se = TRUE, method = "lm", color = "black") +
  scale_color_gradientn(colors = orangeblue_palette2) +
  scale_shape_manual(values = c("Native" = 16, "Invasive" = 1)) +
  scale_linetype_manual(values = c("Native" = "solid",
                                   "Invasive" = "dashed")) +
  labs(x = "Latitude", y = "PC2") +
  theme_classic()

p2

# PC3
p3 <- ggplot(filtered, aes(x = latitude, y = Comp3)) +
  geom_point(aes(color = latitude, shape = range), size = 3) +
  geom_smooth(aes(group = range, linetype = range),
              se = TRUE, method = "lm", color = "black") +
  scale_color_gradientn(colors = orangeblue_palette2) +
  scale_shape_manual(values = c("Native" = 16, "Invasive" = 1)) +
  scale_linetype_manual(values = c("Native" = "solid",
                                   "Invasive" = "dashed")) +
  labs(x = "Latitude", y = "PC3") +
  theme_classic()

p3

# PC4
p4 <- ggplot(filtered, aes(x = latitude, y = Comp4)) +
  geom_point(aes(color = latitude, shape = range), size = 3) +
  geom_smooth(aes(group = range, linetype = range),
              se = TRUE, method = "lm", color = "black") +
  scale_color_gradientn(colors = orangeblue_palette2) +
  scale_shape_manual(values = c("Native" = 16, "Invasive" = 1)) +
  scale_linetype_manual(values = c("Native" = "solid",
                                   "Invasive" = "dashed")) +
  labs(x = "Latitude", y = "PC4") +
  theme_classic()

p4

# figure
p1 + p2 + p3 + p4

####  7. Linear models on PC scores ####
# PC1
model1 <- lm(Comp1 ~ latitude * range + waterbody_type,
             data = filtered)
summary(model1)
anova(model1)

# PC2
model2 <- lm(Comp2 ~ latitude * range + waterbody_type,
             data = filtered)
summary(model2)
anova(model2)

# PC3
model3 <- lm(Comp3 ~ latitude * range + waterbody_type,
             data = filtered)
summary(model3)
anova(model3)

# PC4
model4 <- lm(Comp4 ~ latitude * range + waterbody_type,
             data = filtered)
summary(model4)
anova(model4)

#### 8. Variation in PC space ####
leveneTest(Comp1 ~ range, data = filtered)
leveneTest(Comp2 ~ range, data = filtered)
leveneTest(Comp3 ~ range, data = filtered)
leveneTest(Comp4 ~ range, data = filtered)

# PC2
filtered$lat_c <- scale(filtered$latitude, center = TRUE, scale = FALSE)
filtered$range <- factor(filtered$range)
model_pc2 <- lm(Comp2 ~ lat_c * range + waterbody_type, data = filtered)
filtered$resid_pc2 <- (residuals(model_pc2))
disp_pc2 <- lm(
  abs(resid_pc2) ~ lat_c * range,
  data = filtered
)
anova(disp_pc2)

disp_pc2_2 <- lm(
  abs(resid_pc2) ~ (lat_c + I(lat_c^2)) * range,
  data = filtered
)
anova(disp_pc2_2)

disp_pc2_3 <- lm(
  abs(resid_pc2) ~ lat_c + range,
  data = filtered
)
anova(disp_pc2_3)

disp_pc2_4 <- lm(
  abs(resid_pc2) ~ range,
  data = filtered
)
anova(disp_pc2_4)
summary(disp_pc2_4)

AIC(disp_pc2, disp_pc2_2, disp_pc2_3, disp_pc2_4)

# PC3
filtered$lat_c <- scale(filtered$latitude, center = TRUE, scale = FALSE)
filtered$range <- factor(filtered$range)
model_pc3 <- lm(Comp3 ~ lat_c * range + waterbody_type, data = filtered)
filtered$resid_pc3 <- (residuals(model_pc3))
disp_pc3 <- lm(
  abs(resid_pc3) ~ lat_c * range,
  data = filtered
)
anova(disp_pc3)

disp_pc3_2 <- lm(
  abs(resid_pc3) ~ (lat_c + I(lat_c^2)) * range,
  data = filtered
)
anova(disp_pc3_2)

disp_pc3_3 <- lm(
  abs(resid_pc3) ~ lat_c + range,
  data = filtered
)
anova(disp_pc3_3)

disp_pc3_4 <- lm(
  abs(resid_pc3) ~ range,
  data = filtered
)
anova(disp_pc3_4)
summary(disp_pc3_4)


AIC(disp_pc3, disp_pc3_2, disp_pc3_3, disp_pc3_4)

#### 9. Visualization of PCs ####
#make a PCa using PC1 and PC2 while coloring based on native vs invasive 
pc_plot_1 <- ggplot(filtered, aes(x = Comp1, y = Comp2, color = range)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(
    values = c(
      "Native" = "tan",
      "Invasive" = "cadetblue"
    )
  ) +
  stat_ellipse(
    aes(fill = range),
    geom = "polygon",
    alpha = 0.2,
    color = NA
  ) +
  scale_fill_manual(
    values = c(
      "Native" = "tan",
      "Invasive" = "cadetblue"
    )
  ) +
  labs(
    x = "PC1 (28%)",
    y = "PC2 (18%)",
    color = "Range"
  ) +
  theme_classic() +
  theme(
    text = element_text(size = 14),
    legend.position = "right"
  )

pc_plot_1

pc_plot_2 <- ggplot(filtered, aes(x = Comp3, y = Comp4, color = range)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(
    values = c(
      "Native" = "tan",
      "Invasive" = "cadetblue"
    )
  ) +
  stat_ellipse(
    aes(fill = range),
    geom = "polygon",
    alpha = 0.2,
    color = NA
  ) +
  scale_fill_manual(
    values = c(
      "Native" = "tan",
      "Invasive" = "cadetblue"
    )
  ) +
  labs(
    x = "PC3 (12%)",
    y = "PC4 (11%)",
    color = "Range"
  ) +
  theme_classic() +
  theme(
    text = element_text(size = 14),
    legend.position = "right"
  )

pc_plot_2

# Loadings for each PC
loadings <- fish.pca$rotation

# View PC1 and PC2 loadings
head(loadings[, 1:2])

pc1_contrib <- sort(abs(loadings[,1]), decreasing = TRUE)
pc2_contrib <- sort(abs(loadings[,2]), decreasing = TRUE)
pc3_contrib <- sort(abs(loadings[,3]), decreasing = TRUE)
pc4_contrib <- sort(abs(loadings[,4]), decreasing = TRUE)

loadings[,3][names(pc3_contrib[1:10])]
loadings[,2][names(pc2_contrib[1:10])]
head(pc1_contrib)
head(pc2_contrib)
head(pc3_contrib)
head(pc4_contrib)

# PC1 shape change - for adding to the PC plot
plotRefToTarget(mshape(gpa$coords),
                fish.pca$shapes$shapes.comp1$max,
                method="TPS", mag=1)  

plotRefToTarget(mshape(gpa$coords),
                fish.pca$shapes$shapes.comp1$min,
                method="TPS", mag=1)  

# PC2 shape change - for adding to the PC plot
plotRefToTarget(mshape(gpa$coords),
                fish.pca$shapes$shapes.comp2$max,
                method="TPS", mag=1) 

plotRefToTarget(mshape(gpa$coords),
                fish.pca$shapes$shapes.comp2$min,
                method="TPS", mag=1) 


# PC3 shape change - for adding to the PC plot
plotRefToTarget(mshape(gpa$coords),
                fish.pca$shapes$shapes.comp3$max,
                method="TPS", mag=1) 

plotRefToTarget(mshape(gpa$coords),
                fish.pca$shapes$shapes.comp3$min,
                method="TPS", mag=1) 

# PC4 shape change - for adding to the PC plot
plotRefToTarget(mshape(gpa$coords),
                fish.pca$shapes$shapes.comp4$max,
                method="TPS", mag=1) 

plotRefToTarget(mshape(gpa$coords),
                fish.pca$shapes$shapes.comp4$min,
                method="TPS", mag=1) 

#### 10. Procrustes-Coordinates Variation ####
morphol.disparity(
  coords ~ 1,
  groups = gdf$range,
  data = gdf,
  iter = 999
)

#### 11. Final Procrustes Visualization ####
# Split specimens by range
native_ids <- merged$id[merged$range == "Native"]
invasive_ids <- merged$id[merged$range == "Invasive"]

# Subset GPA coordinates for each group
native_coords <- gpa$coords[,,dimnames(gpa$coords)[[3]] %in% native_ids]
invasive_coords <- gpa$coords[,,dimnames(gpa$coords)[[3]] %in% invasive_ids]

# Calculate mean (consensus) shape for each group
mean_native <- mshape(native_coords)
mean_invasive <- mshape(invasive_coords)

# Plot Native → Invasive deformation
links1<-define.links(mean_native)
links2<-define.links(mean_invasive)


mag <- 3   # increase to make differences more prominent

# Compute difference between mean shapes and exaggerate
diff_coords <- (mean_invasive - mean_native) * mag

# Create an "exaggerated" invasive shape
mean_invasive_exag <- mean_native + diff_coords

# Plot blank canvas
plot(
  mean_native[,1], mean_native[,2], type = "n",
  asp = 1,
  xlab = "X coordinate", ylab = "Y coordinate",
  main = paste0("Mean Shape: Native vs Invasive (x", mag, " magnified)")
)

# Plot Native landmarks
points(mean_native, col = "tan", pch = 16, cex = 1.5)

# Plot Exaggerated Invasive landmarks
points(mean_invasive_exag, col = "cadetblue", pch = 21, cex = 1.5)

# connect landmarks using links
for(i in 1:nrow(links1)){
  segments(
    mean_native[links1[i,1],1], mean_native[links1[i,1],2],
    mean_native[links1[i,2],1], mean_native[links1[i,2],2],
    col = "tan", lwd = 2
  )
}

# Exaggerated Invasive skeleton
for(i in 1:nrow(links2)){
  segments(
    mean_invasive_exag[links2[i,1],1], mean_invasive_exag[links2[i,1],2],
    mean_invasive_exag[links2[i,2],1], mean_invasive_exag[links2[i,2],2],
    col = "cadetblue", lwd = 2
  )
}

# Add legend
legend(
  "topright",
  legend = c("Native", "Invasive"),
  col = c("tan", "cadetblue"),
  pch = 16,
  lwd = 2,
  pt.cex = 1.5,
  bty = "n"
)


#### 12. map of sites ####
pop_means$latitude <- as.numeric(pop_means$latitude)
orangeblue_palette2 <- colorRampPalette(c("darkorange3", "tan", "cadetblue", "darkblue"))(38)

pop_means$ORDER <- cut(pop_means$latitude, breaks = 38, labels = FALSE)
pop_means$color <- orangeblue_palette2[pop_means$ORDER]

map <- leaflet(pop_means) %>%
  addProviderTiles(providers$CartoDB.PositronNoLabels) %>%  
  addCircleMarkers(
    lng = ~longitude,
    lat = ~latitude,
    color = ~color, 
    fillOpacity = 0.8,
    stroke = FALSE,
    radius = 10
  ) %>%
  addScaleBar(
    position = "bottomleft",    
    options = scaleBarOptions(
      maxWidth = 100,          
      metric = TRUE,          
      imperial = FALSE,        
      updateWhenIdle = TRUE     
    )
  )

map



