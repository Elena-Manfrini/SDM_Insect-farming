
rm(list = ls())

library(openxlsx)
library(terra)

set.seed(123)
n_boot <- 100

dir.create("output/Sensibility", showWarnings = FALSE, recursive = TRUE)
dir.create("figures/Sensibility", showWarnings = FALSE, recursive = TRUE)

Vect_Sp <- read.xlsx("data/Species_names.xlsx")$Vect_Sp[1:7]

Tableau <- list()
Tableauchanges <- list()


for (i in 1:7) {
  Sp <- Vect_Sp[[i]] 
  
  message("Species : ", Sp)
  
  Proj <- rast(paste0("output/Suitability/", Sp, "_ens_mod.tif"))[[1]]
  occ  <- read.xlsx(paste0("data/filtered_occurences/Occ&Var_final", Sp, ".xlsx"))
  
  # Suitabilité aux occurrences (colonnes 1:2 = x, y)
  suit <- terra::extract(Proj, as.matrix(occ[, 1:2]))[, 1]
  
  # ---- 1. 100 subsets avec remise (1/3 des occurrences) ----
  subsets <- lapply(seq_len(n_boot), function(b) {
    sample(suit, floor(length(suit) / 3), replace = TRUE)
  })
  
  # ---- 1.1 Quantiles 0.05 et 0.25 de chaque subset ----
  q05 <- sapply(subsets, quantile, probs = 0.05, names = FALSE)
  q25 <- sapply(subsets, quantile, probs = 0.25, names = FALSE)
  
  # ---- 1.2 Carte de risque de chaque subset ----
  # 0 = Low, 1 = Intermediate, 2 = High
  classes <- rast(lapply(seq_len(n_boot), function(b) {
    ((Proj >= q05[b]) + (Proj >= q25[b])) / 2
  }))
  names(classes) <- paste0("subset_", seq_len(n_boot))
  
  
  # ---- 2. Number of changes per pixel ----
  
  ## Reference MAP
  Class_projection <- rast(paste0("output/Suitability/", Sp, "_class_ens_mod.tif"))[[1]]
  
  n_change <- sum(classes != Class_projection)
  names(n_change) <- "_n_changes"
  
  writeRaster(n_change,
              paste0("output/Sensibility/", Sp, "_n_changes.tif"),
              overwrite = TRUE, datatype = "INT1U")
  
  png(paste0("figures/Sensibility/", Sp, "_n_changes.png"),
      width = 2400, height = 1500, res = 200)
  plot(n_change,
       col = hcl.colors(100, "viridis"),
       range = c(0, n_boot),
       main = paste0(Sp, " : Number of changes (on ", n_boot, ")"))
  dev.off()
  
  # ---- 3. number or percentage of changes in each category ----
  
  Class_sens <- (n_change > 0) * 1   # 1 = au moins un changement, 0 = aucun
  names(Class_sens) <- "Sensibility"
  
  categories <- c(Low = 0, Intermediate = 0.5, High = 1)
  
  pct <- sapply(categories, function(valeur) {
    dans_cat <- Class_projection == valeur
    n_cat    <- global(mask(dans_cat, Class_sens), "sum", na.rm = TRUE)[1, 1]
    n_chang  <- global(dans_cat * Class_sens, "sum", na.rm = TRUE)[1, 1]
    100 * n_chang / n_cat
  })
  
  Dataframechangesdf[[Sp]] <- data.frame(Species = Sp, t(pct))
  
  # ---- 4. % of surface area with at least one changes ----
  surface <- cellSize(Proj, unit = "km")
  surface_total  <- global(mask(surface, n_change), "sum", na.rm = TRUE)[1, 1]
  surface_change <- global(surface * (n_change > 0), "sum", na.rm = TRUE)[1, 1]
  
  Dataframe[[Sp]] <- data.frame(
    Species = Sp,
    Surface_total_km2 = surface_total,
    Surface_change_km2 = surface_change,
    Pct_surface_changee = 100 * surface_change / surface_total)
}

Dataframe <- do.call(rbind, Dataframe)
print(Dataframe)
write.xlsx(Dataframe, "output/Sensibility/Surface_change_per_sp.xlsx")


Dataframechangesdf <- do.call(rbind, Dataframechangesdf)
rownames(Dataframechangesdf) <- NULL
print(Dataframechangesdf)
write.xlsx(Dataframechangesdf, "output/Sensibility/Pct_changes_per_category.xlsx")


# ============================================================
# Farm location
# ============================================================

land <- vect("data/raw/ne_10m_land.shp")

#  Reference class
Class_ref <- rast(lapply(Vect_Sp, function(Sp)
  rast(paste0("output/Suitability/", Sp, "_class_ens_mod.tif"))[[1]]))
names(Class_ref) <- Vect_Sp
Class_ref  <- mask(Class_ref, land)

Farms <- read_excel("data/Insect_farms.xlsx", sheet = "SDM") %>%
  separate(`Coordonate Lat/Long`, into = c("y", "x"), sep = ",") %>%
  mutate(x = as.numeric(x), y = as.numeric(y), Farm_ID = row_number()) %>%
  dplyr::select(Farm_ID, x, y, Order, Category)

raster_list <- list() # Save class projection of all species
for (i in 1:7) {
  Sp <- Vect_Sp[[i]] # Get the current species name.
  
  Class_sens <- rast(paste0("output/Sensibility/", Sp, "_n_changes.tif"))
  
  ref <- Class_ref[[Sp]]   # ref class (0, 0.5, 1)
  
  Class_sens <- ifel(Class_sens > 0, 2, ref)   # 2 = sensitive, otherwise = normal class
  Class_sens <- mask(Class_sens, land)
  
  names(Class_sens) <- "Sensibility"
  raster_list[[Sp]] <- Class_sens

}

# Invasion risk of all species
Class <- rast(raster_list)

Class_df <- as.data.frame(Class, xy = TRUE)


# MAP VISUALISATION

Category <- Farms[,c("x","y","Category")]

# Convert the data frame to a SpatVector
Category_vect <- vect(Category, geom = c("x", "y"), crs = crs(Class))

Category_extract <- terra::extract(Class, Category_vect, xy=TRUE)

SuitCategory <- cbind(Category_extract, Category[,3])

### Remove farm location where there is no suitability values
SuitCategory <- SuitCategory[complete.cases(SuitCategory),]

SuitCategory <- SuitCategory %>%
  rowwise() %>%  # work row by row
  mutate(
    Sensitivity = case_when(
      Category == "Diptera" ~ max(`Hermetia illucens`, `Musca domestica`, na.rm = TRUE),
      Category == "Coleoptera" ~ max(`Tenebrio molitor`, `Alphitobius diaperinus`, na.rm = TRUE),
      Category == "Orthoptera" ~ max(`Gryllodes sigillatus`, `Acheta domesticus`, `Locusta migratoria`, na.rm = TRUE),
      Category == "Multiple\r\n" ~ max(`Gryllodes sigillatus`, `Acheta domesticus`, `Locusta migratoria`,`Tenebrio molitor`, `Alphitobius diaperinus`, `Hermetia illucens`, `Musca domestica`, na.rm = TRUE),
      TRUE ~ NA_real_  # For other categories, you can set NA or another rule
    ),
    Sensitivity = factor(Sensitivity)  # Convert numeric max to factor
  ) %>%
  ungroup()

# Map preparation
raster_df <- Class_df[,c(1:3)]
raster_df$`Hermetia illucens` <- 1 # Unique value for a unique color (plot)

# Map
plot_farms <- ggplot() +
  geom_tile(data = raster_df, aes(x = x, y = y, fill = as.factor('Hermetia illucens'))) +
  scale_fill_manual(values = "lightgrey") +  # Set fill color to light grey
  geom_point(data = SuitCategory,
             aes(x = x, y = y, color = as.factor(Sensitivity), shape = Category),
             size = 3) +
  scale_color_manual(name = "Risk", values = c(
    "0" = "#F5E8C2", "0.5" = "#F19134", "1" = "darkred", "2" = "darkblue"))  +
  labs(title = "Insect farm location")  +
  scale_shape_manual(name = "Farm Category",
                     values = c("Orthoptera" = 16, "Coleoptera" = 17, "Diptera" = 18, "Multiple\r\n" = 15)) +
  coord_equal() +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 18, face = "bold"),
    axis.title = element_blank(),
    axis.text = element_text(color = "gray50"),
    legend.position = "none")

# Save the plot
ggsave(
  paste0("figures/Farmlocation_V4_sensitivity.jpeg",sep=""),
  plot_farms,
  dpi = 500,
  bg = NULL,
  width = 15,
  height = 8.5,
  units = "in"
)



# HISTOGRAM

Order <- Farms[,c("x","y","Order")]


Order_vect <- vect(Order, geom = c("x", "y"), crs = crs(Class))

Order_extract <- terra::extract(Class, Order_vect, xy=TRUE)

SuitOrder <- cbind(Order_extract, Order[,3])


### Remove farm location where there is no suitability values
SuitOrder <- SuitOrder[complete.cases(SuitOrder),]


## 4.1 Diptera species formatting 

Diptera_farms <- SuitOrder %>%
  dplyr::filter(Order == "Diptera") %>%
  dplyr::select(`Hermetia illucens`, `Musca domestica`) %>%
  dplyr::mutate(Diptera_Sensitivity = pmax(`Hermetia illucens`, `Musca domestica`))

final_Dipt <- Diptera_farms %>%
  dplyr::count(Diptera_Sensitivity, name = "FarmNumber") %>%
  dplyr::mutate(
    Order = "Diptera",
    Risk_Level = dplyr::case_when(
      Diptera_Sensitivity == 0   ~ "Low",
      Diptera_Sensitivity == 0.5 ~ "Intermediate",
      Diptera_Sensitivity == 1   ~ "High",
      Diptera_Sensitivity == 2   ~ "Sensible"
    )
  ) %>%
  dplyr::select(Order, FarmNumber, Risk_Level)

## 4.2 Coleoptera species formatting 

Coleoptera_farms <- SuitOrder %>%
  filter(Order == "Coleoptera") %>%
  dplyr::select(`Tenebrio molitor`, `Alphitobius diaperinus`) %>%
  mutate(Coleoptera_Sensitivity = pmax(`Tenebrio molitor`, `Alphitobius diaperinus`))

final_Col <- Coleoptera_farms %>%
  dplyr::count(Coleoptera_Sensitivity, name = "FarmNumber") %>%
  dplyr::mutate(
    Order = "Coleoptera",
    Risk_Level = dplyr::case_when(
      Coleoptera_Sensitivity == 0   ~ "Low",
      Coleoptera_Sensitivity == 0.5 ~ "Intermediate",
      Coleoptera_Sensitivity == 1   ~ "High",
      Coleoptera_Sensitivity == 2   ~ "Sensible"
    )
  ) %>%
  dplyr::select(Order, FarmNumber, Risk_Level)

## 4.3 Orthoptera species formatting 

Orthoptera_farms <- SuitOrder %>%
  filter(Order == "Orthoptera") %>%
  dplyr::select(`Gryllodes sigillatus`, `Acheta domesticus`, `Locusta migratoria`) %>%
  mutate(Orthoptera_Sensitivity = pmax(`Gryllodes sigillatus`, `Acheta domesticus`, `Locusta migratoria`))

final_Orth <- Orthoptera_farms %>%
  dplyr::count(Orthoptera_Sensitivity, name = "FarmNumber") %>%
  dplyr::mutate(
    Order = "Orthoptera",
    Risk_Level = dplyr::case_when(
      Orthoptera_Sensitivity == 0   ~ "Low",
      Orthoptera_Sensitivity == 0.5 ~ "Intermediate",
      Orthoptera_Sensitivity == 1   ~ "High",
      Orthoptera_Sensitivity == 2   ~ "Sensible"
    )) %>%
  dplyr::select(Order, FarmNumber, Risk_Level)

## 4.4 Histogram visualization

# Bind risk & farms for each order
Farmsrisk <- rbind(final_Dipt,final_Col)
Farmsrisk_final <- rbind(Farmsrisk,final_Orth)

# Percentage
Farmsrisk_final <- Farmsrisk_final %>%
  group_by(Order) %>%
  mutate(Percentage = (FarmNumber / sum(FarmNumber)) * 100)

Farmsrisk_final$Risk_Level <- factor(Farmsrisk_final$Risk_Level,
                                     levels = c("Low", "Intermediate", "High", "Sensible"))

write.xlsx(Farmsrisk_final, "output/Farmsatrisksensibility.xlsx")


histfarm <- ggplot(Farmsrisk_final, aes(x = Order, y = Percentage, fill = Risk_Level)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE),
           colour = "black", linewidth = 0.2) +
  scale_alpha_manual(values = c("FALSE" = 1, "TRUE" = 0.6), guide = "none") +
  theme_minimal() +
  coord_flip()+
  scale_fill_manual(name = "Sensitivity", values = c(
    "Low" = "#F5E8C2", "Intermediate" = "#F19134",
    "High" = "darkred", "Sensible" = "darkblue")) +
  theme(axis.text.x = element_text(hjust = 1, , size = 20),  # Adjust size for x-axis text
        axis.text.y = element_text(size = 20),                       # Adjust size for y-axis text
        axis.title = element_text(size = 14),                         # Adjust size for axis titles
        legend.text = element_text(size = 12)) +
  labs(
    title = "Invasion Risk sensitivity by farms",
    x = "Species",
    y = "Percentage of farms",
    fill = "Sensitivity"
  )

ggsave(
  paste0("figures/Farmsensitivity.jpeg",sep=""),
  histfarm,
  dpi = 500,
  bg = NULL,
  width = 15,
  height = 8.5,
  units = "in"
)
