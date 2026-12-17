rm(list = ls())

# Libraries
library(openxlsx)
library(sf)
library(terra)
library(dplyr)
library(tidyr)
library(httr) 
library(ggplot2)

# Load environmental raster stack
Rastack <- rast("data/final_baseline.tif")

############# 1. IPBES Regions download

# Create IPBES folder if it does not exist
if(!dir.exists("data/IPBES_SubRegions")) {
  dir.create("data/IPBES_SubRegions")
}

### 1.1 Download IPBES file
# Uncomment the following lines to download and unzip the IPBES file
# adresse <- "https://zenodo.org/records/5719431/files/ipbes_regions_subregions_shape_1.1.zip?download=1"
# download.file(adresse, destfile = "data/IPBES_SubRegions/ipbes_subregions.zip", mode = "wb")
# unzip("data/IPBES_SubRegions/ipbes_subregions.zip", exdir = "data/IPBES_SubRegions")

### 1.2 Match IPBES and Raster format

# Load IPBES shapefile
IPBES_raw <- st_read("data/IPBES_SubRegions/IPBES_Regions_Subregions2.shp")

# Transform IPBES CRS to match the raster CRS

IPBES_CRS <- st_transform(IPBES_raw, crs = st_crs(Rastack[[1]]))

# Convert to spatial vector and crop to raster extent
IPBES_vect <- vect(IPBES_CRS)
IPBES_crop <- crop(IPBES_vect, Rastack[[1]])

# Define attribute columns to rasterize
attribute_columns <- c("Area", "Sub_Region")

# Create a blank raster template
shape_raster <- rast(Rastack[[1]])

# Rasterize each attribute column and stack them
IPBES_list <- lapply(attribute_columns, function(col) {
  rasterize(IPBES_crop, shape_raster, field = col)
})

# Create a SpatRaster stack
IPBES_stack <- rast(IPBES_list)

# Save the final raster stack
# writeRaster(IPBES_stack, filename = "data/IPBES.tif", overwrite = TRUE)

### 1.3 IPBES Regions & Subregions

IPBES_stack <- rast("data/IPBES.tif")

# Convert raster to data frame for IPBES SubRegions
IPBES_df <- as.data.frame(IPBES_stack, xy = TRUE)
# IPBES_df <- IPBES_df[, -c(3)]

# Create a new column "Regions" based on "Sub_Region"
IPBESReg <- IPBES_df %>%
  mutate(Regions = case_when(
    grepl("america", Sub_Region, ignore.case = TRUE) | Sub_Region == "Caribbean" ~ "Americas",
    grepl("africa", Sub_Region, ignore.case = TRUE) ~ "Africa",
    grepl("asia", Sub_Region, ignore.case = TRUE) | Sub_Region == "Oceania" ~ "Asia and the Pacific",
    grepl("europe", Sub_Region, ignore.case = TRUE) | Sub_Region == "North East Asia" ~ "Europe and Central Asia",
    TRUE ~ NA_character_
  ))

# Create a new column "Native_Reg" based on "Sub_Region" and species native range

med_countries <- c(
  "Spain", "France", "Italy", "Malta", "Slovenia", "Croatia",
  "Bosnia and Herzegovina", "Montenegro", "Albania", "Greece",
  "Turkey", "Cyprus", "Syrian Arab Republic (the)", "Lebanon",
  "Israel", "Palestine, State of", "Egypt", "Libya", "Tunisia",
  "Algeria", "Morocco"
)

IPBESReg <- IPBESReg %>%
  mutate(Native_Reg = if_else(Area %in% med_countries,
                              "Mediterranean",
                              as.character(Sub_Region)))


############# 2. Figure preparation

IPBES_unique <- unique(IPBESReg[, c(4, 5, 6)])

# Alphabetic order
# Step 1: Sort by the first column (Area)
IPBES_unique <- IPBES_unique %>%
  arrange(Regions)

# Step 2: Sort by the second column (Sub_Region) within the fixed order of the first column
IPBES_unique <- IPBES_unique %>%
  arrange(Regions, Sub_Region)

# Step 3: Sort by the third column (Regions) within the fixed order of the first two columns
IPBES_unique <- IPBES_unique %>%
  arrange(Regions, Sub_Region, Area)

IPBES_unique <- IPBES_unique %>%
  arrange(3, 2, 1)

## Dataframes for countries
IPBESCountry_Perc <- IPBES_unique # Store percentage of the three different risk class per country
IPBESCountry_Freq <- IPBES_unique # Store the most frequent risk class per country

## Dataframe for subregions
IPBESubReg_all <- IPBES_unique # Store percentage of the three different risk class per subregion

## Dataframe for regions_
IPBESReg_all <- IPBES_unique # Store percentage of the three different risk class per region

# Upload Species name
Species <- read.xlsx("data/Species_names.xlsx")

Species <- Species %>%
  mutate(Native_Reg = case_when(
    Vect_Sp == "Acheta domesticus"      ~ "North Africa/South Asia/Western Asia",
    Vect_Sp == "Hermetia illucens"      ~ "Mesoamerica",
    Vect_Sp == "Tenebrio molitor"       ~ "Mediterranean",
    Vect_Sp == "Alphitobius diaperinus" ~ "Southern Africa",
    Vect_Sp == "Musca domestica"        ~ "East Africa and adjacent islands/Central Asia",
    Vect_Sp == "Gryllodes sigillatus"   ~ "South Asia",
    Vect_Sp == "Locusta migratoria"     ~ "Central Africa/East Africa and adjacent islands/West Africa",
    Vect_Sp == "Gryllus assimilis"      ~ "Mesoamerica"
  ))

Vect_Sp <- Species$Vect_Sp

Species_class <- data.frame() # Store the number of country in each risk category per species 
Surface_class <- data.frame()

raster_list <- list() # Save class projection of all species

# Loop over each species to process occurrence data
for (i in 1:7) {
  Sp <- Vect_Sp[[i]] # Get the current species name.
  
  # Read class projections
  Class_projection <- rast(paste0("output/Suitability/", Sp, "_class_ens_mod.tif"))
  
  ####### Include species Native range 
  
  #Species Native bioregion extraction
  # Native bioregions of the species (from the Species table)
  SpNatBioreg <- Species %>%
    filter(Vect_Sp == Sp) %>%
    separate_rows(Native_Reg, sep = "/") %>%
    pull(Native_Reg) %>%
    unique()
  
  # Native pixels:
  #  - standard case: pixel belongs to a native IPBES sub-region
  #  - "Mediterranean" (only Tenebrio molitor): pixel belongs to a Mediterranean country
  native_xy <- IPBESReg %>%
    filter(Sub_Region %in% SpNatBioreg |
             ("Mediterranean" %in% SpNatBioreg & Area %in% med_countries))
  
  native_cells <- cellFromXY(Class_projection, as.matrix(native_xy[, c("x", "y")]))
  
  Class_native <- Class_projection
  Class_native[native_cells] <- Class_native[native_cells] + 1.5 ### Change invasive class category
  names(Class_native) <- "Suitability_Native"
  
  writeRaster(Class_native, (paste0("output/Suitability/", Sp, "_Class_native.tif")), overwrite=TRUE)
  
  ### Suitability class surface
  surface <- expanse(Class_native, unit="km", transform=TRUE, byValue=TRUE,
          zones=NULL, wide=FALSE, usenames=FALSE)
  
  colnames(surface) <- c("Species", "Suitability_Native", "surface_Km")
  surface['Species'][surface['Species'] == 1] <- Sp
    
  Surface_class <- rbind(Surface_class, surface)
  
  ####### countries
  
  raster_list[[Sp]] <- Class_native
  
  Class_native <- as.data.frame(Class_native, xy = TRUE)
  
  # Merge IPBES and Class projection by coordinates
  Class_IPBES <- merge(Class_native, IPBESReg, by = c("x", "y"), all.y = TRUE, all.x = TRUE)
  
  Class_IPBES <- Class_IPBES[complete.cases(Class_IPBES),]
  
  # Class_native <- Class_native %>% mutate(x = round(x, 4), y = round(y, 4))
  # # IPBESReg     <- IPBESReg     %>% mutate(x = round(x, 4), y = round(y, 4))
  # 
  # Class_IPBES <- left_join(Class_native, IPBESReg, by = c("x", "y"))
  # sum(!is.na(Class_IPBES$Sub_Region)) 
  
  # Remove coordinates
  Class_IPBES <- Class_IPBES[,-c(1:2)]
  
  # Ensure Risk is treated as a character (not a factor)
  Class_IPBES$Suitability <- as.character(Class_IPBES$Suitability)
  
  
  ### 2.1 Data preparation for country
  ## 2.1.1 Percentage of risk categories per country
  
  # Calculate total count per area
  Perc_suit_Country <- Class_IPBES %>%
    group_by(Area, Suitability) %>%
    summarise(Count = n(), .groups = "drop") %>% ### Column which count the number of rows per suitablity category for each Area
    group_by(Area ) %>%
    mutate(Percentage = (Count / sum(Count)) * 100) %>% ### Percentage of each category per Area
    select(-Count) %>% # Remove the column
    pivot_wider(names_from = Suitability, values_from = Percentage, values_fill = 0) ## Suitability in column
  
  Perc_suit_Country <- Perc_suit_Country %>%
    rename_with(~ paste0(c("Low_risk_", "Intermediate_risk_", "High_risk_", "Low_Natrisk_", "Intermediate_Natrisk_", "High_Natrisk_"), Sp), .cols = c("0", "0.5", "1", "1.5", "2", "2.5"))
  
  # Dataframe of suitability class percentages per species per Subregions
  IPBESCountry_Perc <- merge(IPBESCountry_Perc, Perc_suit_Country, by = "Area")
  
  
  ## 2.1.2 Most frequent risk class per country
  # Attribute the most frequent risk class per country
  # Then, count the number of country in each category
  
  # Add a column indicating the most frequently occurring Suitability category.
  col_name <- paste0("Most_Frequent_Suitability_", Sp)
  
  Class_IPBES_Country_sp_freq <- Class_IPBES %>%
    group_by(Area) %>%
    mutate(
      !!col_name := {
        tab <- table(Suitability_Native)
        if (length(tab) == 0) NA_character_
        else names(sort(tab, decreasing = TRUE))[1]
      }
    ) %>%
    ungroup()

  
  # Keep only one row per country
  unique_country <- unique(Class_IPBES_Country_sp_freq[,c(3,8)])
  
  # Dataframe of suitability the most frequent risk class per species per country
  IPBESCountry_Freq <- merge(IPBESCountry_Freq, unique_country, by = "Area")
  
  # Arrange for plotting 
  
  # Most frequent risk class per country
  colnames(unique_country) <- c("Area", "Most_Frequent_Suitability")
  
  # Number of country per suitability category
  Nb_country_per_Suit_cat <- unique_country %>%
    count(Most_Frequent_Suitability) %>%
    tidyr::pivot_wider(names_from = Most_Frequent_Suitability, values_from = n, values_fill = 0)
  
  Nb_country_per_Suit_cat <- unique_country %>%
    mutate(Most_Frequent_Suitability = factor(
      Most_Frequent_Suitability,
      levels = c("0", "0.5", "1", "1.5", "2", "2.5"),
      labels = c("Low_risk", "Intermediate_risk", "High_risk",
                 "Low_Natrisk", "Intermediate_Natrisk", "High_Natrisk")
    )) %>%
    count(Most_Frequent_Suitability, .drop = FALSE) %>%   # garde les niveaux absents avec n = 0
    pivot_wider(names_from = Most_Frequent_Suitability,
                values_from = n, values_fill = 0) %>%
    mutate(Species = Sp) %>%
    select(Species, everything())
  
  # Number of county per suitability class per species
  Species_class <- rbind(Species_class,Nb_country_per_Suit_cat)
  
  
  
  ### 2.2 Data preparation for IPBES SubRegions
  ## Percentage of suitability classes per SubRegions

  ## Calculate total count per area
  Perc_suit_SubRegion <- Class_IPBES %>%
    group_by(Sub_Region, Suitability) %>%
    summarise(Count = n(), .groups = "drop") %>% ### Column which count the number of rows per suitablity category for each Area
    group_by(Sub_Region) %>%
    mutate(Percentage = (Count / sum(Count)) * 100) %>% ### Percentage of each category per Area
    select(-Count) %>% # Remove the column
    pivot_wider(names_from = Suitability, values_from = Percentage, values_fill = 0) ## Suitability in column

  Perc_suit_SubRegion <- Perc_suit_SubRegion %>%
    rename_with(~ paste0(c("Low_risk", "Intermediate_risk", "High_risk", "Low_Natrisk", "Intermediate_Natrisk", "High_Natrisk"), Sp), .cols = c("0", "0.5", "1", "1.5", "2", "2.5"))

  # Dataframe of suitability class percentages per species per Subregions
  IPBESubReg_all <- merge(IPBESubReg_all, Perc_suit_SubRegion, by = "Sub_Region")

  ### 2.3 Data preparation for IPBES Regions
  ## Percentage of suitability classes per Regions

  # Calculate total count per area
  Perc_suit_Region <- Class_IPBES %>%
    group_by(Regions, Suitability_Native) %>%
    summarise(Count = n(), .groups = "drop") %>% ### Column which count the number of rows per suitablity category for each Area
    group_by(Regions) %>%
    mutate(Percentage = (Count / sum(Count)) * 100) %>% ### Percentage of each category per Area
    select(-Count) %>% # Remove the column
    pivot_wider(names_from = Suitability_Native, values_from = Percentage, values_fill = 0) ## Suitability in column

  Perc_suit_Region <- Perc_suit_Region %>%
    rename_with(~ paste0(c("Low_risk", "Intermediate_risk", "High_risk", "Low_Natrisk", "Intermediate_Natrisk", "High_Natrisk"), Sp), .cols = c("0", "0.5", "1", "1.5", "2", "2.5"))

  # Add new column and assign name separately
  IPBESReg_all <- merge(IPBESReg_all, Perc_suit_Region, by = "Regions")
  
}

##### Save data frames
### Number of countries per suitability class for all species


Species_class <- as.data.frame(Species_class)
Surface_class <- as.data.frame(Surface_class)

xlsx::write.xlsx(Species_class, "data/NbCountry-per-suitCat_All-sp_Native.xlsx", row.names = F)
xlsx::write.xlsx(Surface_class, "data/Surface-per-suitCat_All-sp_Native.xlsx", row.names = F)

### Percentage of class category for all countries per species
xlsx::write.xlsx(IPBESCountry_Perc, "data/Perc-suitCat_percountry_All-sp_Native.xlsx", row.names = F)

### Percentage of class category for all Subregions per species
xlsx::write.xlsx(IPBESubReg_all, "data/Perc-suitCat_perSubRegions_All-sp_Native.xlsx", row.names = F)

### Percentage of class category for all Regions per species
xlsx::write.xlsx(IPBESReg_all, "data/Perc-suitCat_perRegions_All-sp_Native.xlsx", row.names = F)


############# 3. IPBES figures

### 3.1 Figure 2 : Terrestrial surface (left) and number of countries (right) in each invasion risk category. 

### Right panel : Surface of invasion risks

Surface_class_cat <- Surface_class %>% 
  rename(Risk_Level  = Suitability_Native) %>%
  mutate(Risk_Level = as.character(Risk_Level)) %>%
  mutate(
    Risk_Level = case_when(
      Risk_Level == "0" ~ "Low",
      Risk_Level == "0.5" ~ "Intermediate",
      Risk_Level == "1"   ~ "High",
      Risk_Level == "1.5"   ~ "Low_Natrisk",
      Risk_Level == "2"   ~ "Intermediate_Natrisk",
      Risk_Level == "2.5"   ~ "High_Natrisk",
      TRUE ~ Risk_Level
    )
  )

desired_orders <- rev(c("Hermetia illucens", "Tenebrio molitor", "Acheta domesticus",
                        "Alphitobius diaperinus", "Musca domestica",
                        "Gryllodes sigillatus", "Locusta migratoria"))

Surface_class_cat$Species <- factor(Surface_class_cat$Species, levels = rev(desired_orders))
reshaped_data_ordered <- Surface_class_cat[order(Surface_class_cat$Species), ]

reshaped_data_ordered$Risk_Level <- factor(
  reshaped_data_ordered$Risk_Level,
  levels = c("High", "High_Natrisk",
             "Intermediate", "Intermediate_Natrisk",
             "Low", "Low_Natrisk")
)

# Create the bar chart
histsurfcountry <- ggplot(reshaped_data_ordered,
                          aes(x = Species, y = surface_Km, fill = Risk_Level,
                              alpha = grepl("Natrisk", Risk_Level))) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE),
           colour = "black", linewidth = 0.2) +
  scale_alpha_manual(values = c("FALSE" = 1, "TRUE" = 0.6), guide = "none") +
  scale_fill_manual(name = "Risk", values = c(
    "High" = "darkred", "Intermediate" = "#F19134", "Low" = "#F5E8C2",
    "High_Natrisk" = "darkred", "Intermediate_Natrisk" = "#F19134",
    "Low_Natrisk" = "#F5E8C2")) +
  coord_flip() +
  theme(panel.background = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),  # Adjust size for x-axis text
    axis.text.y = element_text(size = 12),                       # Adjust size for y-axis text
    axis.title = element_text(size = 14),                         # Adjust size for axis titles
    legend.text = element_text(size = 12)                     # Adjust size for legend title
  ) +
  labs(
    x = "Species",
    y = "Area (km2)",
    fill = "Risk Level"
  ) +
  scale_y_continuous(n.breaks=6)


ggsave(
  paste0("figures/SurfaceRisk_Native.jpeg",sep=""),
  histsurfcountry,
  dpi = 500,
  bg = NULL,
  width = 15,
  height = 8.5,
  units = "in"
)


### Left panel: Number of countries

Species_class <- read.xlsx("data/NbCountry-per-suitCat_All-sp_Native.xlsx")

colnames(Species_class) <- sub(paste0("risk"), "", colnames(Species_class))
# Species_class <- Species_class[,c(1,4,3,2)]

reshaped_data <- Species_class %>%
  pivot_longer(
    cols = starts_with("Low") | starts_with("Intermediate") |  starts_with("High") ,
    names_to = "Risk_Level",
    values_to = "Country_Number"
  )



reshaped_data$Species <- factor(reshaped_data$Species, levels = desired_orders)
reshaped_data_ordered <- reshaped_data[order(reshaped_data$Species), ]



# Create the bar chart
histspnbcountry <- ggplot(reshaped_data_ordered, aes(x = Species, y = Country_Number, fill = Risk_Level)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE),
           colour = "black", linewidth = 0.2) +
  scale_alpha_manual(values = c("FALSE" = 1, "TRUE" = 0.6), guide = "none") +
  theme_minimal() +
  coord_flip()+
  scale_fill_manual(name = "Risk", values = c(
    "High_" = "darkred", "Intermediate_" = "#F19134", "Low_" = "#F5E8C2",
    "High_Nat" = alpha("darkred", 0.5), "Intermediate_Nat" = alpha("#F19134", 0.5),
    "Low_Nat" = alpha("#F5E8C2", 0.5))) + 
  theme(panel.background = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),  # Adjust size for x-axis text
    axis.text.y = element_text(size = 12),                       # Adjust size for y-axis text
    axis.title = element_text(size = 14),                         # Adjust size for axis titles
    legend.text = element_text(size = 12)                     # Adjust size for legend title
  ) +
  labs(
    x = "Species",
    y = "Number of country",
    fill = "Risk Level"
  )

ggsave(
  paste0("figures/NbCountryRisk_Nat.jpeg",sep=""),
  histspnbcountry,
  dpi = 500,
  bg = NULL,
  width = 15,
  height = 8.5,
  units = "in"
)



### 3.2 Figure 3 : Percentage of invasion risk of all IPBES sub-regions.

IPBESReg_all <- read.xlsx("data/Perc-suitCat_perSubRegions_All-sp_Native.xlsx")

IPBESReg_all <- IPBESReg_all[,-c(2,3)]
IPBESReg_unique <- IPBESReg_all[!duplicated(IPBESReg_all$Sub_Region), ]

# SubRegions <- read.xlsx("data/Perc-suitCat_perSubRegions_All-sp_Native.xlsx")
# SubRegions <- merge(IPBESubReg_all,IPBESReg_unique, by = "Sub_Region", all.x = TRUE)
# Step 1: Sort by the first column (Area)
# SubRegions <- SubRegions %>%
#   arrange(Regions)
# Step 2: Sort by the second column (Sub_Region) within the fixed order of the first column
# SubRegions <- SubRegions %>%
#   arrange(Regions, Sub_Region)


Vect_Sp <- c("Hermetia.illucens", "Tenebrio.molitor", "Acheta.domesticus", 
             "Alphitobius.diaperinus", "Musca.domestica",
             "Gryllodes.sigillatus", "Locusta.migratoria")

Vect_Sp_file <- c("Hermetia illucens", "Tenebrio molitor", "Acheta domesticus",
                  "Alphitobius diaperinus", "Musca domestica",
                  "Gryllodes sigillatus", "Locusta migratoria")

for (i in  1:length(Vect_Sp)) {
  sp <- Vect_Sp[[i]]
  
  Sp <- Vect_Sp_file[[i]]
  
  # Create a subset of the dataframe
  subset_data <- IPBESReg_unique  %>%
    select(Sub_Region, contains(sp))
  
  colnames(subset_data) <- sub(paste0("risk", sp), "", colnames(subset_data))
  
  
  desired_orders <-  rev(c(
    "North America",
    "Caribbean",
    "Mesoamerica",
    "South America",
    "Eastern Europe",
    "Central and Western Europe",
    "North Africa",
    "Central Africa",
    "West Africa",
    "East Africa and adjacent islands",
    "Southern Africa",
    "Western Asia",
    "North-East Asia",
    "Central Asia",
    "South-East Asia",
    "South Asia",
    "Oceania"
  ))
  
  reshaped_data <- subset_data %>%
    pivot_longer(
      cols = starts_with("Low") | starts_with("Intermediate") | starts_with("High"),
      names_to = "Risk_Level",
      values_to = "Percentage"
    )
  
  
  reshaped_data$Sub_Region <- factor(reshaped_data$Sub_Region, levels = desired_orders)
  reshaped_data_ordered <- reshaped_data[order(reshaped_data$Sub_Region), ]
  
  # reshaped_data_ordered$Sub_Region <- factor(reshaped_data_ordered$Sub_Region, levels = unique(reshaped_data_ordered$Sub_Region))
  
  
  # Create the stacked bar plot
  histSubReg <- ggplot(reshaped_data_ordered, aes(x = Sub_Region, y = Percentage, fill = Risk_Level, alpha = grepl("Nat", Risk_Level))) +
    geom_bar(stat = "identity", position = position_stack(reverse = TRUE),
             colour = "black", linewidth = 0.2) +
    scale_alpha_manual(values = c("FALSE" = 1, "TRUE" = 0.6), guide = "none") +
    scale_fill_manual(name = "Risk", values = c(
      "High_" = "darkred", "Intermediate_" = "#F19134", "Low_" = "#F5E8C2",
      "High_Nat" = "darkred", "Intermediate_Nat" = "#F19134",
      "Low_Nat" = "#F5E8C2")) +
    theme_minimal() +
    coord_flip() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      title = paste0("Invasion Risk Levels of Hermetia illucens by SubRegions ", Sp),
      x = "Sub Regions",
      y = "Percentage",
      fill = "Risk Level"
    )
  
  ggsave(
    paste0("figures/", Sp, "/SubRegionspercentage_Nat.jpeg",sep=""),
    histSubReg,
    dpi = 500,
    bg = NULL,
    width = 40,
    height = 40,
    units = "in"
  )
}

