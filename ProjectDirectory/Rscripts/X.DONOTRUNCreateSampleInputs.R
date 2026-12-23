
## Create sample from full datasets ----

# R version 4.6.1
# Last updated: 17.12.2026
# By: Francesca A Ridley
# francesca.ridley@ncl.ac.uk

## info create input datasets for reproducible pipeline

## Version of inputs created at 50 x 50 km for speed of processing and for sample of species

library(tidyverse)
library(sf)
library(terra)

## Setup filepaths
list.files("..") ## Parent Directory

## In parent directory

### RawData directories 
if(!dir.exists("../RawData")){dir.create("../RawData")}
if(!dir.exists("../RawData/GlbIslands.gdb")){dir.create("../RawData/GlbIslands.gdb", recursive = T)}
if(!dir.exists("../RawData/LandCover_Copernicus2019/FractionalCover50km_Mollweide")){dir.create("../RawData/LandCover_Copernicus2019/FractionalCover50km_Mollweide", recursive = T)}
if(!dir.exists("../RawData/GLWDv2.0/GLWD_v2_0_area_by_class_pct_50kmMoll")){dir.create("../RawData/GLWDv2.0/GLWD_v2_0_area_by_class_pct_50kmMoll", recursive = T)}
if(!dir.exists("../RawData/IUCNEcosystemsv2.1.3/Mollweide_binary50km_max")){dir.create("../RawData/IUCNEcosystemsv2.1.3/Mollweide_binary50km_max", recursive = T)}
if(!dir.exists("../RawData/Karst/WHYMAP_WOKAM/shp")){dir.create("../RawData/Karst/WHYMAP_WOKAM/shp", recursive = T)}
if(!dir.exists("../RawData/FABDEM")){dir.create("../RawData/FABDEM/", recursive = T)}
if(!dir.exists("../RawData/GEBCO")){dir.create("../RawData/GEBCO/", recursive = T)}
if(!dir.exists("../RawData/IUCNRedList_2025-2/polygons")){dir.create("../RawData/IUCNRedList_2025-2/polygons", recursive = T)}
if(!dir.exists("../RawData/IUCNRedList_2025-2/RL_Data/Bird_NonPasserines")){dir.create("../RawData/IUCNRedList_2025-2/RL_Data/Bird_NonPasserines", recursive = T)}
if(!dir.exists("../RawData/IUCNRedList_2025-2/RL_Data/Bird_Passerines")){dir.create("../RawData/IUCNRedList_2025-2/RL_Data/Bird_Passerines", recursive = T)}
if(!dir.exists("../RawData/World_EEZ_v12_20231025_gpkg")){dir.create("../RawData/World_EEZ_v12_20231025_gpkg", recursive = T)}


### AOH_PocessedInputs
if(!dir.exists("../AOH_ProcessedInputs")){dir.create("../AOH_ProcessedInputs")}
if(!dir.exists("../AOH_ProcessedInputs/raster_templates")){dir.create("../AOH_ProcessedInputs/raster_templates")}


## In project directory
if(!dir.exists("WorkingData")){dir.create("WorkingData")}
if(!dir.exists("output_AOH")){dir.create("output_AOH")}
if(!dir.exists("output_STAR")){dir.create("output_STAR")}
if(!dir.exists("Tables")){dir.create("Tables")}
if(!dir.exists("Figures and Diagrams")){dir.create("Figures and Diagrams")}


## test species 
if(!file.exists("SpeciesList.csv")){
  splist = read.csv("../../SpeciesList_test.csv") %>% select(assessmentId, TaxonID, scientificName) %>% distinct()
  write.csv(splist, "SpeciesList.csv", row.names = F)
} else {print("SpeciesList -- complete")
  splist = read.csv("SpeciesList.csv")}


## 0.1) Comprehensively Assessed Groups filtering details
if(!file.exists("../RawData/IUCNRedList_2025-2/ComprehensivelyAssessedGroups_FilteringDetails.xlsx")){
  file.copy("../../../RawData/IUCNRedList_2025-2/ComprehensivelyAssessedGroups_FilteringDetails.xlsx", 
            "../RawData/IUCNRedList_2025-2/ComprehensivelyAssessedGroups_FilteringDetails.xlsx")
} else {print("TaxonomicFiltering -- complete")}

## 0.2) Threat codes 
if(!file.exists("../RawData/ThreatCodes.csv")){
  file.copy("../../../RawData/ThreatCodes.csv", 
            "../RawData/ThreatCodes.csv")
} else {print("ThreatCodes -- complete")}

if(!file.exists("../RawData/ThreatCodes_thematic.csv")){
  file.copy("../../../RawData/ThreatCodes_thematic.csv", 
            "../RawData/ThreatCodes_thematic.csv")
} else {print("ThreatCodes - thematic -- complete")}


## 1) Unified Crosswalk
if(!file.exists("../AOH_ProcessedInputs/crosswalk_unified_long.csv")){
  file.copy("../../../AOH_ProcessedInputs/crosswalk_unified_long.csv", 
            "../AOH_ProcessedInputs/crosswalk_unified_long.csv")
} else {print("Unified crosswalk -- complete")}

## 2) Raster template ----
if(!file.exists("../AOH_ProcessedInputs/raster_templates/STAR_template_50km.tif")){
  r.template = rast("../../../AOH_ProcessedInputs/raster_templates/STAR_template_1000m.tif")
  r.template = terra::aggregate(r.template, fact = 50, method = "near")
  writeRaster(r.template, "../AOH_ProcessedInputs/raster_templates/STAR_template_50km.tif")
} else {print("raster template -- complete")}

## 3) Copernicus land cover ----
# https://land.copernicus.eu/en/products/global-dynamic-land-cover/copernicus-global-land-service-land-cover-100m-collection-3-epoch-2015-2019-globe#general_info
# 2019 epoch
## Whole dataset to set geograhic extent
if(!file.exists("../AOH_ProcessedInputs/UnifiedGeographicExtent_binary_CGLS1km_mollweide.tif")){
  extent <-  rast("../../../AOH_ProcessedInputs/UnifiedGeographicExtent_binary_CGLS1km_mollweide.tif") ## Presence of any class in CGLS100 mollweide reprojected and resampled using 'nearest neighbour' to 1km
  extent <- terra::aggregate(extent, fact = 50, method = "max", na.rm = T)
  writeRaster(extent, "../AOH_ProcessedInputs/UnifiedGeographicExtent_binary_CGLS1km_mollweide.tif")
} else {print("UnifiedGeographicExtent_binary_CGLS1km_mollweide.tif -- exists")}


## Each class
if(length(list.files("../RawData/LandCover_Copernicus2019/FractionalCover50km_Mollweide")) < 22){
  in.dir = "../../../RawData/LandCover_Copernicus2019/FractionalCover1km_Mollweide"
  f.rast = list.files(in.dir, ".tif$", full.names = T)
  
  for(file in f.rast){
    nm = str_split_i(file, "/",
                     length(str_split_1(file, "/")))
    if(!file.exists(paste0("../RawData/LandCover_Copernicus2019/FractionalCover50km_Mollweide/", nm))){
      r = rast(file)
      r = terra::aggregate(r, fact = 50, method = "mean")
      
      writeRaster(r, 
                  paste0("../RawData/LandCover_Copernicus2019/FractionalCover50km_Mollweide/", nm))
    } else {print(paste0(nm, " -- exists"))}
  }
} else {print("Copernicus LandCover -- complete")}


## 4) Missing Copernicus terrestrial landcover over islands ----
if(!file.exists("../AOH_ProcessedInputs/OpenSeaOverislands_Mollweide50km.tif")){
  r = rast("../../../AOH_ProcessedInputs/OpenSeaOverislands_Mollweide1km.tif")
  r = terra::aggregate(r, fact = 50, fun = "mean")
  writeRaster(r, 
              "../AOH_ProcessedInputs/OpenSeaOverislands_Mollweide50km.tif")
} else { print("Missing Terrestrial Landcover -- complete")}


## 5) GLWDv2 ----
if(length(list.files("../RawData/GLWDv2.0/GLWD_v2_0_area_by_class_pct_50kmMoll")) < 34){
  ## load and disaggregate raster template
  r.template = rast("../AOH_ProcessedInputs/raster_templates/STAR_template_50km.tif") # new

  in.dir = "../../../RawData/GLWDv2.0/GLWD_v2_0_area_by_class_pct_tif/GLWD_v2_0_area_by_class_pct"
  f.rast = list.files(in.dir, ".tif$", full.names = T)
  
  for(file in f.rast){
    nm = paste0("GLWD_", str_extract(file, "[0-9]+(?=_pct.tif$)"), ".tif")
    if(!file.exists(paste0("../RawData/GLWDv2.0/GLWD_v2_0_area_by_class_pct_50kmMoll/", nm))){
      r = rast(file)
      r = project(r, r.template, method = "mean")
      
      writeRaster(r, 
                  paste0("../RawData/GLWDv2.0/GLWD_v2_0_area_by_class_pct_50kmMoll/", nm))
    } else {print(paste0(nm, " -- exists"))}
  }
} else {print("GLWDv2 -- complete")}


## 6) Global Ecosystems Typology (GET)
## RawData: https://zenodo.org/records/10081251

if(length(list.files("../RawData/IUCNEcosystemsv2.1.3/Mollweide_binary50km_max")) < 29){
  in.dir = "../../../RawData/IUCNEcosystemsv2.1.3/Mollweide_binary1km_max"
  f.rast = list.files(in.dir, ".tif$", full.names = T)
  
  for(file in f.rast){
    nm = str_split_i(file, "/",
                     length(str_split_1(file, "/")))
    if(!file.exists(paste0("../RawData/IUCNEcosystemsv2.1.3/Mollweide_binary50km_max/", nm))){
      r = rast(file)
      r = terra::aggregate(r, fact = 50, method = "mean")
      
      writeRaster(r, 
                  paste0("../RawData/IUCNEcosystemsv2.1.3/Mollweide_binary50km_max/", nm))
      gc()
    } else {print(paste0(nm, " -- exists"))}
  }
} else {print("GET -- complete")}

## 7) Karst ----
### CHEN, Z., AULER, A.S., BAKALOWICZ, M. et al. (2017): 
### The World Karst Aquifer Mapping project: concept, mapping procedure and map of Europe. 
### Hydrogeol J 25: 771-785. doi: 10.1007/s10040-016-1519-3

if(!file.exists("../RawData/Karst/WHYMAP_WOKAM/shp/whymap_karst_v1_poly.gpkg")){
  poly.karst <- st_read("../../../RawData/Karst/WHYMAP_WOKAM/WHYMAP_WOKAM/shp/whymap_karst__v1_poly.shp")
  st_write(poly.karst,
           "../RawData/Karst/WHYMAP_WOKAM/shp/whymap_karst_v1_poly.gpkg")
} else {print("Karst -- complete")}


## 7) Elevation min and max
if(length(list.files("../RawData/FABDEM")) < 2){
  in.dir = "../../../RawData/FABDEM/FABDEM_1km"
  ## min
      r = rast(paste0(in.dir, "/FABDEM_1km_min_patched.tif"))
      r = terra::aggregate(r, fact = 50, method = "min", na.rm = T)
      writeRaster(r, 
                  "../RawData/FABDEM/FABDEM_50km_min_patched.tif")
  ##max
      r = rast(paste0(in.dir, "/FABDEM_1km_max_patched.tif"))
      r = terra::aggregate(r, fact = 50, method = "max", na.rm = T)
      writeRaster(r, 
                  "../RawData/FABDEM/FABDEM_50km_max_patched.tif")
      gc() 
      } else{ print("Elevation -- complete")}



## 8) Depth min and max
##  0.2.6 Marine Bathymetry ----
# DEP_min <- rast("../RawData/GEBCO/GEBCO2025_SubIce_GlobalMollweide1km_min.tif")
# DEP_max <- rast("../RawData/GEBCO/GEBCO2025_SubIce_GlobalMollweide1km_max.tif")

if(length(list.files("../RawData/GEBCO"))<2){
  in.dir = "../../../RawData/GEBCO"
  
  ## min
  r = rast(paste0(in.dir, "/GEBCO2025_SubIce_GlobalMollweide1km_min.tif"))
  r = terra::aggregate(r, fact = 50, method = "min", na.rm = T)
  writeRaster(r, 
              "../RawData/GEBCO/GEBCO2025_SubIce_GlobalMollweide50km_min.tif")
  ##max
  r = rast(paste0(in.dir, "/GEBCO2025_SubIce_GlobalMollweide1km_max.tif"))
  r = terra::aggregate(r, fact = 50, method = "max", na.rm = T)
  writeRaster(r, 
              "../RawData/GEBCO/GEBCO2025_SubIce_GlobalMollweide50km_max.tif")
  gc() 
} else{ print("Depth -- complete")}



## 9) Range polygons  --- test species are all birds
in.dir = "../../../RawData/IUCNRedList_2025-2/polygons"
out.dir = str_extract(in.dir, "(?<=../../).*")
if(length(list.files(out.dir)) < 1){
  f_shp <- list.files(in.dir, ".gpkg$", full.names = T, recursive = T)
  nm = str_split_i(f_shp, "/", length(str_split_1(f_shp, "/")))
  
  poly.tmp <- st_read(f_shp) %>% 
    filter(sisid %in% splist$TaxonID)

  st_write(poly.tmp,
           paste0("../RawData/IUCNRedList_2025-2/polygons/", nm))
} else {}

## 10) Red List Assessment Data with occassional elevation limits for birds

in.dir = "../../../RawData/IUCNRedList_2025-2/RL_Data"
out.dir = str_extract(in.dir, "(?<=../../).*")

if(length(list.files(out.dir, recursive = T)) < 11){ ## ** Note this would need to change if more species groups included in sample
  ## A) Red List assessments
list.dirs(in.dir)
for(dir in list.dirs(in.dir)[2:length(list.dirs(in.dir))]){
  ## 10.1 Create output directory
  out.dir = str_extract(dir, "(?<=../../).*")
  if(!dir.exists(out.dir)){dir.create(out.dir)}
  
  ## 10.2 get target input files (assessments, taxonomy, threats, habitats and other fields) in the directory
  f = list.files(dir, full.names = T)
  f = f[str_detect(f,"all_other_fields.csv|assessments.csv|threats.csv|taxonomy.csv|habitats.csv")]
  ## 10.3 - filter for target species 
  for(file in f){
    d = read.csv(file) %>% 
      filter(internalTaxonId %in% splist$TaxonID)
    if(nrow(d)>0){
      write.csv(d, 
                str_extract(file,"(?<=../../).*"))
    }
  }
}
##  B) Occasional elevation limits for birds
nm = "BL_Species_elevations_2024.csv"
if(!file.exists(paste(out.dir, nm, sep = "/"))){
  d = read.csv(paste(in.dir, nm, sep = "/"))
  write.csv(d,
            paste(out.dir, nm, sep = "/"), row.names = F)
} else {print("Bird Occassional Elevation Limits -- complete")}

} else {print("RL_Data --- complete")}


## AOI polygons

## GADM - inland
if(!file.exists("../RawData/gadm_410_countries.gpkg")){
  file.copy("../../../RawData/gadm_410_countries.gpkg", 
            "../RawData/gadm_410_countries.gpkg")
} else {print("GADM -- complete")}

## EEZ - marine
if(!file.exists("../RawData/World_EEZ_v12_20231025_gpkg/eez_v12.gpkg")){
  file.copy("../../../RawData/World_EEZ_v12_20231025_gpkg/eez_v12.gpkg", 
            "../RawData/World_EEZ_v12_20231025_gpkg/eez_v12.gpkg")
} else {print("EEZv12 -- complete")}




