

#setwd("UnifiedSTAR") ## for comet

library(tidyverse)
library(terra)
library(Matrix)
library(data.table)
library(sf)

options(scipen = 999)


## PART 1) Summarise the STAR total raster by aoi polygons ----
## 1.1 List rasters to summarise 
f.STAR = c(list.files("output_STAR/STAR1km", "TotalSTAR1km", full.names = T, recursive = T),
          # "output_STAR/STAR1km/ByTaxGroup/Unified/rasters/Mangroves and seagrasses.tif",
           list.files("output_STAR/STAR1km", ".tif$", full.names = T))
print(f.STAR)

filepath_extract_name = function(x = f.STAR[1], filetype = ".tif"){
  out = str_extract(str_split_i(x,
                    "/",
                    length(str_split_1(x, "/"))), 
                    paste0(".*(?=", filetype, "$)"))
  return(out)
}

f.STAR_names = unlist(lapply(f.STAR,
                             filepath_extract_name))

r.STAR = rast(lapply(f.STAR, rast))
names(r.STAR) <- f.STAR_names

## Summarise per-cell Tree STAR scores
t.STAR1km <- cbind(terra::global(r.STAR,
                                 "sum", na.rm = T),
                   terra::global(r.STAR,
                                 "max", na.rm = T),
                   terra::global(r.STAR,
                                 "mean", na.rm = T),
                   terra::global(r.STAR,
                                 "sd", na.rm = T))
write.csv(t.STAR1km,
          "Tables/Summary_CellValues_UnifiedSTARTotals.csv",
          row.names = T)


### ----------------------------------------------------------
## 1.2 Summarise totals at AOIs - GADM and EEZ ----

## raster template/mask 
r.template <- rast("../AOH_ProcessedInputs/Mask_FractionInland_CGLS100GLWDv2.tif")

## output folders
if(!dir.exists("Tables")){dir.create("Tables")}

## AOI polygons
## GADM country boundaries
aoi_poly <- st_read("../RawData/gadm_410_countries.gpkg")
# ## EEZ - marine
aoi_poly2 <- st_read("../RawData/World_EEZ_v12_20231025_gpkg/eez_v12.gpkg")


## isolate attributes for exploration
d_aoi_poly <- as.data.frame(aoi_poly) %>% select(!geom)
d_aoi_poly2 <- as.data.frame(aoi_poly2) %>% select(!geom)

## Transform to Mollweide
aoi_poly <- st_transform(aoi_poly, crs(r.template))
crs(aoi_poly)
aoi_poly2 <- st_transform(aoi_poly2, crs(r.template))
crs(aoi_poly2)



## use territory 1 
### how many countries/territories in GADM do not have TER1 EEZ? Do these make sense 
#aoi_poly$NAME_0[which(!aoi_poly$GID_0 %in% aoi_poly2$ISO_TER1)] ## Somewhat makes sense - some are islands but maybe it depends on their sovereign state


## Summarise STAR-T Tree values for each country/territory in GADM --
MyZonal <- function(x = r.STAR[[1]],
                    y = aoi_poly[1:5,],
                    touch = F){
  s = Sys.time()
  out <- y %>% 
    mutate(STARsum = terra::zonal(x, 
                                  vect(y), 
                                  fun = "sum",
                                  na.rm = T,
                                  touches = touch)[,1], 
           STARmax = terra::zonal(x, 
                                  vect(y), 
                                  fun = "max",
                                  na.rm = T,
                                  touches = touch)[,1],
           STARmean = terra::zonal(x, 
                                   vect(y), 
                                   fun = "mean",
                                   na.rm = T,
                                   touches = touch)[,1])
  out <- as.data.frame(out) %>% select(!geom) %>% 
    mutate(group = names(x))
  return(out)
  print(paste0("raster = ", names(x),
               "Time = ", Sys-time()-s))
}


## test
MyZonal(x = r.STAR[[1]],
        y = aoi_poly[1:5,],
        touch = F)
MyZonal(x = r.STAR[[2]],
                    y = aoi_poly2[1:5,],
                    touch = F)


## run across all 

## - GADM only
## boundary exclusive
aoi_STAR <- rbindlist(lapply(
  r.STAR,
  MyZonal,
  y = aoi_poly,
  touch = F
))

write.csv(aoi_STAR,
          "Tables/STARUnified_SummaryperGADM_centroid.csv",
          row.names = F)                             #*


## EEZs
## boundary exclusive
aoi_STAR <- rbindlist(lapply(
  r.STAR,
  MyZonal,
  y = aoi_poly2,
  touch = F
))

write.csv(aoi_STAR,
          "Tables/STARUnified_SummaryperEEZ_centroid.csv",
          row.names = F)                             #*


