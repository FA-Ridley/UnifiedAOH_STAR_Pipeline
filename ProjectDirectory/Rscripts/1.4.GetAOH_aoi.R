

## Simple version - sum AOH for each aoi 
## Marine AOH for each EEZ and inland AOH for each GADM boundary

## By batch

library(tidyverse)
library(terra)
library(sf)
library(data.table)



## raster template/mask 
r.template <- rast("../AOH_ProcessedInputs/Mask_FractionInland_CGLS100GLWDv2.tif")

## aoi polygons
## terretrial
aoi_gadm <- st_read("../RawData/gadm_410_countries.gpkg")
aoi_gadm <- st_transform(aoi_gadm, crs(r.template))
crs(aoi_gadm)

## EEZ - marine
aoi_eez <- st_read("../RawData/World_EEZ_v12_20231025_gpkg/eez_v12.gpkg")
aoi_eez <- st_transform(aoi_eez, crs(r.template))
# crs(aoi_eez)

## polygon meta - for exploring meta data
d.aoi_gadm <- as.data.frame(aoi_gadm) %>% select(!geom)
d.aoi_eez <- as.data.frame(aoi_eez) %>% select(!geom)

case_countries <- c("GBR", "LKA", "MDG", "ITA")

## AOH files 
## Inland
f.AOH_inland = list.files("output_AOH/UnifiedAOH_Inland/AOH", ".tif$", recursive = TRUE, full.names = TRUE)
f.AOH_inland = f.AOH_inland[!str_detect(f.AOH_inland, "test/")]
f.AOH_inland_filenames = str_split_i(f.AOH_inland, "/", 5)
f.AOH_inland_batches = str_split_i(f.AOH_inland, "/", 4)
print(f.AOH_inland[1:10])
print(f.AOH_inland_filenames[1:10])
print(f.AOH_inland_batches[1:10])

## Marine
f.AOH_marine = list.files("output_AOH/UnifiedAOH_Marine/AOH", ".tif$", recursive = TRUE, full.names = TRUE)
f.AOH_marine = f.AOH_marine[!str_detect(f.AOH_marine, "test/")]
f.AOH_marine_filenames = str_split_i(f.AOH_marine, "/", 5)
f.AOH_marine_batches = str_split_i(f.AOH_marine, "/", 4)
print(f.AOH_marine[1:10])
print(f.AOH_marine_filenames[1:10])
print(f.AOH_marine_batches[1:10])

## function - for a given AOH map sum the fractional AOH for each gadm polygon
## input = polygon file, # AOH raster
## output = table AOH filename, GID_0, polyname, summed AOH

## FUNCTIONS----
## Option 1 - using zonal stats ----
AOHaoi_zonal = function(x = r.AOH[[1]], ## AOH raster
                  p = aoi_poly[1,]){ ## polygon sf
  AOH_aoi <- as.data.frame(p) %>% select(!geom) %>% 
    mutate(AOHsum = terra::zonal(x, 
                                 vect(p), 
                                 fun = "sum",
                                 na.rm = T,
                                 touches = F)[,1],
           AOHmax = terra::zonal(x, 
                                 vect(p), 
                                 fun = "max",
                                 na.rm = T,
                                 touches = F)[,1],
           AOHmean = terra::zonal(x, 
                                  vect(p), 
                                  fun = "mean",
                                  na.rm = T,
                                  touches = F)[,1],
           AOHsd = terra::zonal(x, 
                                vect(p), 
                                fun = "sd",
                                na.rm = T,
                                touches = F)[,1],
           AOHfilename = names(x))
  return(AOH_aoi)
}
## Option 2 - using terra::extract ----
AOHaoi_extract = function(x = r.AOH[[1]], ## AOH raster
                        p = aoi_poly[1,]){ ## polygon sf
  
  AOH_aoi <- as.data.frame(p) %>% select(!geom) %>% 
    mutate(AOHsum =   terra::extract(x, p, fun=sum, na.rm=TRUE, ID = F, touches = F)[,1],
           AOHmax =   terra::extract(x, p, fun=max, na.rm=TRUE, ID = F, touches = F)[,1],
           AOHmean =   terra::extract(x, p, fun=mean, na.rm=TRUE, ID = F, touches = F)[,1],
           AOHsd =   terra::extract(x, p, fun=sd, na.rm=TRUE, ID = F, touches = F)[,1],
           AOHfilename = names(x))
  
  return(AOH_aoi)
}

aoi_poly = aoi_gadm
r.AOH = rast(lapply(f.AOH_inland, rast))
s = Sys.time()
AOHaoi_extract(x = r.AOH[[1]],
               p = aoi_poly[1:5,])
print(Sys.time() - s)

s = Sys.time()
AOHaoi_zonal(x = r.AOH[[1]],
               p = aoi_poly[1:5,])
print(Sys.time() - s)


## ----------------------------------------------------------------------------- ##
print("AOH = inland, aoi = gadm, sample countries")
print(length(unique(f.AOH_inland_batches)))

aoi_poly = aoi_gadm %>% filter(GID_0 %in% case_countries)

# batch = unique(f.AOH_inland_batches)[1] ## 34 batches inland AOH
# print(batch)
# 
# print(paste0(length(f.AOH_inland[which(f.AOH_inland_batches == batch)]), " rasters reading ..."))
r.AOH = rast(lapply(f.AOH_inland, 
                    rast))
print(nlyr(r.AOH))
names(r.AOH) <- f.AOH_inland_filenames
head(names(r.AOH), n = 10)

## --------------- ##
print("TEST")
AOH_aoi = AOHaoi_zonal(r.AOH[[1]],
                 aoi_poly[1:2,])
print(AOH_aoi)

AOH_aoi = rbindlist(lapply(
  r.AOH[[1:2]],
  AOHaoi_zonal,
  aoi_poly[1:2,]
))
print(AOH_aoi)

## --------------- ##
print("FULL RUN")
AOH_aoi = rbindlist(lapply(
  r.AOH,
  AOHaoi_zonal,
  aoi_poly
))

## -------------- ##
## write output ##
write.csv(AOH_aoi,
          "output_AOH/UnifiedAOH_perSpecies_perGADMGID0_sample.csv",
          row.names = F)

## ---------------------------------------------------------------------------------- ##
print("AOH = marine, aoi = EEZ, sample countries")
print(length(unique(f.AOH_marine_batches)))

aoi_poly = aoi_eez %>% filter(ISO_TER1 %in% case_countries) %>% select(MRGID, GEONAME, ISO_TER1)

# batch = unique(f.AOH_marine_batches)[1] ## 25 batches of marine AOH
# print(batch)
# 
# print(paste0(length(f.AOH_marine[which(f.AOH_marine_batches == batch)]), " rasters reading ..."))
r.AOH = rast(lapply(f.AOH_marine, 
                    rast))
print(nlyr(r.AOH))
names(r.AOH) <- f.AOH_marine_filenames
head(names(r.AOH), n = 10)

## --------------- ##
print("TEST")
AOH_aoi = AOHaoi_zonal(r.AOH[[1]],
                 aoi_poly[1:2,])
print(AOH_aoi)

AOH_aoi = rbindlist(lapply(
  r.AOH[[1:2]],
  AOHaoi_zonal,
  aoi_poly[1:2,]
))
print(AOH_aoi)

## --------------- ##
print("FULL RUN")
AOH_aoi = rbindlist(lapply(
  r.AOH,
  AOHaoi_zonal,
  aoi_poly
))

## -------------- ##
## write output ##
write.csv(AOH_aoi,
          "output_AOH/UnifiedAOH_perSpecies_perEEZTER1_sample.csv",
          row.names = F)

## ---------------------------------------------------------------------------------- ##