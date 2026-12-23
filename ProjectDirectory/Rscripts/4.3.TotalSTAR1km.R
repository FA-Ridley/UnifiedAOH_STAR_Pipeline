library(tidyverse)
library(terra)
library(data.table)

## Total STAR 1km should be additive among layers 
## Unified = Inland + Marine
## Total STAR per group (non-spatial) of given subset = sum of cells for that subset

## This script generates total for fauna - i.e excluding mangroves and seagrasses. See ##** optional L36 

## Identify the out.paths to iterate through
dirs = list.dirs("output_STAR/STAR1km/ByTaxGroup", recursive = T, full.names = T)
dirs = dirs[str_detect(dirs, "rasters$")]
dirs = dirs[!str_detect(dirs, "test/")]
dirs = dirs[!str_detect(dirs, "ByThreat")]

## template and mask
## Note that values outside the mapping extent are allocated 0 in the generated data to allow more species
## to be included in each sparse matrix and the raster to be an equivalent representation of the sparse matrix
## for the total rasters and visualisations restrict values to those within the global mapping extent
r.inland <- rast("../AOH_ProcessedInputs/Mask_FractionInland_CGLS100GLWDv2.tif")
r.marine <- 1 - r.inland
r.template = r.inland + r.marine
rm(r.inland, r.marine)

## for all rasters in given directory (apart from Mangroves and Seagrasses),
## sum and output raster plus totals per group
## Skips existing
SumSTARRasters = function(out.path =dirs[1]){
  #print(out.path)
  subset = str_split_i(out.path, "/",
                       length(str_split_1(out.path, "/"))-1)
  print(subset)
  l.STAR = list.files(out.path, ".tif$", recursive = T, full.names = T)
  l.STAR = l.STAR[!str_detect(l.STAR, "TotalSTAR1km")]
  l.STAR = l.STAR[!str_detect(l.STAR, "Mangroves and seagrasses")]   ## **optional
  l.STAR = rast(lapply(l.STAR, rast))
  print(l.STAR)
  l.STAR = terra::crop(l.STAR, r.template, mask = T)
  
  d.totalSTAR = terra::global(l.STAR, "sum", na.rm = T) %>% 
    rename("sumSTARcells" = sum)
  
  r.STAR = app(l.STAR, sum)
  
  
  names(r.STAR) <- paste0("TotalSTAR1km_Fauna_", subset)
  writeRaster(r.STAR, 
              paste0(out.path,"/TotalSTAR1km_Fauna_", subset,".tif"),
              overwrite = T)
  write.csv(d.totalSTAR, 
            paste0(out.path, "/TotalSTARperGroup_Fauna.csv"))
}

lapply(dirs, SumSTARRasters)



# ## check STAR totals in the rasters - should equal non-spatial sums
l.STAR = list.files("output_STAR", "TotalSTAR1km_", recursive = T, full.names = T)

r.STAR = rast(lapply(l.STAR, rast))
for(r in 1:nlyr(r.STAR)){
  print(terra::global(r.STAR[[r]], "sum", na.rm = T))
}
